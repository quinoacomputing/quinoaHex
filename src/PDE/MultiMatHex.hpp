// *****************************************************************************
/*!
  \file      src/PDE/MultiMatHex.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Multi-material compressible flow PDE for inciterhex
  \details   MultiMat is inciterhex's counterpart of Inciter's
    dg::MultiMat<Physics,Problem> (src/PDE/MultiMat/DGMultiMat.hpp), but,
    unlike that class, is templated on Problem only -- not Physics. Here,
    physics terms are instead composed additively at run time via a
    std::vector<PhysicsTerm>, so multiple physics contributions can be
    stacked instead of choosing just one.
*/
// *****************************************************************************
#ifndef MultiMatHex_h
#define MultiMatHex_h

#include <algorithm>
#include <array>
#include <cstddef>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "NoWarning/AMReX_MultiFab.hpp"
#include "NoWarning/AMReX_iMultiFab.hpp"
#include "NoWarning/AMReX_Geometry.hpp"
#include "NoWarning/AMReX_BCRec.hpp"
#include "NoWarning/AMReX_BoxArray.hpp"
#include "NoWarning/AMReX_DistributionMapping.hpp"
#include "NoWarning/AMReX_Array.hpp"
#include "PhysicsTerm.hpp"
#include "Types.hpp"
#include "Exception.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"
#include "EOS/EOS.hpp"
#include "MultiMatIndexing.hpp"
#include "Problem/BoxInitialization.hpp"
#include "Riemann/HLLCMultiMat.hpp"

namespace inciterhex {

//! Multi-material compressible flow PDE
template< class Problem >
class MultiMatHex {

  public:
    //! Constructor
    //! \param[in] inputdeck Parsed input deck
    explicit MultiMatHex( const inciter::ctr::InputDeck& inputdeck ) :
      m_inputdeck( inputdeck ),
      m_ncomp( m_inputdeck.get< tag::ncomp >() ),
      m_nmat( m_inputdeck.get< tag::multimat, tag::nmat >() ),
      m_nprim(nprim()),
      m_mat_blk(makeMatBlk())
    {
      Assert( m_nmat <= MaxMat, "MaxMat too small for configured nmat" );
      Assert( m_ncomp+m_nprim <= MaxNumComp,
              "MaxNumComp too small for configured ncomp+nprim" );
    }

    //! Number of scalar components in this PDE system
    //! \return The number of scalar components in this PDE system
    std::size_t ncomp() const { return m_ncomp; }

    //! Find the number of primitive quantities required for this PDE system
    //! \return The number of primitive quantities required for this PDE system
    //! \details Solid materials are not yet supported by this scratch-
    //!   buffer-based rhs() implementation -- throws if any material is
    //!   configured solid, keeping MaxNumComp's derivation (nmat+3, no
    //!   solid Cauchy-stress terms) valid.
    std::size_t nprim() const
    {
      auto nmat = m_inputdeck.get< tag::multimat, tag::nmat >();
      const auto& solidx = m_inputdeck.get< tag::matidxmap, tag::solidx >();

      for (std::size_t k=0; k<nmat; ++k)
        if (solidx[k] > 0)
          Throw( "Solid materials are not yet supported by MultiMatHex" );

      // individual material pressures and three velocity components
      return nmat+3;
    }

    //! Number of pressure and normal-velocity values stored on each face
    std::size_t riemannFaceNComp() const { return m_nmat + 1; }

    //! Build the per-material EOS block from the input deck
    //! \return Vector of constructed EOS objects, one per material
    std::vector< inciter::EOS > makeMatBlk() const
    {
      std::vector< inciter::EOS > mat_blk;
      const auto& matprop = m_inputdeck.get< tag::material >();
      const auto& matidxmap = m_inputdeck.get< tag::matidxmap >();
      for (std::size_t k=0; k<m_nmat; ++k) {
        auto mateos = matprop[ matidxmap.template get< tag::eosidx >()[k] ]
                        .template get< tag::eos >();
        mat_blk.emplace_back( m_inputdeck, mateos, inciter::EqType::multimat,
                               k );
      }
      return mat_blk;
    }

    //! Allocate reusable scratch storage for a level's grid layout
    //! \param[in] ba Domain decomposition into boxes
    //! \param[in] dm Box-to-rank distribution
    //! \details Called once when a scheme is set up for an AMR level. The
    //!   Riemann-derivative scratch is reused and reset by every rhs() call.
    void setup(
      const amrex::BoxArray& ba,
      const amrex::DistributionMapping& dm )
    {
      m_riemannDeriv = amrex::MultiFab(
        ba, dm, static_cast<int>(riemannFaceNComp()), /* nghost = */ 0 );
    }

    //! Set initial conditions in the solution vector
    //! \param[in,out] u Solution vector to initialize
    //! \param[in] geom Domain geometry used to locate box initial conditions
    void initialize( amrex::MultiFab& u, const amrex::Geometry& geom ) const
    {
      auto s = Problem::initialize( m_inputdeck, m_ncomp, m_mat_blk );

      for (int c=0; c<static_cast<int>(m_ncomp); ++c)
        u.setVal( s[c], c, 1 );

      const auto& ic = m_inputdeck.get< tag::ic >();
      const auto& boxes = ic.template get< tag::box >();
      const auto* dx = geom.CellSize();
      const auto nmat = static_cast<int>(m_nmat);
      const auto alphamin =
        m_inputdeck.get< tag::multimat, tag::min_volumefrac >();

      // For each user-specified box
      for (const auto& box : boxes) {
        const auto xmin = box.template get< tag::xmin >();
        const auto xmax = box.template get< tag::xmax >();
        const auto ymin = box.template get< tag::ymin >();
        const auto ymax = box.template get< tag::ymax >();
        const auto zmin = box.template get< tag::zmin >();
        const auto zmax = box.template get< tag::zmax >();
        const auto V_ex = (xmax-xmin)*(ymax-ymin)*(zmax-zmin);

        if (V_ex <= 0.0)
          Throw( "IC box must have positive geometric volume" );

        // get box-conditions
        const auto state = initializeBox( m_mat_blk, nmat, alphamin,
          m_inputdeck.get< tag::t0 >(), box, V_ex,
          ic.template get< tag::pressure >(),
          ic.template get< tag::temperature >() );

        // apply box-conditions if inside user-specified box
        for (amrex::MFIter mfi(u); mfi.isValid(); ++mfi) {
          const auto bx = mfi.validbox();
          auto uarr = u.array(mfi);
          amrex::LoopOnCpu( bx, [&] (int i, int j, int k) {
            const auto x = geom.ProbLo(0) + (i+0.5)*dx[0];
            const auto y = geom.ProbLo(1) + (j+0.5)*dx[1];
            const auto z = geom.ProbLo(2) + (k+0.5)*dx[2];
            if (x < xmin || x > xmax ||
                y < ymin || y > ymax ||
                z < zmin || z > zmax) return;
            for (int c=0; c<static_cast<int>(m_ncomp); ++c)
              uarr(i,j,k,c) = state[c];
          } );
        }
      }
    }

    //! Add a physics term's contribution to this PDE
    void addPhysics( PhysicsTerm p ) { m_physics.push_back( std::move(p) ); }

    //! Compute conservative fluxes and Riemann data on cell faces
    //! \param[in] u Conserved solution state
    //! \param[in] p Primitive solution state
    //! \param[in] geom Domain geometry
    //! \param[in] bcrec Per-direction low/high boundary condition types
    //! \param[in,out] flux Conservative face fluxes to fill
    //! \param[in,out] riemann Face Riemann data to fill
    //! \details Evaluates the Riemann problem on every cell face. For interior
    //!   faces, the left and right states come from their adjacent cells. At
    //!   a physical boundary, the exterior state is initialized from the
    //!   adjacent interior state and transformed by the selected boundary
    //!   condition. Also stores Riemann data needed for non-conservative terms.
    void computeFaceFluxes(
      const amrex::MultiFab& u,
      const amrex::MultiFab& p,
      const amrex::Geometry& geom,
      const amrex::Vector< amrex::BCRec >& bcrec,
      std::array< amrex::MultiFab, AMREX_SPACEDIM >& flux,
      std::array< amrex::MultiFab, AMREX_SPACEDIM >& riemann ) const
    {
      const auto& domain = geom.Domain();
      const int ncomp = static_cast<int>(m_ncomp);
      const int nprim = static_cast<int>(m_nprim);
      const int nmat = static_cast<int>(m_nmat);

      for (int dir=0; dir<AMREX_SPACEDIM; ++dir) {
        const auto d = static_cast<std::size_t>(dir);

        // Get BC at lo/hi domain faces
        const auto periodic = geom.isPeriodic(dir);
        const auto loBoundary = periodic ? BoundaryCondition::extrapolate :
          boundaryCondition( bcrec[0].lo(dir) );
        const auto hiBoundary = periodic ? BoundaryCondition::extrapolate :
          boundaryCondition( bcrec[0].hi(dir) );

        for (amrex::MFIter mfi(flux[d]); mfi.isValid(); ++mfi) {
          const auto& uarr = u.array(mfi);
          const auto& parr = p.array(mfi);
          const auto& farr = flux[d].array(mfi);
          const auto& rarr = riemann[d].array(mfi);
          const auto& box = mfi.validbox();

          amrex::LoopOnCpu( box, [&] (int i, int j, int k) {

            // cell-indices straddling current face
            amrex::GpuArray< int, 3 > left{{ i, j, k }};
            amrex::GpuArray< int, 3 > right{{ i, j, k }};
            --left[dir];

            const bool lo = !periodic && right[dir] == domain.smallEnd(dir);
            const bool hi = !periodic && left[dir] == domain.bigEnd(dir);

            amrex::GpuArray<
              amrex::GpuArray< tk::real, MaxNumComp >, 2 > state;
            amrex::GpuArray< tk::real, MaxNumComp > riemVals;

            // State at left/right of face
            for (int c=0; c<ncomp; ++c) {
              state[0][c] = lo ? uarr(right[0],right[1],right[2],c) :
                uarr(left[0],left[1],left[2],c);
              state[1][c] = hi ? uarr(left[0],left[1],left[2],c) :
                uarr(right[0],right[1],right[2],c);
            }
            for (int c=0; c<nprim; ++c) {
              state[0][ncomp+c] = lo ?
                parr(right[0],right[1],right[2],c) :
                parr(left[0],left[1],left[2],c);
              state[1][ncomp+c] = hi ?
                parr(left[0],left[1],left[2],c) :
                parr(right[0],right[1],right[2],c);
            }

            // Apply BCs
            if (lo) applyBoundaryCondition(
              loBoundary, state[0], nmat, ncomp, dir );
            if (hi) applyBoundaryCondition(
              hiBoundary, state[1], nmat, ncomp, dir );

            // Solve Riemann problem/numerical flux
            amrex::GpuArray< tk::real, 3 > fn{{ 0.0, 0.0, 0.0 }};
            fn[dir] = 1.0;
            const auto faceFlux = HLLCMultiMat::flux(
              nmat, ncomp, nprim, m_mat_blk, fn, state, riemVals );

            // Store flux and Riemann data
            for (int c=0; c<ncomp; ++c) farr(i,j,k,c) = faceFlux[c];
            for (int m=0; m<=nmat; ++m) rarr(i,j,k,m) = riemVals[m];
          } );
        }
      }
    }

    //! Add synchronized face contributions to the cell-centered RHS
    //! \param[in] p Primitive solution state
    //! \param[in] geom Domain geometry
    //! \param[in] flux Synchronized conservative face fluxes
    //! \param[in] riemann Synchronized face pressure and normal-velocity data
    //! \param[in,out] rhs Cell-centered right hand side to accumulate into
    //! \param[in,out] riemannDeriv Per-cell Riemann-derivative scratch
    //! \details Forms the finite-volume surface integral from the difference
    //!   between a cell's low and high face fluxes in every direction. It also
    //!   accumulates each material's velocity-contracted pressure derivative
    //!   and the interface-velocity divergence for nonConservativeInt().
    void surfInt(
      const amrex::MultiFab& p,
      const amrex::Geometry& geom,
      const std::array< amrex::MultiFab, AMREX_SPACEDIM >& flux,
      const std::array< amrex::MultiFab, AMREX_SPACEDIM >& riemann,
      amrex::MultiFab& rhs,
      amrex::MultiFab& riemannDeriv ) const
    {
      const auto* dx = geom.CellSize();
      const auto vol = dx[0] * dx[1] * dx[2];
      const int ncomp = static_cast<int>(m_ncomp);
      const int nmat = static_cast<int>(m_nmat);

      for (amrex::MFIter mfi(rhs); mfi.isValid(); ++mfi) {
        const auto& parr = p.array(mfi);
        const auto& rhsarr = rhs.array(mfi);
        const auto& rdarr = riemannDeriv.array(mfi);
        const auto& box = mfi.validbox();

        for (int dir=0; dir<AMREX_SPACEDIM; ++dir) {
          const auto d = static_cast<std::size_t>(dir);
          const auto& farr = flux[d].array(mfi);
          const auto& rarr = riemann[d].array(mfi);
          const auto area = vol / dx[dir];

          amrex::LoopOnCpu( box, [&] (int i, int j, int k) {
            // cell-index on the 'high' side of face
            amrex::GpuArray< int, 3 > hi{{ i, j, k }};
            ++hi[dir];

            // contribute conservative fluxes to RHS
            for (int c=0; c<ncomp; ++c)
              rhsarr(i,j,k,c) += area *
                (farr(i,j,k,c) - farr(hi[0],hi[1],hi[2],c));

            // collect Riemann derivatives for non-conservative product terms
            for (int m=0; m<nmat; ++m)
              rdarr(i,j,k,m) += parr(i,j,k,velocityIdx(nmat,dir)) *
                area / vol * (rarr(hi[0],hi[1],hi[2],m) - rarr(i,j,k,m));
            rdarr(i,j,k,nmat) += area / vol *
              (rarr(hi[0],hi[1],hi[2],nmat) - rarr(i,j,k,nmat));
          } );
        }
      }
    }

    //! Volume flux-divergence integral
    //! \details Counterpart of tk::volInt/volInt_constP
    //!   (src/PDE/Integrate/Volume.cpp). At P0, this term vanishes
    //!   identically: constant basis functions have zero gradient, so
    //!   there is nothing to contract the flux against. Kept as an
    //!   explicit no-op (not omitted) so it's visible where higher-order
    //!   flux-divergence contributions will go once ndof>1.
    void volInt( [[maybe_unused]] const amrex::MultiFab& u,
                 [[maybe_unused]] const amrex::MultiFab& p,
                 [[maybe_unused]] amrex::MultiFab& rhs ) const
    {
      // TODO(user): once ndof>1, loop cells x volume-quadrature-points,
      // evaluate flux(u) at each point, contract with basis-gradient
      // dB_i, and accumulate into rhs.
    }

    //! Non-conservative product integral
    //! \param[in] u Solution state
    //! \param[in] riemannDeriv Per-cell contracted pressure derivatives and
    //!   velocity divergence accumulated by surfInt()
    //! \param[in] geom Domain geometry, used for cell size and periodicity
    //! \param[in,out] rhs Right hand side to accumulate into
    //! \details Evaluates the non-conservative product via a pure per-cell
    //!   volume loop (no face access) that never touches neighbors directly.
    //!   It reads the velocity-contracted material pressure gradients and
    //!   interface-velocity divergence gathered by surfInt().
    void nonConservativeInt( const amrex::MultiFab& u,
                             const amrex::MultiFab& riemannDeriv,
                             const amrex::Geometry& geom,
                             amrex::MultiFab& rhs ) const
    {
      const auto* dx = geom.CellSize();

      int ncomp = static_cast<int>(m_ncomp);
      int nmat = static_cast<int>(m_nmat);

      // Stack-allocated (GPU-portable) scratch state for per-material
      // intermediate values, sized to a fixed compile-time upper bound
      // (MaxNumComp). See MaxNumComp for rationale.
      amrex::GpuArray< tk::real, MaxNumComp > ncn{};
      amrex::GpuArray< tk::real, MaxMat > Ymat;

      for (amrex::MFIter mfi(u); mfi.isValid(); ++mfi) {
        const auto& uarr = u.array(mfi);
        const auto& rdarr = riemannDeriv.array(mfi);
        const auto& rhsarr = rhs.array(mfi);
        const auto& box = mfi.validbox();

        tk::real volm = dx[0]*dx[1]*dx[2];

        amrex::LoopOnCpu( box, [&] ( int i, int j, int k) {
          ncn.fill(0.0);

          // Bulk properties
          tk::real rhob(0.0);
          tk::real velGradP(0.0);
          for (int m=0; m<nmat; ++m) {
            // density
            rhob += uarr(i,j,k,densityIdx(nmat,m));
            velGradP += rdarr(i,j,k,m);
          }

          // Material properties
          for (int m=0; m<nmat; ++m) {
            Ymat[m] = uarr(i,j,k,densityIdx(nmat,m)) / rhob;
          }

          // Non-conservative terms
          for (int m=0; m<nmat; ++m) {
            // volume fraction
            ncn[volfracIdx(nmat,m)] = uarr(i,j,k,volfracIdx(nmat,m))
                                    * rdarr(i,j,k,nmat);
            // continuity
            ncn[densityIdx(nmat,m)] = 0.0;
            // momentum
            for (int idir=0; idir<3; ++idir)
              ncn[momentumIdx(nmat,idir)] = 0.0;
            // energy
            ncn[energyIdx(nmat,m)] -= Ymat[m]*velGradP - rdarr(i,j,k,m);
          }

          // Contribute to RHS
          for (int c=0; c<ncomp; ++c)
          {
            rhsarr(i,j,k,c) += volm * ncn[c];
          }
        } );
      }
    }

    //! Compute finite pressure-relaxation volume integrals
    //! \param[in] u Solution state
    //! \param[in] p Primitive variable vector
    //! \param[in] geom Domain geometry, used for cell size and volume
    //! \param[in,out] rhs Right hand side to accumulate into
    void pressureRelaxationInt( const amrex::MultiFab& u,
                                const amrex::MultiFab& p,
                                const amrex::Geometry& geom,
                                amrex::MultiFab& rhs ) const
    {
      const auto* dx = geom.CellSize();
      const auto length =
        std::min( dx[0], std::min(dx[1], dx[2]) ) / 2.0;
      const auto volm = dx[0] * dx[1] * dx[2];
      const auto ct =
        m_inputdeck.get< tag::multimat, tag::prelax_timescale >();
      const int nmat = static_cast<int>(m_nmat);

      for (amrex::MFIter mfi(u); mfi.isValid(); ++mfi) {
        const auto& uarr = u.array(mfi);
        const auto& parr = p.array(mfi);
        const auto& rhsarr = rhs.array(mfi);
        const auto& box = mfi.validbox();

        amrex::LoopOnCpu( box, [&] (int i, int j, int k) {
          // get pressures and bulk modulii
          amrex::GpuArray< tk::real, MaxMat > apmat{};
          amrex::GpuArray< tk::real, MaxMat > kmat{};
          amrex::GpuArray< int, MaxMat > do_relax{};
          tk::real pb(0.0), nume(0.0), deno(0.0), trelax(0.0);
          bool is_relax(false);

          for (int m=0; m<nmat; ++m) {
            const auto kui = static_cast<std::size_t>(m);
            const auto arhomat = uarr(i,j,k,densityIdx(nmat,m));
            const auto alphamat = uarr(i,j,k,volfracIdx(nmat,m));

            if (alphamat >= volfracPRelaxLim()) {
              apmat[m] = parr(i,j,k,pressureIdx(nmat,m));
              const auto amat =
                m_mat_blk[kui].template compute< inciter::EOS::soundspeed >(
                  arhomat, apmat[m], alphamat, kui );
              kmat[m] = arhomat * amat * amat;
              pb += apmat[m];

              // relaxation parameters
              trelax = std::max( trelax, ct*length/amat );
              nume += alphamat * apmat[m] / kmat[m];
              deno += alphamat * alphamat / kmat[m];

              do_relax[m] = 1;
              is_relax = true;
            }
          }

          tk::real p_relax(0.0);
          if (is_relax) p_relax = nume / deno;

          // compute pressure relaxation terms
          for (int m=0; m<nmat; ++m) {
            if (do_relax[m] == 1) {
              const auto alphamat = uarr(i,j,k,volfracIdx(nmat,m));
              const auto s_alpha = (apmat[m] - p_relax*alphamat) *
                (alphamat/kmat[m]) / trelax;
              rhsarr(i,j,k,volfracIdx(nmat,m)) += volm * s_alpha;
              rhsarr(i,j,k,energyIdx(nmat,m)) -= volm * pb * s_alpha;
            }
          }
        } );
      }
    }

    //! Compute the right hand side
    //! \param[in] t Physical time
    //! \param[in] u Solution state
    //! \param[in] p Primitive variable vector
    //! \param[in] geom Domain geometry
    //! \param[in] flux Synchronized conservative face fluxes
    //! \param[in] riemann Synchronized Riemann face data
    //! \param[in,out] srcFlag Whether a source term is applied in each cell
    //! \param[in,out] rhs Right hand side to fill
    //! \details Assembles the cell-centered flux divergence from already
    //!   synchronized face data, then adds the volume, physics-source,
    //!   pressure-relaxation, and non-conservative contributions.
    void rhs( tk::real t,
              const amrex::MultiFab& u,
              const amrex::MultiFab& p,
              const amrex::Geometry& geom,
              const std::array< amrex::MultiFab, AMREX_SPACEDIM >& flux,
              const std::array< amrex::MultiFab, AMREX_SPACEDIM >& riemann,
              amrex::iMultiFab& srcFlag,
              amrex::MultiFab& rhs ) const
    {
      rhs.setVal( 0.0 );
      m_riemannDeriv.setVal( 0.0 );

      // Surface integrals
      surfInt( p, geom, flux, riemann, rhs, m_riemannDeriv );

      // Volume integral for high-order discretizations
      if (m_inputdeck.get< tag::ndof >() > 1) {
        Throw("High-order discretizations not set up.");
        volInt( u, p, rhs );
      }

      // Physics sources
      for (const auto& phys : m_physics) phys.physSrc( t, srcFlag, rhs );

      // Pressure relaxation
      if (m_inputdeck.get< tag::multimat, tag::prelax >())
        pressureRelaxationInt( u, p, geom, rhs );

      // Non-conservative product term
      nonConservativeInt( u, m_riemannDeriv, geom, rhs );
    }

    //! Update primitive quantities from the solution state
    //! \param[in] u Solution state
    //! \param[in,out] p Primitive variable vector to fill
    //! \details Cell-centered (DGP0) counterpart of DGMultiMat's
    //!   updatePrimitives(): no basis/quadrature loop is needed since each
    //!   cell holds a single (piecewise-constant) value.
    void updatePrimitives( const amrex::MultiFab& u, amrex::MultiFab& p ) const
    {
      int nmat = static_cast<int>(m_nmat);

      for (amrex::MFIter mfi(u); mfi.isValid(); ++mfi) {
        const auto& uarr = u.array(mfi);
        const auto& parr = p.array(mfi);
        const auto& box = mfi.validbox();

        amrex::LoopOnCpu( box, [&] (int i, int j, int k) {
          tk::real rhob(0.0);
          for (int m=0; m<nmat; ++m)
            rhob += uarr(i,j,k,densityIdx(nmat,m));

          amrex::GpuArray< tk::real, 3 > vel;
          for (int idir=0; idir<3; ++idir) {
            vel[idir] = uarr(i,j,k,momentumIdx(nmat,idir)) / rhob;
            parr(i,j,k,velocityIdx(nmat,idir)) = vel[idir];
          }

          for (int m=0; m<nmat; ++m) {
            auto alm = uarr(i,j,k,volfracIdx(nmat,m));
            auto arhom = uarr(i,j,k,densityIdx(nmat,m));
            auto arhoem = uarr(i,j,k,energyIdx(nmat,m));
            auto pm = m_mat_blk[static_cast<std::size_t>(m)]
              .template compute< inciter::EOS::pressure >(
                arhom, vel[0], vel[1], vel[2], arhoem, alm,
                static_cast<std::size_t>(m) );
            parr(i,j,k,pressureIdx(nmat,m)) = pm;
          }
        } );
      }
    }

    //! Evaluate the Multimat AMR error estimate between neighboring cells
    //! \param[in] u Conserved solution data
    //! \param[in] p Primitive solution data
    //! \param[in] cell Current-cell indices
    //! \param[in] neighbor Neighbor-cell indices
    //! \return True if a material volume fraction, bulk density, or bulk
    //!   pressure has a normalized jump larger than the fixed threshold
    bool errorForAMR(
      const amrex::Array4< const amrex::Real >& u,
      const amrex::Array4< const amrex::Real >& p,
      const amrex::GpuArray< int, 3 >& cell,
      const amrex::GpuArray< int, 3 >& neighbor ) const
    {
      constexpr tk::real refinementThreshold = 0.2;
      const auto nmat = static_cast<int>(m_nmat);
      const auto eps = std::numeric_limits< tk::real >::epsilon();

      // Normalized jump as the error-measure
      const auto jump = [eps] (tk::real a, tk::real b) {
        return std::abs(a-b) /
          std::max( std::max(std::abs(a),std::abs(b)), eps );
      };

      tk::real density = 0.0;
      tk::real neighborDensity = 0.0;
      tk::real pressure = 0.0;
      tk::real neighborPressure = 0.0;
      tk::real error = 0.0;
      for (int m=0; m<nmat; ++m) {
        error = std::max( error,
          jump( u(cell[0],cell[1],cell[2],volfracIdx(nmat,m)),
                u(neighbor[0],neighbor[1],neighbor[2], volfracIdx(nmat,m)) ) );
        density += u(cell[0],cell[1],cell[2],densityIdx(nmat,m));
        neighborDensity +=
          u(neighbor[0],neighbor[1],neighbor[2],densityIdx(nmat,m));
        pressure += p(cell[0],cell[1],cell[2],pressureIdx(nmat,m));
        neighborPressure +=
          p(neighbor[0],neighbor[1],neighbor[2],pressureIdx(nmat,m));
      }

      error = std::max( error, jump(density,neighborDensity) );
      error = std::max( error, jump(pressure,neighborPressure) );
      return error > refinementThreshold;
    }

    //! Compute the Multimat energy density used for diagnostics
    //! \param[in] u Conserved solution data
    //! \param[in] i Cell index in the x direction
    //! \param[in] j Cell index in the y direction
    //! \param[in] k Cell index in the z direction
    //! \return Sum of material energy densities in the cell
    tk::real totalEnergy(
      const amrex::Array4< const amrex::Real >& u,
      int i, int j, int k ) const
    {
      tk::real energy = 0.0;
      const auto nmat = static_cast<int>(m_nmat);
      for (int m=0; m<nmat; ++m)
        energy += u(i,j,k,energyIdx(nmat,m));
      return energy;
    }

    //! Compute allowable time step size
    //! \param[in] geom Domain geometry, used to compute cell size
    //! \param[in] u Solution state
    //! \param[in] p Primitive variable vector
    //! \param[in] srcFlag Whether a source term is applied in each cell
    //! \return Allowable time step size
    //! \details Computed dt using a cell-centered characteristic-speed formula,
    //!   The characteristic length is the Cartesian cell size.
    tk::real dt( const amrex::Geometry& geom,
                 const amrex::MultiFab& u,
                 const amrex::MultiFab& p,
                 const amrex::iMultiFab& srcFlag ) const
    {
      const auto* dx = geom.CellSize();
      const auto dxmin = std::min( dx[0], std::min( dx[1], dx[2] ) );

      tk::real mindt = std::numeric_limits< tk::real >::max();

      int nmat = static_cast<int>(m_nmat);

      for (amrex::MFIter mfi(u); mfi.isValid(); ++mfi) {
        const auto& uarr = u.array(mfi);
        const auto& parr = p.array(mfi);
        const auto& box = mfi.validbox();

        amrex::LoopOnCpu( box, [&] (int i, int j, int k) {
          tk::real vmag(0.0);
          for (int idir=0; idir<3; ++idir) {
            auto v = parr(i,j,k,velocityIdx(nmat,idir));
            vmag += v*v;
          }
          vmag = std::sqrt(vmag);

          tk::real a(0.0), rhomix(0.0);
          for (int m=0; m<nmat; ++m) {
            auto alm = uarr(i,j,k,volfracIdx(nmat,m));
            auto arhom = uarr(i,j,k,densityIdx(nmat,m));
            auto apm = parr(i,j,k,pressureIdx(nmat,m));
            auto am = m_mat_blk[static_cast<std::size_t>(m)]
              .template compute< inciter::EOS::soundspeed >(
                arhom, apm, alm, static_cast<std::size_t>(m) );
            a += arhom * am;
            rhomix += arhom;
          }
          a /= rhomix;

          auto v_char = vmag + a;
          auto local_dt = dxmin / v_char;
          mindt = std::min( mindt, local_dt );
        } );
      }

      tk::real dt_p = std::numeric_limits< tk::real >::max();
      for (const auto& phys : m_physics)
        dt_p = std::min( dt_p, phys.dtRestriction( m_inputdeck, srcFlag ) );

      return std::min( mindt, dt_p );
    }

    //! Names of conserved quantities to be output to diagnostics file
    std::vector< std::string > names() const
    {
      std::vector< std::string > n;
      for (std::size_t k=0; k<m_nmat; ++k)
        n.push_back( "f" + std::to_string(k+1) );
      for (std::size_t k=0; k<m_nmat; ++k)
        n.push_back( "fr" + std::to_string(k+1) );
      n.push_back( "ru" );
      n.push_back( "rv" );
      n.push_back( "rw" );
      for (std::size_t k=0; k<m_nmat; ++k)
        n.push_back( "fre" + std::to_string(k+1) );
      return n;
    }

    //! Compute specific total energy (skeleton, empty)
    //! \param[in] e Element id for which specific total energy is required
    //! \return Specific total energy
    tk::real sp_totalenergy( [[maybe_unused]] std::size_t e ) const
    { return 0.0; }

  private:
    //! Boundary-state transformations supported by MultiMatHex
    enum class BoundaryCondition : unsigned char { extrapolate, symmetry };

    //! Translate an AMReX boundary code to a MultiMatHex transformation
    static BoundaryCondition boundaryCondition( int bc )
    {
      if (bc == amrex::BCType::reflect_even)
        return BoundaryCondition::symmetry;
      if (bc == amrex::BCType::foextrap)
        return BoundaryCondition::extrapolate;
      Throw( "MultiMatHex supports only symmetry or extrapolate boundaries" );
    }

    //! Apply the selected transformation to an exterior Riemann state
    //! \details The exterior state is initialized from its adjacent interior
    //!   state before this function is called. Extrapolation therefore leaves
    //!   it unchanged, while symmetry reverses its normal velocity components.
    static void applyBoundaryCondition(
      BoundaryCondition bc,
      amrex::GpuArray< tk::real, MaxNumComp >& state,
      int nmat,
      int ncomp,
      int dir )
    {
      switch (static_cast<int>(bc)) {
        case static_cast<int>(BoundaryCondition::extrapolate):
          return;
        case static_cast<int>(BoundaryCondition::symmetry):
          state[momentumIdx(nmat,dir)] *= -1.0;
          state[ncomp+velocityIdx(nmat,dir)] *= -1.0;
          return;
        default:
          Assert( false, "Unknown MultiMatHex boundary condition" );
      }
    }

    const inciter::ctr::InputDeck& m_inputdeck;  //!< Parsed input deck
    std::size_t m_ncomp;                   //!< Number of component eqns
    std::size_t m_nmat;                    //!< Number of materials
    std::size_t m_nprim;                   //!< Number of primitive vars
    //! Reusable per-cell scratch for Riemann-solution derivatives
    mutable amrex::MultiFab m_riemannDeriv;
    std::vector< PhysicsTerm > m_physics;  //!< Stacked physics contributions
    std::vector< inciter::EOS > m_mat_blk; //!< Material EOS block
};

} // inciterhex::

#endif // MultiMatHex_h
