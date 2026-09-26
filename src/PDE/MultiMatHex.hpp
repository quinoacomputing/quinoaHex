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
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "NoWarning/AMReX_MultiFab.hpp"
#include "NoWarning/AMReX_iMultiFab.hpp"
#include "NoWarning/AMReX_Geometry.hpp"
#include "NoWarning/AMReX_BCRec.hpp"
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

    //! \brief Number of components in the per-cell riemannDeriv buffer
    //! \details Matches real quinoa's sizing (DGMultiMat.hpp): per-material
    //!   pressure/velocity derivative terms, ndof, and solid-material
    //!   deformation-gradient-related terms (zero here until solids are
    //!   supported).
    std::size_t riemannDerivNComp() const { return 3*m_nmat + 1; }

    //! Interior-face surface integral
    //! \param[in] u Solution vector
    //! \param[in] p Primitive variable vector
    //! \param[in] geom Domain geometry, used for cell size
    //! \param[in,out] rhs Right hand side to accumulate into
    //! \param[in,out] riemannDeriv Per-cell derivative buffer to accumulate
    //!   into, consumed later by nonConservativeInt()
    //! \details Accumulate flux contributions across all internal cell faces
    //!   into rhs. This loop visits each interior face exactly once by
    //!   looping cells and sweeping only the 3 positive directions
    //!   (+x,+y,+z), pairing cell (i,j,k) with its +1 neighbor along that
    //!   direction.
    void surfInt( const amrex::MultiFab& u,
                  const amrex::MultiFab& p,
                  const amrex::Geometry& geom,
                  amrex::MultiFab& rhs,
                  amrex::MultiFab& riemannDeriv ) const
    {
      const auto* dx = geom.CellSize();
      const auto& domain = geom.Domain();

      int ncomp = static_cast<int>(m_ncomp);
      int nprim = static_cast<int>(m_nprim);
      int nmat = static_cast<int>(m_nmat);

      for (amrex::MFIter mfi(u); mfi.isValid(); ++mfi) {
        const auto& uarr = u.array(mfi);
        const auto& parr = p.array(mfi);
        const auto& rhsarr = rhs.array(mfi);
        const auto& rdarr = riemannDeriv.array(mfi);
        const auto& box = mfi.validbox();

        for (int idir=0; idir<3; ++idir) {
          tk::real volm = dx[0]*dx[1]*dx[2];
          // Face area orthogonal to idir
          tk::real area = volm / dx[idir];
          amrex::GpuArray< tk::real, 3 > fn{{ 0.0, 0.0, 0.0 }};
          fn[idir] = 1.0;

          amrex::LoopOnCpu( box, [&] (int i, int j, int k) {
            // Skip for physical-boundary faces
            amrex::GpuArray< int, 3 > ijk{{i,j,k}};
            if (!geom.isPeriodic(idir) && ijk[idir] == domain.bigEnd(idir))
              return;

            amrex::GpuArray<
              amrex::GpuArray< tk::real, MaxNumComp >, 2 > state;
            amrex::GpuArray< tk::real, MaxNumComp > riemVals;

            // "Left" state: this cell. "Right" state: neighbor at +1
            // along idir -- valid even at a box/rank boundary since
            // ghost cells (nghost=1) are already populated via
            // FillBoundary() before rhs() is called.
            int ip = i + (idir==0);
            int jp = j + (idir==1);
            int kp = k + (idir==2);

            // reconstruct left/right states at the face quadrature point
            for (int c=0; c<ncomp; ++c) {
              state[0][c] = uarr(i,j,k,c);
              state[1][c] = uarr(ip,jp,kp,c);
            }
            for (int c=0; c<nprim; ++c) {
              state[0][ncomp+c] = parr(i,j,k,c);
              state[1][ncomp+c] = parr(ip,jp,kp,c);
            }

            const auto flux = HLLCMultiMat::flux(
              nmat, ncomp, nprim, m_mat_blk, fn, state, riemVals );

            // Contribute to RHS
            for (int c=0; c<ncomp; ++c) {
              rhsarr(i,j,k,c)    -= area*flux[c];
              rhsarr(ip,jp,kp,c) += area*flux[c];
            }

            // Accumulate riemannDeriv
            // material pressures
            for (int m=0; m<nmat; ++m) {
              int c = m*3+idir;
              rdarr(i,j,k,c)    += area*riemVals[m] / volm;
              rdarr(ip,jp,kp,c) -= area*riemVals[m] / volm;
            }
            // Riemann velocity
            rdarr(i,j,k,3*nmat)    += area*riemVals[nmat] / volm;
            rdarr(ip,jp,kp,3*nmat) -= area*riemVals[nmat] / volm;
          } );
        }
      }
    }

    //! Physical-boundary-face surface integral
    //! \param[in] u Solution state
    //! \param[in] p Primitive variable vector
    //! \param[in] geom Domain geometry, used for cell size and periodicity
    //! \param[in] bcrec Per-direction low/high boundary condition types
    //! \param[in,out] rhs Right hand side to accumulate into
    //! \param[in,out] riemannDeriv Per-cell derivative buffer to accumulate
    //!   into, consumed later by nonConservativeInt()
    //! \details Accumulate physical-boundary contributions to RHS. Restricted
    //!   to the 6 physical domain boundary faces (two per direction).
    //!   periodic sides are skipped entirely since they are already handled by
    //!   FillBoundary() inside surfInt(), avoiding double-counting. The ghost
    //!   state on a physical boundary comes from BC-specific implementation
    //!   (bcrec), not from FillBoundary().
    void bndSurfInt( const amrex::MultiFab& u,
                     const amrex::MultiFab& p,
                     const amrex::Geometry& geom,
                     const amrex::Vector< amrex::BCRec >& bcrec,
                     amrex::MultiFab& rhs,
                     amrex::MultiFab& riemannDeriv ) const
    {
      const auto* dx = geom.CellSize();
      const auto& domain = geom.Domain();

      int ncomp = static_cast<int>(m_ncomp);
      int nprim = static_cast<int>(m_nprim);
      int nmat = static_cast<int>(m_nmat);

      for (amrex::MFIter mfi(u); mfi.isValid(); ++mfi) {
        const auto& uarr = u.array(mfi);
        const auto& parr = p.array(mfi);
        const auto& rhsarr = rhs.array(mfi);
        const auto& rdarr = riemannDeriv.array(mfi);
        const auto& box = mfi.validbox();

        for (int idir=0; idir<3; ++idir) {
          if (geom.isPeriodic(idir)) continue;

          if (bcrec[0].lo(idir) != amrex::BCType::reflect_even ||
              bcrec[0].hi(idir) != amrex::BCType::reflect_even)
            Throw( "MultiMatHex currently supports only symmetry boundaries" );

          tk::real volm = dx[0]*dx[1]*dx[2];
          tk::real area = volm / dx[idir];

          // Only cells whose face in idir coincides with the domain's low
          // or high boundary. On a domain that is only one cell thick
          // along idir, a cell's low and high faces both coincide with a
          // physical boundary, so both contributions below must be
          // applied (not treated as mutually exclusive).
          amrex::LoopOnCpu( box, [&] (int i, int j, int k) {
            amrex::GpuArray<
              amrex::GpuArray< tk::real, MaxNumComp >, 2 > state;
            amrex::GpuArray< tk::real, MaxNumComp > riemVals;
            std::array< int, 3 > ijk{{i,j,k}};
            bool lo = ijk[static_cast<std::size_t>(idir)] == domain.smallEnd(idir);
            bool hi = ijk[static_cast<std::size_t>(idir)] == domain.bigEnd(idir);
            if (!lo && !hi) return;

            for (int ci=0; ci<ncomp; ++ci) state[0][ci] = uarr(i,j,k,ci);
            for (int ci=0; ci<nprim; ++ci) state[0][ncomp+ci] = parr(i,j,k,ci);

            // Symmetry ghost state: reflect normal momentum and velocity.
            for (int ci=0; ci<ncomp; ++ci)
              state[1][ci] = state[0][ci];
            for (int ci=0; ci<nprim; ++ci)
              state[1][ncomp+ci] = state[0][ncomp+ci];
            state[1][momentumIdx(nmat, idir)] =
              -state[0][momentumIdx(nmat, idir)];
            state[1][ncomp+velocityIdx(nmat, idir)] =
              -state[0][ncomp+velocityIdx(nmat, idir)];

            // lambda to do the Riemann solves and contributions
            const auto contribute = [&] (tk::real normal) {
              amrex::GpuArray< tk::real, 3 > fn{{ 0.0, 0.0, 0.0 }};
              fn[idir] = normal;
              const auto flux = HLLCMultiMat::flux(
                nmat, ncomp, nprim, m_mat_blk, fn, state, riemVals );

              for (int ci=0; ci<ncomp; ++ci)
                rhsarr(i,j,k,ci) -= area*flux[ci];

              for (int m=0; m<nmat; ++m) {
                int c = m*3+idir;
                rdarr(i,j,k,c) += area*fn[idir]*riemVals[m] / volm;
              }
              rdarr(i,j,k,3*nmat) += area*riemVals[nmat] / volm;
            };

            if (lo) contribute( -1.0 );
            if (hi) contribute( 1.0 );
          } );
        }
      }
    }

    //! \brief Volume flux-divergence integral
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

    //! \brief Non-conservative product integral
    //! \param[in] u Solution state
    //! \param[in] p Primitive variable vector
    //! \param[in] riemannDeriv Per-cell derivative buffer accumulated (and
    //!   volume-normalized) by surfInt()/bndSurfInt()
    //! \param[in] geom Domain geometry, used for cell size and periodicity
    //! \param[in,out] rhs Right hand side to accumulate into
    //! \details Evaluates the non-conservative product via a pure per-cell
    //!   volume loop (no face access) that never touches neighbors directly.
    //!   To do that, it reads the riemannDeriv buffer already gathered from the
    //!   previous two face loops.
    void nonConservativeInt( const amrex::MultiFab& u,
                             const amrex::MultiFab& p,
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
        const auto& parr = p.array(mfi);
        const auto& rdarr = riemannDeriv.array(mfi);
        const auto& rhsarr = rhs.array(mfi);
        const auto& box = mfi.validbox();

        tk::real volm = dx[0]*dx[1]*dx[2];

        amrex::LoopOnCpu( box, [&] ( int i, int j, int k) {
          ncn.fill(0.0);

          // Bulk properties
          tk::real rhob(0.0);
          amrex::GpuArray< tk::real, 3 > dap{{ 0, 0, 0 }};
          for (int m=0; m<nmat; ++m) {
            // density
            rhob += uarr(i,j,k,densityIdx(nmat,m));

            // pressure gradient
            for (int idir=0; idir<3; ++idir)
              dap[idir] += rdarr(i,j,k,3*m+idir);
          }
          // velocity
          amrex::GpuArray< tk::real, 3 > vel{{ parr(i,j,k,velocityIdx(nmat,0)),
                                               parr(i,j,k,velocityIdx(nmat,1)),
                                               parr(i,j,k,velocityIdx(nmat,2)) }};

          // Material properties
          for (int m=0; m<nmat; ++m) {
            Ymat[m] = uarr(i,j,k,densityIdx(nmat,m)) / rhob;
          }

          // Non-conservative terms
          for (int m=0; m<nmat; ++m) {
            // volume fraction
            ncn[volfracIdx(nmat,m)] = uarr(i,j,k,volfracIdx(nmat,m))
                                    * rdarr(i,j,k,3*nmat);
            // continuity
            ncn[densityIdx(nmat,m)] = 0.0;
            // momentum
            for (int idir=0; idir<3; ++idir)
              ncn[momentumIdx(nmat,idir)] = 0.0;
            // energy
            for (int idir=0; idir<3; ++idir)
              ncn[energyIdx(nmat,m)] -= vel[idir] * ( Ymat[m]*dap[idir]
                - rdarr(i,j,k,3*m+idir) );
          }

          // TODO(user): pressure/velocity-gradient-style non-conservative
          // source terms per material, using rdarr(i,j,k,:) (populated by
          // surfInt()/bndSurfInt(), see riemannDerivNComp() for layout:
          // 3*nmat pressure-derivative terms then 1 Riemann-velocity
          // term), reading uarr(i,j,k,:)/parr(i,j,k,:) for the local
          // state, and accumulating into src[0..nmat) before scattering
          // into rhsarr(i,j,k,:).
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

    //! \brief Compute the right hand side
    //! \param[in] t Physical time
    //! \param[in] u Solution state
    //! \param[in] p Primitive variable vector
    //! \param[in] geom Domain geometry
    //! \param[in] bcrec Per-direction low/high boundary condition types
    //! \param[in,out] rhs Right hand side to fill
    //! \param[in,out] riemannDeriv Per-cell derivative buffer to fill
    //! \details Accumulates the interior-face, boundary-face, volume,
    //!   physics-source, and pressure-relaxation contributions. DGIMEX
    //!   communicates rhs and riemannDeriv before adding the non-conservative
    //!   integral.
    void rhs( [[maybe_unused]] tk::real t,
              const amrex::MultiFab& u,
              const amrex::MultiFab& p,
              const amrex::Geometry& geom,
              const amrex::Vector< amrex::BCRec >& bcrec,
              amrex::MultiFab& rhs,
              amrex::MultiFab& riemannDeriv ) const
    {
      rhs.setVal( 0.0 );
      riemannDeriv.setVal( 0.0 );

      surfInt( u, p, geom, rhs, riemannDeriv );
      bndSurfInt( u, p, geom, bcrec, rhs, riemannDeriv );
      if (m_inputdeck.get< tag::ndof >() > 1) volInt( u, p, rhs );

      for (const auto& phys : m_physics) phys.physSrc( rhs );

      if (m_inputdeck.get< tag::multimat, tag::prelax >())
        pressureRelaxationInt( u, p, geom, rhs );
    }

    //! \brief Update primitive quantities from the solution state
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

    //! \brief Compute allowable time step size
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

    //! \brief Compute specific total energy (skeleton, empty)
    //! \param[in] e Element id for which specific total energy is required
    //! \return Specific total energy
    tk::real sp_totalenergy( [[maybe_unused]] std::size_t e ) const
    { return 0.0; }

  private:
    const inciter::ctr::InputDeck& m_inputdeck;  //!< Parsed input deck
    std::size_t m_ncomp;                   //!< Number of component eqns
    std::size_t m_nmat;                    //!< Number of materials
    std::size_t m_nprim;                   //!< Number of primitive vars
    std::vector< PhysicsTerm > m_physics;  //!< Stacked physics contributions
    std::vector< inciter::EOS > m_mat_blk; //!< Material EOS block
};

} // inciterhex::

#endif // MultiMatHex_h
