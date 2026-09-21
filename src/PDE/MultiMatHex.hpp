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
#include "PhysicsTerm.hpp"
#include "Types.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"
#include "EOS/EOS.hpp"
#include "MultiMatIndexing.hpp"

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
      m_mat_blk(makeMatBlk()) {}

    //! Number of scalar components in this PDE system
    //! \return The number of scalar components in this PDE system
    std::size_t ncomp() const { return m_ncomp; }

    //! Find the number of primitive quantities required for this PDE system
    //! \return The number of primitive quantities required for this PDE system
    std::size_t nprim() const
    {
      auto nmat = m_inputdeck.get< tag::multimat, tag::nmat >();
      const auto& solidx = m_inputdeck.get< tag::matidxmap, tag::solidx >();

      // individual material pressures and three velocity components
      std::size_t np(nmat+3);

      for (std::size_t k=0; k<nmat; ++k) {
        if (solidx[k] > 0) {
          // individual material Cauchy stress tensor components
          np += 6;
        }
      }

      return np;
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

    //! Set initial conditions in the solution state
    void initialize( amrex::MultiFab& u ) const
    {
      auto s = Problem::initialize( m_inputdeck, m_ncomp, m_mat_blk );

      for (std::size_t c=0; c<m_ncomp; ++c)
        u.setVal( s[c], static_cast<int>(c), 1 );
    }

    //! Add a physics term's contribution to this PDE
    void addPhysics( PhysicsTerm p ) { m_physics.push_back( std::move(p) ); }

    //! \brief Compute the right hand side (skeleton, empty)
    //! \param[in] t Physical time
    //! \param[in] u Solution state
    //! \param[in] p Primitive variable vector
    //! \param[in,out] rhs Right hand side to fill
    void rhs( [[maybe_unused]] tk::real t,
              [[maybe_unused]] const amrex::MultiFab& u,
              [[maybe_unused]] const amrex::MultiFab& p,
              [[maybe_unused]] amrex::MultiFab& rhs ) const {}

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

      for (amrex::MFIter mfi(u); mfi.isValid(); ++mfi) {
        const auto& uarr = u.array(mfi);
        const auto& parr = p.array(mfi);
        const auto& box = mfi.validbox();

        amrex::LoopOnCpu( box, [&] (int i, int j, int k) {
          tk::real vmag(0.0);
          for (std::size_t idir=0; idir<3; ++idir) {
            auto v = parr(i,j,k,static_cast<int>(velocityIdx(m_nmat,idir)));
            vmag += v*v;
          }
          vmag = std::sqrt(vmag);

          tk::real a(0.0), rhomix(0.0);
          for (std::size_t m=0; m<m_nmat; ++m) {
            auto alm = uarr(i,j,k,static_cast<int>(volfracIdx(m_nmat,m)));
            auto arhom = uarr(i,j,k,static_cast<int>(densityIdx(m_nmat,m)));
            auto apm = parr(i,j,k,static_cast<int>(pressureIdx(m_nmat,m)));
            auto am = m_mat_blk[m].template compute< inciter::EOS::soundspeed >(
              arhom, apm, alm, m );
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

    //! Names of integral quantities to be output to diagnostics file
    //! (skeleton, empty)
    std::vector< std::string > names() const { return {}; }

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
