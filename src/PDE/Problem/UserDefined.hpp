// *****************************************************************************
/*!
  \file      src/PDE/Problem/UserDefined.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     User-defined problem policy for inciterhex PDE classes
  \details   inciterhex's counterpart of
    src/PDE/MultiMat/Problem/UserDefined.hpp: computes a uniform
    background initial condition from tag::ic, mirroring
    MultiMatUserDefined::initialize()
    (src/PDE/MultiMat/Problem/UserDefined.cpp). Solid materials
    (deformation gradient) and box/mesh-block IC overrides are not
    ported.
*/
// *****************************************************************************
#ifndef UserDefined_h
#define UserDefined_h

#include <array>
#include <vector>

#include "Types.hpp"
#include "Exception.hpp"
#include "EOS/EOS.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"
#include "MultiMatIndexing.hpp"
#include "NoWarning/AMReX_Array.hpp"

namespace inciterhex {

//! User-defined problem policy
struct UserDefined {

  //! Compute the uniform background initial condition
  //! \param[in] inputdeck Parsed input deck
  // //! \param[in] ncomp Number of scalar components in this PDE system
  //! \param[in] mat_blk Material EOS block
  //! \return Values of all components
  static amrex::GpuArray< tk::real, MaxNumComp >
  initialize( const inciter::ctr::InputDeck& inputdeck, std::size_t /*ncomp*/,
              const std::vector< inciter::EOS >& mat_blk )
  {
    amrex::GpuArray< tk::real, MaxNumComp > s;

    int nmat = static_cast<int>(inputdeck.get< tag::multimat, tag::nmat >());
    auto alphamin = inputdeck.get< tag::multimat, tag::min_volumefrac >();

    const auto& ic = inputdeck.get< tag::ic >();
    int bgmatid = static_cast<int>(ic.get< tag::materialid >());
    const auto& bgvel = ic.get< tag::velocity >();
    auto bgpre = ic.get< tag::pressure >();
    auto bgtemp = ic.get< tag::temperature >();

    if (bgtemp < 1e-12) Throw( "No background temperature IC" );
    if (bgpre < 1e-12) Throw( "No background pressure IC" );

    for (int k=0; k<nmat; ++k) {
      s[ volfracIdx(nmat,k) ] =
        (k == bgmatid-1) ?
          1.0 - static_cast<tk::real>(nmat-1)*alphamin : alphamin;
    }

    tk::real u = bgvel[0], v = bgvel[1], w = bgvel[2];
    tk::real rb = 0.0;
    for (int k=0; k<nmat; ++k) {
      std::size_t kui = static_cast< std::size_t >(k);
      auto rhok = mat_blk[kui].compute< inciter::EOS::density >(bgpre, bgtemp);
      auto arho = s[ volfracIdx(nmat,k) ] * rhok;
      s[ densityIdx(nmat,k) ] = arho;
      s[ energyIdx(nmat,k) ] =
        mat_blk[kui].compute< inciter::EOS::totalenergy >( arho, u, v, w,
          s[volfracIdx(nmat,k)]*bgpre, s[volfracIdx(nmat,k)],
          std::array< std::array< tk::real, 3 >, 3 >{{}} );
      rb += arho;
    }
    s[ momentumIdx(nmat,0) ] = rb * u;
    s[ momentumIdx(nmat,1) ] = rb * v;
    s[ momentumIdx(nmat,2) ] = rb * w;

    return s;
  }
};

} // inciterhex::

#endif // UserDefined_h
