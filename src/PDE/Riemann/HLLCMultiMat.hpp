// *****************************************************************************
/*!
  \file      src/PDE/Riemann/HLLCMultiMat.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     HLLC Riemann flux function for multi-material hydro
  \details   This file implements the HLLC Riemann solver for solids.
             Ref. Ndanou, S., Favrie, N., & Gavrilyuk, S. (2015). Multi-solid
             and multi-fluid diffuse interface model: Applications to dynamic
             fracture and fragmentation. Journal of Computational Physics, 295,
             523-555.
*/
// *****************************************************************************
#ifndef HLLCMultiMat_h
#define HLLCMultiMat_h

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "NoWarning/AMReX_Array.hpp"
#include "EOS/EOS.hpp"
#include "MultiMatIndexing.hpp"

namespace inciterhex {

//! HLLC approximate Riemann solver
struct HLLCMultiMat {

  //! HLLC approximate Riemann solver flux function
  //! \param[in] nmat Number of materials
  //! \param[in] ncomp Number of conserved variables in state vector
  //! \param[in] nprim Number of primitive vars stored in state vector
  //! \param[in] mat_blk Material EOS vector
  //! \param[in] fn Face/Surface normal
  //! \param[in] u Left and right unknown/state vector
  //! \param[in,out] riemVals Riemann-derived vars needed for non-conservative
  //!   product evaluations
  //! \return Riemann solution according to Harten-Lax-van Leer-Contact
  //! \note The function signature must follow tk::RiemannFluxFn
  static amrex::GpuArray< tk::real, MaxNumComp >
  flux( const int nmat,
        const int ncomp,
        [[maybe_unused]] const int nprim,
        const std::vector< inciter::EOS >& mat_blk,
        const amrex::GpuArray< tk::real, 3 >& fn,
        const amrex::GpuArray< amrex::GpuArray< tk::real, MaxNumComp >, 2 >& u,
        amrex::GpuArray< tk::real, MaxNumComp >& riemVals )
  {
    amrex::GpuArray< tk::real, MaxNumComp > flx{};

    // Primitive variables
    // -------------------------------------------------------------------------
    tk::real rhol(0.0), rhor(0.0);
    for (int k=0; k<nmat; ++k) {
      rhol += u[0][densityIdx(nmat, k)];
      rhor += u[1][densityIdx(nmat, k)];
    }

    auto ul = u[0][ncomp+velocityIdx(nmat, 0)];
    auto vl = u[0][ncomp+velocityIdx(nmat, 1)];
    auto wl = u[0][ncomp+velocityIdx(nmat, 2)];
    auto ur = u[1][ncomp+velocityIdx(nmat, 0)];
    auto vr = u[1][ncomp+velocityIdx(nmat, 1)];
    auto wr = u[1][ncomp+velocityIdx(nmat, 2)];

    // Outer states
    // -------------------------------------------------------------------------
    tk::real pl(0.0), pr(0.0);
    amrex::GpuArray< tk::real, MaxMat > apl{}, apr{};
    tk::real acl(0.0), acr(0.0);

    for (int k=0; k<nmat; ++k) {
      const auto kui = static_cast< std::size_t >(k);

      // Left state
      apl[k] = u[0][ncomp+pressureIdx(nmat, k)];
      pl += apl[k];
      auto amatl = mat_blk[kui].compute< inciter::EOS::soundspeed >(
        u[0][densityIdx(nmat, k)], apl[k], u[0][volfracIdx(nmat, k)], kui );

      // Right state
      apr[k] = u[1][ncomp+pressureIdx(nmat, k)];
      pr += apr[k];
      auto amatr = mat_blk[kui].compute< inciter::EOS::soundspeed >(
        u[1][densityIdx(nmat, k)], apr[k], u[1][volfracIdx(nmat, k)], kui );

      // Mixture speed of sound
      acl += u[0][densityIdx(nmat, k)] * amatl * amatl;
      acr += u[1][densityIdx(nmat, k)] * amatr * amatr;
    }
    acl = std::sqrt(acl/rhol);
    acr = std::sqrt(acr/rhor);

    // Face-normal velocities
    tk::real vnl = ul*fn[0] + vl*fn[1] + wl*fn[2];
    tk::real vnr = ur*fn[0] + vr*fn[1] + wr*fn[2];

    // Signal velocities
    auto Sl = std::min((vnl-acl), (vnr-acr));
    auto Sr = std::max((vnl+acl), (vnr+acr));
    auto Sm = ( rhor*vnr*(Sr-vnr) - rhol*vnl*(Sl-vnl) + pl-pr )
      /( rhor*(Sr-vnr) - rhol*(Sl-vnl) );

    // Middle-zone (star) variables
    // -------------------------------------------------------------------------
    tk::real pStar_l(0.0), pStar_r(0.0);
    amrex::GpuArray< tk::real, MaxMat > apStar_l{}, apStar_r{};
    // the pressure in the star zone is theoretically equivalent when derived
    // from the left or right state. However, there might be differences
    // numerically due to truncation etc. Hence two separate evaluations
    // are used.
    for (int k=0; k<nmat; ++k) {
      apStar_l[k] = apl[k] + u[0][densityIdx(nmat, k)]*(vnl-Sl)*(vnl-Sm);
      apStar_r[k] = apr[k] + u[1][densityIdx(nmat, k)]*(vnr-Sr)*(vnr-Sm);
      pStar_l += apStar_l[k];
      pStar_r += apStar_r[k];
    }
    auto uStar = u;

    for (int idir=0; idir<3; ++idir) {
      uStar[0][momentumIdx(nmat, idir)] =
        ( (Sl-vnl)*u[0][momentumIdx(nmat, idir)]
          + (pStar_l-pl)*fn[idir] ) / (Sl-Sm);
      uStar[1][momentumIdx(nmat, idir)] =
        ( (Sr-vnr)*u[1][momentumIdx(nmat, idir)]
          + (pStar_r-pr)*fn[idir] ) / (Sr-Sm);
    }

    for (int k=0; k<nmat; ++k) {
      // Left
      uStar[0][volfracIdx(nmat, k)] = u[0][volfracIdx(nmat, k)];
      uStar[0][densityIdx(nmat, k)] =
        (Sl-vnl) * u[0][densityIdx(nmat, k)] / (Sl-Sm);
      uStar[0][energyIdx(nmat, k)] =
        ( (Sl-vnl) * u[0][energyIdx(nmat, k)] - apl[k]*vnl
          + apStar_l[k]*Sm ) / (Sl-Sm);

      // Right
      uStar[1][volfracIdx(nmat, k)] = u[1][volfracIdx(nmat, k)];
      uStar[1][densityIdx(nmat, k)] =
        (Sr-vnr) * u[1][densityIdx(nmat, k)] / (Sr-Sm);
      uStar[1][energyIdx(nmat, k)] =
        ( (Sr-vnr) * u[1][energyIdx(nmat, k)] - apr[k]*vnr
          + apStar_r[k]*Sm ) / (Sr-Sm);
    }

    // Numerical fluxes
    // -------------------------------------------------------------------------
    if (Sl > 0.0) {

      for (int idir=0; idir<3; ++idir)
        flx[momentumIdx(nmat, idir)] =
          u[0][momentumIdx(nmat, idir)] * vnl + pl*fn[idir];

      for (int k=0; k<nmat; ++k) {
        flx[volfracIdx(nmat, k)] = u[0][volfracIdx(nmat, k)] * vnl;
        flx[densityIdx(nmat, k)] = u[0][densityIdx(nmat, k)] * vnl;
        flx[energyIdx(nmat, k)] = (u[0][energyIdx(nmat, k)] + apl[k]) * vnl;
      }

      // Quantities for non-conservative terms
      // Store Riemann-advected partial pressures
      for (int k=0; k<nmat; ++k)
        riemVals[k] = apl[k];
      // Store Riemann velocity
      riemVals[nmat] = vnl;
    }

    else if (Sl <= 0.0 && Sm > 0.0) {

      for (int idir=0; idir<3; ++idir)
        flx[momentumIdx(nmat, idir)] =
          uStar[0][momentumIdx(nmat, idir)] * Sm + pStar_l*fn[idir];

      for (int k=0; k<nmat; ++k) {
        flx[volfracIdx(nmat, k)] = uStar[0][volfracIdx(nmat, k)] * Sm;
        flx[densityIdx(nmat, k)] = uStar[0][densityIdx(nmat, k)] * Sm;
        flx[energyIdx(nmat, k)] = (uStar[0][energyIdx(nmat, k)] + apStar_l[k]) * Sm;
      }

      // Quantities for non-conservative terms
      // Store Riemann-advected partial pressures
      for (int k=0; k<nmat; ++k)
        riemVals[k] = apStar_l[k];
      // Store Riemann velocity
      riemVals[nmat] = Sm;
    }

    else if (Sm <= 0.0 && Sr >= 0.0) {

      for (int idir=0; idir<3; ++idir)
        flx[momentumIdx(nmat, idir)] =
          uStar[1][momentumIdx(nmat, idir)] * Sm + pStar_r*fn[idir];

      for (int k=0; k<nmat; ++k) {
        flx[volfracIdx(nmat, k)] = uStar[1][volfracIdx(nmat, k)] * Sm;
        flx[densityIdx(nmat, k)] = uStar[1][densityIdx(nmat, k)] * Sm;
        flx[energyIdx(nmat, k)] = (uStar[1][energyIdx(nmat, k)] + apStar_r[k]) * Sm;
      }

      // Quantities for non-conservative terms
      // Store Riemann-advected partial pressures
      for (int k=0; k<nmat; ++k)
        riemVals[k] = apStar_r[k];
      // Store Riemann velocity
      riemVals[nmat] = Sm;
    }

    else {

      for (int idir=0; idir<3; ++idir)
        flx[momentumIdx(nmat, idir)] =
          u[1][momentumIdx(nmat, idir)] * vnr + pr*fn[idir];

      for (int k=0; k<nmat; ++k) {
        flx[volfracIdx(nmat, k)] = u[1][volfracIdx(nmat, k)] * vnr;
        flx[densityIdx(nmat, k)] = u[1][densityIdx(nmat, k)] * vnr;
        flx[energyIdx(nmat, k)] = (u[1][energyIdx(nmat, k)] + apr[k]) * vnr;
      }

      // Quantities for non-conservative terms
      // Store Riemann-advected partial pressures
      for (int k=0; k<nmat; ++k)
        riemVals[k] = apr[k];
      // Store Riemann velocity
      riemVals[nmat] = vnr;
    }

    return flx;
  }
};

} // inciterhex::

#endif // HLLCMultiMat_h
