// *****************************************************************************
/*!
  \file      src/PDE/Problem/BoxInitialization.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     User-defined box initial conditions
*/
// *****************************************************************************
#ifndef BoxInitialization_h
#define BoxInitialization_h

#include <array>
#include <vector>

#include "Exception.hpp"
#include "EOS/EOS.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"
#include "MultiMatIndexing.hpp"
#include "NoWarning/AMReX_Array.hpp"

namespace inciterhex {

inline amrex::GpuArray< tk::real, MaxNumComp > initializeBox(
  const std::vector< inciter::EOS >& mat_blk,
  int nmat,
  tk::real alphamin,
  tk::real t,
  const inciter::ctr::boxList& box,
  tk::real V_ex,
  tk::real bgpre,
  tk::real bgtemp )
// *****************************************************************************
//! Construct a multi-material state for one user-defined IC box
//! \param[in] mat_blk Material EOS objects
//! \param[in] nmat Number of materials
//! \param[in] alphamin Minimum material volume fraction
//! \param[in] t Physical initialization time
//! \param[in] box User-defined box configuration
//! \param[in] V_ex Exact geometric volume of the box
//! \param[in] bgpre Background pressure
//! \param[in] bgtemp Background temperature
//! \return Conservative state initialized for the box
// *****************************************************************************
{
  amrex::GpuArray< tk::real, MaxNumComp > s{};

  // user-specified box params
  const auto boxmatid = box.get< tag::materialid >() - 1;
  const auto& vel = box.get< tag::velocity >();
  const auto initiate = box.get< tag::initiate >();
  const auto boxmass = box.get< tag::mass >();
  const auto boxenergy = box.get< tag::energy >();
  const auto energy_content = box.get< tag::energy_content >();
  const auto boxpressure = box.get< tag::pressure >();
  const auto boxtemp = box.get< tag::temperature >();

  // material volume fractions
  for (int k=0; k<nmat; ++k)
    s[volfracIdx(nmat,k)] = k == static_cast<int>(boxmatid)
      ? 1.0 - static_cast<tk::real>(nmat-1)*alphamin : alphamin;

  tk::real u = vel[0], v = vel[1], w = vel[2];
  tk::real pressure(0.0), temperature(0.0), specific_energy(0.0);
  std::vector< tk::real > rhok(static_cast<std::size_t>(nmat), 0.0);

  // [I] Compute states inside IC box/block based on the type of user input.

  // 1. User-specified mass, specific energy (J/m^3) and volume of box
  if (boxmass > 0.0) {
    if (energy_content <= 1.0e-12)
      Throw( "IC box energy content must be nonzero" );

    // determine density and energy of material in the box
    rhok[boxmatid] = boxmass / V_ex;
    specific_energy = energy_content / rhok[boxmatid];
    const auto vf = s[volfracIdx(nmat,static_cast<int>(boxmatid))];

    // Determine pressure and temperature:
    // Since initiate type 'linear' assigns the background IC values to all
    // nodes within a box at initialization (followed by adding a time-dependent
    // energy source term representing a propagating wave-front), the pressure
    // in the box needs to be set to background pressure.
    if (initiate == inciter::ctr::InitiateType::LINEAR && t < 1.0e-12) {
      if (boxmass <= 1.0e-12 || energy_content <= 1.0e-12 ||
          bgpre <= 1.0e-12 || bgtemp <= 1.0e-12)
        Throw( "IC box linear initiation requires mass, energy content, "
               "background pressure, and background temperature" );

      pressure = bgpre;
      auto energy = mat_blk[boxmatid].compute< inciter::EOS::totalenergy >(
        vf*rhok[boxmatid], u, v, w, vf*pressure, vf );
      temperature = mat_blk[boxmatid].compute< inciter::EOS::temperature >(
        vf*rhok[boxmatid], u, v, w, energy, vf );

      // if the above density and pressure lead to an invalid thermodynamic
      // state (negative temperature/energy), change temperature to background
      // temperature and use corresponding density.
      if (temperature < 0.0 || energy < 0.0) {
        temperature = bgtemp;
        rhok[boxmatid] = mat_blk[boxmatid].compute< inciter::EOS::density >(
          pressure, temperature );
        specific_energy = energy_content / rhok[boxmatid];
      }
    }
    // For initiate type 'impulse', pressure and temperature are determined from
    // energy content that needs to be dumped into the box at IC.
    else if (initiate == inciter::ctr::InitiateType::IMPULSE) {
      pressure = mat_blk[boxmatid].compute< inciter::EOS::pressure >(
        vf*rhok[boxmatid], u, v, w, vf*rhok[boxmatid]*specific_energy, vf,
        boxmatid );
      temperature = mat_blk[boxmatid].compute< inciter::EOS::temperature >(
        vf*rhok[boxmatid], u, v, w, vf*rhok[boxmatid]*specific_energy, vf );
    }
    else Throw( "IC box initiation type is not implemented" );

    // find density of trace material quantities in the box based on pressure
    for (int k=0; k<nmat; ++k)
      if (k != static_cast<int>(boxmatid))
        rhok[static_cast<std::size_t>(k)] =
          mat_blk[static_cast<std::size_t>(k)].compute< inciter::EOS::density >(
          pressure, temperature );
  }
  // 2. User-specified temperature, pressure and velocity in box
  else {
    for (int k=0; k<nmat; ++k)
      rhok[static_cast<std::size_t>(k)] =
        mat_blk[static_cast<std::size_t>(k)].compute< inciter::EOS::density >(
        boxpressure, boxtemp );
    if (boxpressure > 0.0) pressure = boxpressure;
    if (boxenergy > 0.0)
      Throw( "IC box energy is not implemented for multimat" );
  }

  // [II] Finally initialize the solution vector
  tk::real bulk_density(0.0);
  for (int k=0; k<nmat; ++k) {
    const auto sk = s[volfracIdx(nmat,k)];
    const auto arho = sk*rhok[static_cast<std::size_t>(k)];
    s[densityIdx(nmat,k)] = arho;
    bulk_density += arho;
    if (boxmass > 0.0 && k == static_cast<int>(boxmatid) &&
      initiate == inciter::ctr::InitiateType::IMPULSE) {
      s[energyIdx(nmat,k)] =
        sk*rhok[static_cast<std::size_t>(k)]*specific_energy;
    }
    else {
      s[energyIdx(nmat,k)] =
        mat_blk[static_cast<std::size_t>(k)].compute< inciter::EOS::totalenergy >(
        arho, u, v, w, sk*pressure, sk );
    }
  }
  s[momentumIdx(nmat,0)] = bulk_density*u;
  s[momentumIdx(nmat,1)] = bulk_density*v;
  s[momentumIdx(nmat,2)] = bulk_density*w;
  return s;
}

} // inciterhex::

#endif // BoxInitialization_h
