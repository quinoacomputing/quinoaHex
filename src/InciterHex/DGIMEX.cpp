// *****************************************************************************
/*!
  \file      src/InciterHex/DGIMEX.cpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Discontinuous Galerkin method with IMEX-RK for inciterhex
*/
// *****************************************************************************

#include "DGIMEX.hpp"
#include "NoWarning/AMReX_FillPatchUtil.hpp"

using inciterhex::DGIMEX;

const std::array< std::array< tk::real, 3 >, 2 >
DGIMEX::rkcoef{{ {{ 0.0, 3.0/4.0, 1.0/3.0 }}, {{ 1.0, 1.0/4.0, 2.0/3.0 }} }};

void
DGIMEX::setup( const amrex::BoxArray& ba,
               const amrex::DistributionMapping& dm,
               const amrex::Geometry& geom,
               const amrex::Vector< amrex::BCRec >& bcrec )
// *****************************************************************************
// Allocate and set up the scheme's solution state
//! \param[in] ba Domain decomposition into boxes
//! \param[in] dm Box-to-rank distribution
//! \param[in] geom Domain geometry, used to compute cell volume
//! \param[in] bcrec Per-direction low/high boundary condition types
// *****************************************************************************
{
  const auto ncomp = static_cast<int>(m_pde.ncomp());

  m_pde.setup( ba, dm );

  // Allocations
  m_u = amrex::MultiFab( ba, dm, ncomp, /* nghost = */ 1 );
  m_p = amrex::MultiFab( ba, dm, static_cast<int>(m_pde.nprim()),
                         /* nghost = */ 1 );
  m_un = amrex::MultiFab( ba, dm, ncomp, /* nghost = */ 1 );
  m_rhs = amrex::MultiFab( ba, dm, ncomp, /* nghost = */ 1 );
  for (int dir=0; dir<AMREX_SPACEDIM; ++dir) {
    const auto d = static_cast<std::size_t>(dir);
    const auto faceBoxes =
      amrex::convert( ba, amrex::IntVect::TheDimensionVector(dir) );
    m_faceFlux[d] = amrex::MultiFab(
      faceBoxes, dm, ncomp, /* nghost = */ 0 );
    m_faceRiemann[d] = amrex::MultiFab( faceBoxes, dm,
      static_cast<int>(m_pde.riemannFaceNComp()), /* nghost = */ 0 );
  }
  m_srcFlag = amrex::iMultiFab( ba, dm, /* ncomp = */ 1, /* nghost = */ 0 );

  // Initialization
  m_pde.initialize( m_u, geom );
  const auto* dx = geom.CellSize();
  m_voln = dx[0] * dx[1] * dx[2];
  m_geom = geom;
  m_bcrec = bcrec;

  updateBndryAndPrimitives();
  m_srcFlag.setVal( 0 );
}

void
DGIMEX::updateBndryAndPrimitives()
// *****************************************************************************
// Update solution boundaries and primitives from the conserved state
// *****************************************************************************
{
  m_u.FillBoundary( m_geom.periodicity() );
  m_pde.updatePrimitives( m_u, m_p );
  m_p.FillBoundary( m_geom.periodicity() );
}

amrex::Interpolater*
DGIMEX::prolongation() const
// *****************************************************************************
// Return the coarse-to-fine prolongation operator for DGIMEX
//! \return Piecewise-constant prolongation operator
// *****************************************************************************
{
  return &amrex::pc_interp;
}

void
DGIMEX::beginStep()
// *****************************************************************************
// Save the solution at the start of a Runge-Kutta step
// *****************************************************************************
{
  amrex::MultiFab::Copy( m_un, m_u, 0, 0, m_u.nComp(), /* nghost = */ 1 );
}

tk::real
DGIMEX::stageTime( std::size_t stage, tk::real t, tk::real dt ) const
// *****************************************************************************
// Compute the physical time of a Runge-Kutta stage
//! \param[in] stage Runge-Kutta stage index
//! \param[in] t Physical time at the start of the step
//! \param[in] dt Time step size
//! \return Physical stage time
// *****************************************************************************
{
  Assert( stage < m_nstage, "Runge-Kutta stage index out of bounds" );
  if (stage == 1) return t + dt;
  if (stage == 2) return t + 0.5*dt;
  return t;
}

void
DGIMEX::computeStage( [[maybe_unused]] tk::real t )
// *****************************************************************************
// Compute face-centered data for a Runge-Kutta stage
//! \param[in] t Physical stage time
// *****************************************************************************
{
  // Compute fluxes and Riemann data
  m_pde.computeFaceFluxes(
    m_u, m_p, m_geom, m_bcrec, m_faceFlux, m_faceRiemann );
}

void
DGIMEX::assembleStage( tk::real t )
// *****************************************************************************
// Assemble the right hand side for one Runge-Kutta stage
//! \param[in] t Physical stage time
// *****************************************************************************
{
  m_pde.rhs(
    t, m_u, m_p, m_geom, m_faceFlux, m_faceRiemann, m_srcFlag, m_rhs );
}

void
DGIMEX::updateStage( std::size_t stage, [[maybe_unused]] tk::real t,
                      tk::real dt )
// *****************************************************************************
// Apply one SSP-RK3 stage update after coarse–fine synchronization
//! \param[in] stage Runge-Kutta stage index
//! \param[in] t Physical stage time
//! \param[in] dt Time step size
// *****************************************************************************
{
  Assert( stage < m_nstage, "Runge-Kutta stage index out of bounds" );
  const auto ncomp = static_cast<int>(m_pde.ncomp());

  amrex::MultiFab::Saxpy( m_u, dt/m_voln, m_rhs, 0, 0, ncomp,
    /* nghost = */ 0 );
  amrex::MultiFab::LinComb(
    m_u, rkcoef[0][stage], m_un, 0, rkcoef[1][stage], m_u, 0,
    0, ncomp, /* nghost = */ 0 );
}
