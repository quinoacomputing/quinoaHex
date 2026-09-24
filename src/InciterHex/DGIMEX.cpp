// *****************************************************************************
/*!
  \file      src/InciterHex/DGIMEX.cpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Discontinuous Galerkin method with IMEX-RK for inciterhex
*/
// *****************************************************************************

#include "DGIMEX.hpp"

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

  // Allocations
  m_u = amrex::MultiFab( ba, dm, ncomp, /* nghost = */ 1 );
  m_p = amrex::MultiFab( ba, dm, static_cast<int>(m_pde.nprim()),
                         /* nghost = */ 1 );
  m_un = amrex::MultiFab( ba, dm, ncomp, /* nghost = */ 1 );
  m_rhs = amrex::MultiFab( ba, dm, ncomp, /* nghost = */ 1 );
  m_srcFlag = amrex::iMultiFab( ba, dm, /* ncomp = */ 1, /* nghost = */ 0 );

  // Initialization
  m_pde.initialize( m_u, geom );
  m_u.FillBoundary( geom.periodicity() );
  m_pde.updatePrimitives( m_u, m_p );
  m_p.FillBoundary( geom.periodicity() );

  const auto* dx = geom.CellSize();
  m_voln = dx[0] * dx[1] * dx[2];
  m_geom = geom;
  m_bcrec = bcrec;

  m_srcFlag.setVal( 0 );
}

void
DGIMEX::step( tk::real t, tk::real dt )
// *****************************************************************************
// Advance the solution by one time step using SSP-RK3
//! \param[in] t Physical time at the start of the step
//! \param[in] dt Time step size
//! \details Explicit 3-stage SSP-RK3 (Shu-Osher), the same scheme as
//!   Inciter's DG::solve() (src/Inciter/DG.cpp). Cell volume (m_voln) is
//!   snapshotted once, at stage 0, since AMR is assumed to regrid only at
//!   step boundaries, not between the 3 stages within a step -- so, unlike
//!   DG::solve(), no separate per-stage volume register is needed.
// *****************************************************************************
{
  const auto ncomp = static_cast<int>(m_pde.ncomp());

  for (std::size_t s=0; s<m_nstage; ++s) {
    if (s == 0)
      amrex::MultiFab::Copy( m_un, m_u, 0, 0, ncomp, /* nghost = */ 1 );

    tk::real stagetime = t;
    if (s == 1) stagetime = t + dt;
    else if (s == 2) stagetime = t + 0.5*dt;

    m_pde.rhs( stagetime, m_u, m_p, m_geom, m_bcrec, m_rhs );

    // m_u = rkcoef[0][s]*m_un + rkcoef[1][s]*(m_u + dt*m_rhs)
    amrex::MultiFab::Saxpy( m_u, dt, m_rhs, 0, 0, ncomp, /* nghost = */ 0 );
    amrex::MultiFab::LinComb( m_u, rkcoef[0][s], m_un, 0, rkcoef[1][s], m_u, 0,
                               0, ncomp, /* nghost = */ 0 );

    m_u.FillBoundary( m_geom.periodicity() );
    m_pde.updatePrimitives( m_u, m_p );
    m_p.FillBoundary( m_geom.periodicity() );
  }
}
