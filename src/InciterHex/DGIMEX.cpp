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

void
DGIMEX::setup( const amrex::BoxArray& ba, const amrex::DistributionMapping& dm )
// *****************************************************************************
//  Allocate and set up the scheme's solution state
//! \param[in] ba Domain decomposition into boxes
//! \param[in] dm Box-to-rank distribution
// *****************************************************************************
{
  m_u = amrex::MultiFab( ba, dm, static_cast<int>(m_pde.ncomp()),
                         /* nghost = */ 1 );
  m_pde.initialize( m_u );
  m_p = amrex::MultiFab( ba, dm, /* ncomp = */ 1, /* nghost = */ 1 );
  m_p.setVal( 0.0 );
}
