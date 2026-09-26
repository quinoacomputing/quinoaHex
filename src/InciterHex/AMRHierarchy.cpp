// *****************************************************************************
/*!
  \file      src/InciterHex/AMRHierarchy.cpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     AMReX adaptive mesh hierarchy for inciterhex
*/
// *****************************************************************************

#include "AMRHierarchy.hpp"
#include "Exception.hpp"

namespace {

amrex::AmrInfo
amrInfo( const inciter::ctr::InputDeck& inputdeck )
// *****************************************************************************
// Configure AMReX hierarchy
//! \param[in] inputdeck Parsed input deck
//! \return AMReX hierarchy configuration
// *****************************************************************************
{
  const auto levels = inputdeck.get< tag::amr, tag::levels >();
  const auto nlevel = levels + 1;

  amrex::AmrInfo info;
  info.max_level = static_cast<int>(levels);
  info.ref_ratio.assign( nlevel, amrex::IntVect(2) );
  info.blocking_factor.assign( nlevel, amrex::IntVect(1) );
  info.max_grid_size.assign( nlevel, amrex::IntVect(32) );
  info.n_error_buf.assign( nlevel, amrex::IntVect(1) );
  return info;
}

} // namespace

using inciterhex::AMRHierarchy;

AMRHierarchy::AMRHierarchy(
  const amrex::Geometry& level0Geom,
  const amrex::Vector< amrex::BCRec >& bcrec,
  const inciter::ctr::InputDeck& inputdeck ) :
  amrex::AmrCore( level0Geom, amrInfo(inputdeck) ),
  m_inputdeck( inputdeck ),
  m_bcrec( bcrec ),
  m_schemeType( inputdeck.get< tag::scheme >() ),
  m_scheme( static_cast<std::size_t>(maxLevel()+1) )
// *****************************************************************************
// Constructor
//! \param[in] level0Geom Geometry of the base AMR level
//! \param[in] bcrec Physical boundary conditions
//! \param[in] inputdeck Parsed input deck
// *****************************************************************************
{}

void
AMRHierarchy::MakeNewLevelFromScratch(
  int lev,
  [[maybe_unused]] amrex::Real time,
  const amrex::BoxArray& ba,
  const amrex::DistributionMapping& dm )
// *****************************************************************************
// Create and initialize a level from scratch
//! \param[in] lev AMR level
//! \param[in] time Physical time
//! \param[in] ba Domain decomposition into boxes
//! \param[in] dm Box-to-rank distribution
// *****************************************************************************
{
  Assert( lev == 0, "Initial AMR refinement is disabled" );
  auto& s = m_scheme[static_cast<std::size_t>(lev)];
  s.emplace( m_schemeType,
             m_inputdeck.get< tag::pde >(),
             m_inputdeck.get< tag::multimat, tag::problem >(),
             m_inputdeck );
  s->setup( ba, dm, Geom(lev), m_bcrec );
}

void
AMRHierarchy::MakeNewLevelFromCoarse(
  [[maybe_unused]] int lev,
  [[maybe_unused]] amrex::Real time,
  [[maybe_unused]] const amrex::BoxArray& ba,
  [[maybe_unused]] const amrex::DistributionMapping& dm )
// *****************************************************************************
// Create a new level from a coarser level
//! \param[in] lev AMR level to create
//! \param[in] time Physical time
//! \param[in] ba Domain decomposition into boxes
//! \param[in] dm Box-to-rank distribution
// *****************************************************************************
{
  Throw( "Runtime AMR level creation is not implemented yet" );
}

void
AMRHierarchy::RemakeLevel(
  [[maybe_unused]] int lev,
  [[maybe_unused]] amrex::Real time,
  [[maybe_unused]] const amrex::BoxArray& ba,
  [[maybe_unused]] const amrex::DistributionMapping& dm )
// *****************************************************************************
// Rebuild an existing level on a new grid layout
//! \param[in] lev AMR level to rebuild
//! \param[in] time Physical time
//! \param[in] ba Domain decomposition into boxes
//! \param[in] dm Box-to-rank distribution
// *****************************************************************************
{
  Throw( "Runtime AMR level rebuilding is not implemented yet" );
}

void
AMRHierarchy::ClearLevel( int lev )
// *****************************************************************************
// Release a level's solution state
//! \param[in] lev AMR level
// *****************************************************************************
{
  m_scheme[static_cast<std::size_t>(lev)].reset();
}

void
AMRHierarchy::ErrorEst(
  [[maybe_unused]] int lev,
  [[maybe_unused]] amrex::TagBoxArray& tags,
  [[maybe_unused]] amrex::Real time,
  [[maybe_unused]] int ngrow )
// *****************************************************************************
// Tag cells for refinement
//! \param[in] lev AMR level
//! \param[in,out] tags Cell-refinement tags
//! \param[in] time Physical time
//! \param[in] ngrow Number of tag ghost cells
//! \details Tagging is intentionally empty in the level-zero hierarchy
//!   increment. Runtime tagging and regridding are added in the next increment.
// *****************************************************************************
{}

inciterhex::HexScheme&
AMRHierarchy::scheme( int lev )
// *****************************************************************************
// Access a level's discretization scheme
//! \param[in] lev AMR level
//! \return Discretization scheme and solution state owned by the level
// *****************************************************************************
{
  Assert( lev >= 0 && lev < static_cast<int>(m_scheme.size()) &&
          m_scheme[static_cast<std::size_t>(lev)].has_value(),
          "AMR level is not initialized" );
  return *m_scheme[static_cast<std::size_t>(lev)];
}

const inciterhex::HexScheme&
AMRHierarchy::scheme( int lev ) const
// *****************************************************************************
// Const access to a level's discretization scheme
//! \param[in] lev AMR level
//! \return Discretization scheme and solution state owned by the level
// *****************************************************************************
{
  Assert( lev >= 0 && lev < static_cast<int>(m_scheme.size()) &&
          m_scheme[static_cast<std::size_t>(lev)].has_value(),
          "AMR level is not initialized" );
  return *m_scheme[static_cast<std::size_t>(lev)];
}
