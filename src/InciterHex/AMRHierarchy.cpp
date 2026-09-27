// *****************************************************************************
/*!
  \file      src/InciterHex/AMRHierarchy.cpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     AMReX adaptive mesh hierarchy for inciterhex
*/
// *****************************************************************************

#if defined(__clang__)
  #pragma clang diagnostic push
  #pragma clang diagnostic ignored "-Wcast-align"
#endif

#include "AMRHierarchy.hpp"
#include "NoWarning/AMReX_FillPatchUtil.hpp"
#include "NoWarning/AMReX_MultiFabUtil.hpp"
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

inciterhex::HexScheme
AMRHierarchy::createScheme(
  int lev,
  const amrex::BoxArray& ba,
  const amrex::DistributionMapping& dm ) const
// *****************************************************************************
// Construct the hierarchy-selected scheme and allocate one level's state
//! \param[in] lev AMR level
//! \param[in] ba Domain decomposition into boxes
//! \param[in] dm Box-to-rank distribution
//! \return Initialized scheme with storage for the specified level
// *****************************************************************************
{
  HexScheme s( m_schemeType,
               m_inputdeck.get< tag::pde >(),
               m_inputdeck.get< tag::multimat, tag::problem >(),
               m_inputdeck );
  s.setup( ba, dm, Geom(lev), m_bcrec );
  return s;
}

bool
AMRHierarchy::adapt( uint64_t it, tk::real time )
// *****************************************************************************
// Adapt the hierarchy at a completed-step boundary when scheduled
//! \param[in] it Completed time-step count
//! \param[in] time Physical time
//! \return True if a scheduled adaptation event occurred
// *****************************************************************************
{
  const auto frequency =
    m_inputdeck.get< tag::amr, tag::frequency >();
  if (maxLevel() == 0 || frequency == 0 || it % frequency != 0) return false;

  // AMR adaptation cycle:
  // 1. fill ghost cells on every currently existing level
  for (int lev=0; lev<=finestLevel(); ++lev) fillPatch( lev, time );
  // 2. regrid beginning from level 0
  amrex::AmrCore::regrid( 0, time );
  // 3. average fine-level data back onto covered coarse cells
  averageDown();
  // 4. fills ghost cells again, now using the new hierarchy
  for (int lev=0; lev<=finestLevel(); ++lev) fillPatch( lev, time );

  return true;
}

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
  s.emplace( createScheme(lev,ba,dm) );
}

void
AMRHierarchy::MakeNewLevelFromCoarse(
  int lev,
  amrex::Real time,
  const amrex::BoxArray& ba,
  const amrex::DistributionMapping& dm )
// *****************************************************************************
// Create a new level from a coarser level
//! \param[in] lev AMR level to create
//! \param[in] time Physical time
//! \param[in] ba Domain decomposition into boxes
//! \param[in] dm Box-to-rank distribution
// *****************************************************************************
{
  auto& s = m_scheme[static_cast<std::size_t>(lev)];
  s.emplace( createScheme(lev,ba,dm) );
  interpolateFromCoarse( lev, time );
}

void
AMRHierarchy::RemakeLevel(
  int lev,
  amrex::Real time,
  const amrex::BoxArray& ba,
  const amrex::DistributionMapping& dm )
// *****************************************************************************
// Rebuild an existing level on a new grid layout
//! \param[in] lev AMR level to rebuild
//! \param[in] time Physical time
//! \param[in] ba Domain decomposition into boxes
//! \param[in] dm Box-to-rank distribution
// *****************************************************************************
{
  auto replacement = createScheme( lev, ba, dm );
  auto& dest = replacement.solutionVec();
  auto& coarse = scheme(lev-1).solutionVec();
  auto& old = scheme(lev).solutionVec();
  const auto ncomp = dest.nComp();
  const auto bcs = boundaryConditions( ncomp );
  amrex::Vector< amrex::MultiFab* > coarseSource{ &coarse };
  amrex::Vector< amrex::MultiFab* > fineSource{ &old };
  amrex::Vector< amrex::Real > sourceTime{ time };
  amrex::PhysBCFunctNoOp coarseBC;
  amrex::PhysBCFunctNoOp fineBC;

  amrex::FillPatchTwoLevels(
    dest, dest.nGrowVect(), time, coarseSource, sourceTime,
    fineSource, sourceTime, 0, 0, ncomp, Geom(lev-1), Geom(lev),
    coarseBC, 0, fineBC, 0, refRatio(lev-1),
    replacement.prolongation(), bcs, 0 );

  // Re-compute primitives and fill halo cells
  replacement.updateBndryAndPrimitives();

  // Replace old level with replacement
  m_scheme[static_cast<std::size_t>(lev)] = std::move(replacement);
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
//! \details Tagging is intentionally empty until the fixed internal estimator
//!   is implemented in the tagging increment.
// *****************************************************************************
{}

void
AMRHierarchy::interpolateFromCoarse( int lev, tk::real time )
// *****************************************************************************
// Initialize a fine level by interpolation from its coarse parent
//! \param[in] lev Fine AMR level
//! \param[in] time Physical time
// *****************************************************************************
{
  Assert( lev > 0, "Cannot interpolate level zero from a coarse level" );
  auto& fine = scheme(lev).solutionVec();
  auto& coarse = scheme(lev-1).solutionVec();
  const auto ncomp = fine.nComp();
  const auto bcs = boundaryConditions( ncomp );
  amrex::PhysBCFunctNoOp coarseBC;
  amrex::PhysBCFunctNoOp fineBC;

  amrex::InterpFromCoarseLevel(
    fine, fine.nGrowVect(), time, coarse, 0, 0, ncomp,
    Geom(lev-1), Geom(lev), coarseBC, 0, fineBC, 0,
    refRatio(lev-1), scheme(lev).prolongation(), bcs, 0 );

  // Re-compute primitives and fill halo cells
  scheme(lev).updateBndryAndPrimitives();
}

void
AMRHierarchy::fillPatch( int lev, tk::real time )
// *****************************************************************************
// Fill a level's same-level and coarse/fine ghost cells
//! \param[in] lev AMR level
//! \param[in] time Physical time
// *****************************************************************************
{
  if (lev != 0) {
    auto& fine = scheme(lev).solutionVec();
    auto& coarse = scheme(lev-1).solutionVec();
    const auto ncomp = fine.nComp();
    const auto bcs = boundaryConditions( ncomp );
    amrex::Vector< amrex::MultiFab* > coarseSource{ &coarse };
    amrex::Vector< amrex::MultiFab* > fineSource{ &fine };
    amrex::Vector< amrex::Real > sourceTime{ time };
    amrex::PhysBCFunctNoOp coarseBC;
    amrex::PhysBCFunctNoOp fineBC;

    amrex::FillPatchTwoLevels(
      fine, fine.nGrowVect(), time, coarseSource, sourceTime,
      fineSource, sourceTime, 0, 0, ncomp, Geom(lev-1), Geom(lev),
      coarseBC, 0, fineBC, 0, refRatio(lev-1),
      scheme(lev).prolongation(), bcs, 0 );
  }

  // Re-compute primitives and fill halo cells
  scheme(lev).updateBndryAndPrimitives();
}

void
AMRHierarchy::averageDown()
// *****************************************************************************
// Average fine conserved states onto covered coarse cells
// *****************************************************************************
{
  for (int lev=finestLevel(); lev>0; --lev) {
    const auto& fine = scheme(lev).solutionVec();
    auto& coarse = scheme(lev-1).solutionVec();
    amrex::average_down( fine, coarse, 0, fine.nComp(), refRatio(lev-1) );
  }
}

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

#if defined(__clang__)
  #pragma clang diagnostic pop
#endif
