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

#include <algorithm>
#include <cmath>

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
  m_scheme( static_cast<std::size_t>(maxLevel()+1) ),
  m_fluxRegister( static_cast<std::size_t>(maxLevel()+1) ),
  m_taggingEnabled( false )
// *****************************************************************************
// Constructor
//! \param[in] level0Geom Geometry of the base AMR level
//! \param[in] bcrec Physical boundary conditions
//! \param[in] inputdeck Parsed input deck
// *****************************************************************************
{}

tk::real
AMRHierarchy::dt() const
// *****************************************************************************
// Compute the hierarchy-wide allowable time step size
//! \return Minimum allowable time step over all active levels
// *****************************************************************************
{
  auto mindt = scheme(0).dt();
  for (int lev=1; lev<=finestLevel(); ++lev)
    mindt = std::min( mindt, scheme(lev).dt() );
  return mindt;
}

inciterhex::AMRDiagnostics
AMRHierarchy::diagnostics() const
// *****************************************************************************
// Compute diagnostics over the non-overlapping composite hierarchy
//! \return Composite residual norms and total energy
// *****************************************************************************
{
  const auto ncomp = scheme(0).solutionVec().nComp();
  AMRDiagnostics d{
    std::vector< tk::real >(static_cast<std::size_t>(ncomp), 0.0),
    0.0 };

  // Loop over all AMR levels
  for (int lev=0; lev<=finestLevel(); ++lev) {
    const auto& currentScheme = scheme(lev);
    const auto& u = currentScheme.solutionVec();
    const auto& un = currentScheme.previousSolutionVec();

    // Mask that determines overlapping regions
    amrex::iMultiFab mask(
      u.boxArray(), u.DistributionMap(), /* ncomp = */ 1, /* ngrow = */ 0 );
    mask.setVal( 1 );

    // If current level is coarse, mask the region with fine-mesh coverage
    if (lev < finestLevel())
      mask = amrex::makeFineMask(
        u, boxArray(lev+1), refRatio(lev), /* crse_value = */ 1,
        /* fine_value = */ 0 );

    // Actual residual calcuations
    const auto* dx = Geom(lev).CellSize();
    const auto cellVolume = dx[0] * dx[1] * dx[2];
    for (amrex::MFIter mfi(u); mfi.isValid(); ++mfi) {
      const auto& uarr = u.const_array(mfi);
      const auto& unarr = un.const_array(mfi);
      const auto& marr = mask.const_array(mfi);
      amrex::LoopOnCpu( mfi.validbox(), [&] (int i, int j, int k) {
        if (marr(i,j,k) == 0) return;
        for (int c=0; c<ncomp; ++c) {
          const auto residual = uarr(i,j,k,c) - unarr(i,j,k,c);
          d.l2res[static_cast<std::size_t>(c)] +=
            cellVolume * residual * residual;
        }
        d.totalenergy +=
          cellVolume * currentScheme.totalEnergy( uarr, i, j, k );
      } );
    }

  }

  // MPI reductions
  amrex::ParallelDescriptor::ReduceRealSum( d.l2res.data(), ncomp );
  amrex::ParallelDescriptor::ReduceRealSum( d.totalenergy );

  // Finalize residual L2 norms
  for (auto& value : d.l2res) value = std::sqrt(value);

  return d;
}

void
AMRHierarchy::step( tk::real time, tk::real dt )
// *****************************************************************************
// Advance all active levels by one synchronized time step
//! \param[in] time Physical time at the start of the step
//! \param[in] dt Time step size shared by all active levels
// *****************************************************************************
{
  const auto nstage = scheme(0).nstage();
  for (int lev=0; lev<=finestLevel(); ++lev) {
    Assert( scheme(lev).nstage() == nstage,
      "All AMR levels must use the same Runge-Kutta scheme" );
    scheme(lev).beginStep();
  }

  // RK-stages
  for (std::size_t stage=0; stage<nstage; ++stage) {
    // Set physical time at each stage
    const auto stageTime = scheme(0).stageTime( stage, time, dt );

    // Update solution boundaries/patches and primitive variables
    for (int lev=0; lev<=finestLevel(); ++lev)
      fillPatch( lev, stageTime );

    // Compute stage face-data
    for (int lev=0; lev<=finestLevel(); ++lev)
      scheme(lev).computeStage( stageTime );
    averageDownRiemann();

    // Compute full RHS for stage
    for (int lev=0; lev<=finestLevel(); ++lev)
      scheme(lev).assembleStage( stageTime );

    // Accumulate only coarse-fine interface fluxes, then apply the
    // conservative mismatch to the coarse-level right hand side.
    for (int lev=1; lev<=finestLevel(); ++lev) {
      auto& reg = *m_fluxRegister[static_cast<std::size_t>(lev)];
      reg.reset();
      const auto* dx = Geom(lev-1).CellSize();
      const auto cellVolume = dx[0] * dx[1] * dx[2];
      accumulateFluxRegister( lev-1, reg, false, cellVolume );
      accumulateFluxRegister( lev, reg, true, cellVolume );
      scheme(lev-1).reflux( reg );
    }

    for (int lev=0; lev<=finestLevel(); ++lev)
      scheme(lev).updateStage( stage, stageTime, dt );
  }

  averageDown();
  for (int lev=0; lev<=finestLevel(); ++lev)
    fillPatch( lev, time+dt );
}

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
  m_taggingEnabled = true;
  amrex::AmrCore::regrid( 0, time );
  m_taggingEnabled = false;
  // 3. average fine-level data back onto covered coarse cells
  averageDown();
  // 4. fills ghost cells again, now using the new hierarchy
  for (int lev=0; lev<=finestLevel(); ++lev) fillPatch( lev, time );

  amrex::Print() << "AMR regrid: finest level = " << finestLevel()
                 << ", grids = [";
  for (int lev=0; lev<=finestLevel(); ++lev) {
    if (lev > 0) amrex::Print() << ", ";
    amrex::Print() << boxArray(lev).size();
  }
  amrex::Print() << "]\n";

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
  s->beginStep();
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
  if (lev > 0) defineFluxRegister( lev );
  interpolateFromCoarse( lev, time );
  s->beginStep();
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

  // Replace old level with replacement
  m_scheme[static_cast<std::size_t>(lev)] = std::move(replacement);
  if (lev > 0) defineFluxRegister( lev );
  fillPatch( lev, time );
  scheme(lev).beginStep();
}

void
AMRHierarchy::ClearLevel( int lev )
// *****************************************************************************
// Release a level's solution state
//! \param[in] lev AMR level
// *****************************************************************************
{
  m_scheme[static_cast<std::size_t>(lev)].reset();
  if (lev > 0) m_fluxRegister[static_cast<std::size_t>(lev)].reset();
}

void
AMRHierarchy::ErrorEst(
  int lev,
  amrex::TagBoxArray& tags,
  [[maybe_unused]] amrex::Real time,
  [[maybe_unused]] int ngrow )
// *****************************************************************************
// Tag cells for refinement
//! \param[in] lev AMR level
//! \param[in,out] tags Cell-refinement tags
//! \param[in] time Physical time
//! \param[in] ngrow Number of tag ghost cells
//! \details Delegates the PDE-specific error estimate for each accessible
//!   neighbor pair to the selected scheme.
// *****************************************************************************
{
  if (!m_taggingEnabled) return;

  const auto& currentScheme = scheme(lev);
  const auto& u = currentScheme.solutionVec();
  const auto& p = currentScheme.primitiveVec();
  const auto& domain = Geom(lev).Domain();
  const auto& grids = boxArray(lev);

  for (amrex::MFIter mfi(u); mfi.isValid(); ++mfi) {
    const auto& uarr = u.const_array(mfi);
    const auto& parr = p.const_array(mfi);
    const auto& tarr = tags.array(mfi);

    amrex::LoopOnCpu( mfi.validbox(), [&] (int i, int j, int k) {
      amrex::GpuArray< int, 3 > cell{{ i, j, k }};
      bool refine = false;

      for (int dir=0; dir<AMREX_SPACEDIM; ++dir) {
        for (int side=-1; side<=1; side+=2) {
          auto neighbor = cell;
          neighbor[dir] += side;
          const amrex::IntVect iv(
            neighbor[0], neighbor[1], neighbor[2] );
          if (!Geom(lev).isPeriodic(dir) && !domain.contains(iv)) continue;
          if (domain.contains(iv) && !grids.contains(iv)) continue;

          // Call into scheme->PDE for error-measure
          if (currentScheme.errorForAMR( uarr, parr, cell, neighbor )) {
            refine = true;
            break;
          }
        }
        if (refine) break;
      }

      // Tag cells for AMR appropriately
      if (refine) tarr(i,j,k) = amrex::TagBox::SET;
    } );
  }
}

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

  // A new fine level has no valid data for fillPatch() to use as its source.
  // Initialize its valid and ghost conserved cells entirely from the parent.
  amrex::InterpFromCoarseLevel(
    fine, fine.nGrowVect(), time, coarse, 0, 0, ncomp,
    Geom(lev-1), Geom(lev), coarseBC, 0, fineBC, 0,
    refRatio(lev-1), scheme(lev).prolongation(), bcs, 0 );

  // Re-compute primitives and fill halo cells
  scheme(lev).updateBndryAndPrimitives();
  fillPrimitivePatch( lev, time );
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

    // Fill the ghosts
    amrex::FillPatchTwoLevels(
      fine, fine.nGrowVect(), time, coarseSource, sourceTime,
      fineSource, sourceTime, 0, 0, ncomp, Geom(lev-1), Geom(lev),
      coarseBC, 0, fineBC, 0, refRatio(lev-1),
      scheme(lev).prolongation(), bcs, 0 );
  }

  // Re-compute primitives and fill halo cells
  scheme(lev).updateBndryAndPrimitives();
  if (lev > 0) fillPrimitivePatch( lev, time );
}

void
AMRHierarchy::fillPrimitivePatch( int lev, tk::real time )
// *****************************************************************************
// Fill a fine level's primitive same-level and coarse/fine ghost cells
//! \param[in] lev Fine AMR level
//! \param[in] time Physical time
// *****************************************************************************
{
  Assert( lev > 0, "Level zero has no coarse primitive source" );
  auto& fine = scheme(lev).primitiveVec();
  auto& coarse = scheme(lev-1).primitiveVec();
  const auto ncomp = fine.nComp();
  const auto bcs = boundaryConditions( ncomp );

  // Collect data needed for AMReX interface for the filling
  amrex::Vector< amrex::MultiFab* > coarseSource{ &coarse };
  amrex::Vector< amrex::MultiFab* > fineSource{ &fine };
  // all AMR levels are at sync'ed time currently
  amrex::Vector< amrex::Real > sourceTime{ time };
  // No BC treatment (fluxes enforce this)
  amrex::PhysBCFunctNoOp coarseBC;
  amrex::PhysBCFunctNoOp fineBC;

  // Fill the ghosts
  amrex::FillPatchTwoLevels(
    fine, fine.nGrowVect(), time, coarseSource, sourceTime,
    fineSource, sourceTime, 0, 0, ncomp, Geom(lev-1), Geom(lev),
    coarseBC, 0, fineBC, 0, refRatio(lev-1),
    scheme(lev).prolongation(), bcs, 0 );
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

void
AMRHierarchy::averageDownRiemann()
// *****************************************************************************
// Average fine-face Riemann data onto covered coarse faces
// *****************************************************************************
{
  for (int lev=finestLevel(); lev>0; --lev) {
    for (int dir=0; dir<AMREX_SPACEDIM; ++dir)
      amrex::average_down_faces(
        scheme(lev).faceRiemann(dir), scheme(lev-1).faceRiemann(dir),
        refRatio(lev-1), Geom(lev-1) );
  }
}

void
AMRHierarchy::accumulateFluxRegister(
  int lev,
  amrex::YAFluxRegister& reg,
  bool fine,
  tk::real coarseCellVolume ) const
// *****************************************************************************
// Add one level's conservative face fluxes to a coarse-fine flux register
//! \param[in] lev AMR level supplying face fluxes
//! \param[in,out] reg Flux register associated with this level pair
//! \param[in] fine Whether lev is the fine side of the register
//! \param[in] coarseCellVolume Volume of one cell on the coarse level
//! \details This function stores the coarse–fine interface mismatch in the
//!   flux register to be used by Scheme::reflux() to actually correct the
//!   coarse level’s fluxes at the coarse-fine faces
// *****************************************************************************
{
  const auto& levelScheme = scheme(lev);
  const auto* dx = Geom(lev).CellSize();
  for (amrex::MFIter mfi(levelScheme.solutionVec()); mfi.isValid(); ++mfi) {
    std::array< const amrex::FArrayBox*, AMREX_SPACEDIM > flux{};
    for (int dir=0; dir<AMREX_SPACEDIM; ++dir)
      flux[static_cast<std::size_t>(dir)] = &levelScheme.faceFlux(dir)[mfi];
    if (fine)
      reg.FineAdd( mfi, flux, dx, coarseCellVolume, amrex::RunOn::Host );
    else
      reg.CrseAdd( mfi, flux, dx, coarseCellVolume, amrex::RunOn::Host );
  }
}

void
AMRHierarchy::defineFluxRegister( int fineLevel )
// *****************************************************************************
// Define the interface-only conservative flux register for a level pair
//! \param[in] fineLevel Fine level of the coarse-fine pair
// *****************************************************************************
{
  Assert( fineLevel > 0, "Flux register requires a fine level" );
  auto& reg = m_fluxRegister[static_cast<std::size_t>(fineLevel)];
  reg.emplace(
    scheme(fineLevel).solutionVec().boxArray(),
    scheme(fineLevel-1).solutionVec().boxArray(),
    scheme(fineLevel).solutionVec().DistributionMap(),
    scheme(fineLevel-1).solutionVec().DistributionMap(),
    Geom(fineLevel), Geom(fineLevel-1), refRatio(fineLevel-1),
    fineLevel, scheme(fineLevel).solutionVec().nComp() );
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
