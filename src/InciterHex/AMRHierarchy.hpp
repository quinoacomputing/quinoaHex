// *****************************************************************************
/*!
  \file      src/InciterHex/AMRHierarchy.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     AMReX adaptive mesh hierarchy for inciterhex
*/
// *****************************************************************************
#ifndef AMRHierarchy_h
#define AMRHierarchy_h

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "NoWarning/AMReX_AmrCore.hpp"
#include "NoWarning/AMReX_BCRec.hpp"
#include "NoWarning/AMReX_MultiFab.hpp"
#include "NoWarning/AMReX_YAFluxRegister.hpp"

#include "HexScheme.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"

namespace inciterhex {

//! Composite diagnostics over the non-overlapping AMR hierarchy
struct AMRDiagnostics {
  std::vector< tk::real > l2res;
  tk::real totalenergy;
};

//! AMReX adaptive mesh hierarchy and homogeneous per-level solution owner
class AMRHierarchy : public amrex::AmrCore {

  public:
    //! Constructor
    AMRHierarchy( const amrex::Geometry& level0Geom,
                  const amrex::Vector< amrex::BCRec >& bcrec,
                  const inciter::ctr::InputDeck& inputdeck );

    //! Allocate and initialize the level-zero hierarchy
    void initialize( tk::real time ) { InitFromScratch(time); }

    //! Compute the hierarchy-wide allowable time step size
    tk::real dt() const;

    //! Advance all active levels by one synchronized time step
    void step( tk::real time, tk::real dt );

    //! Adapt the hierarchy at a completed-step boundary when scheduled
    bool adapt( uint64_t it, tk::real time );

    //! Const access to a level's solution state
    const amrex::MultiFab& solutionVec( int lev ) const
    { return scheme(lev).solutionVec(); }

    //! Const access to a level's primitive state
    const amrex::MultiFab& primitiveVec( int lev ) const
    { return scheme(lev).primitiveVec(); }

    //! Names of conserved quantities for diagnostics output
    std::vector< std::string > diagnosticNames() const
    { return scheme(0).diagnosticNames(); }

    //! Compute residual norms and total energy with covered cells excluded
    AMRDiagnostics diagnostics() const;

  protected:
    //! Create a new level from a coarser level
    void MakeNewLevelFromCoarse(
      int lev, amrex::Real time, const amrex::BoxArray& ba,
      const amrex::DistributionMapping& dm ) override;

    //! Rebuild an existing level on a new grid layout
    void RemakeLevel( int lev, amrex::Real time,
                      const amrex::BoxArray& ba,
                      const amrex::DistributionMapping& dm ) override;

    //! Release a level's solution state
    void ClearLevel( int lev ) override;

    //! Create and initialize a level from scratch
    void MakeNewLevelFromScratch(
      int lev, amrex::Real time, const amrex::BoxArray& ba,
      const amrex::DistributionMapping& dm ) override;

    //! Tag cells for refinement
    void ErrorEst( int lev, amrex::TagBoxArray& tags,
                   amrex::Real time, int ngrow ) override;

  private:
    //! Parsed input deck
    const inciter::ctr::InputDeck& m_inputdeck;
    //! Physical boundary conditions
    amrex::Vector< amrex::BCRec > m_bcrec;
    //! Single discretization scheme selected for the entire hierarchy
    const inciter::ctr::SchemeType m_schemeType;
    //! Same discretization scheme type and independent state on each level
    amrex::Vector< std::optional< HexScheme > > m_scheme;
    //! Conservative coarse–fine flux registers, indexed by fine level
    amrex::Vector< std::optional< amrex::YAFluxRegister > > m_fluxRegister;
    //! True only while a scheduled completed-step regrid is tagging cells
    bool m_taggingEnabled;

    //! Construct the hierarchy-selected scheme and allocate one level's state
    HexScheme createScheme( int lev, const amrex::BoxArray& ba,
                            const amrex::DistributionMapping& dm ) const;

    //! Initialize a fine level by interpolation from its coarse parent
    void interpolateFromCoarse( int lev, tk::real time );

    //! Fill a level's same-level and coarse/fine ghost cells
    void fillPatch( int lev, tk::real time );

    //! Fill a fine level's primitive coarse/fine ghost cells
    void fillPrimitivePatch( int lev, tk::real time );

    //! Average fine conserved states onto covered coarse cells
    void averageDown();

    //! Average fine-face Riemann data onto covered coarse faces
    void averageDownRiemann();

    //! Add one level's conservative face fluxes to an interface register
    void accumulateFluxRegister( int lev, amrex::YAFluxRegister& reg,
                                 bool fine, tk::real coarseCellVolume ) const;

    //! Define the conservative flux register for a fine/coarse level pair
    void defineFluxRegister( int fineLevel );

    //! \brief Boundary condition records repeated for every state component as
    //!   required for AMReX's fill APIs
    amrex::Vector< amrex::BCRec > boundaryConditions( int ncomp ) const
    {
      return amrex::Vector< amrex::BCRec >(
        static_cast<std::size_t>(ncomp), m_bcrec[0] );
    }

    //! Access a level's discretization scheme
    HexScheme& scheme( int lev );

    //! Const access to a level's discretization scheme
    const HexScheme& scheme( int lev ) const;
};

} // inciterhex::

#endif // AMRHierarchy_h
