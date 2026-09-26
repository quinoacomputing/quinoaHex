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

#include <optional>
#include <string>
#include <vector>

#include "NoWarning/AMReX_AmrCore.hpp"
#include "NoWarning/AMReX_BCRec.hpp"
#include "NoWarning/AMReX_MultiFab.hpp"

#include "HexScheme.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"

namespace inciterhex {

//! AMReX adaptive mesh hierarchy and homogeneous per-level solution owner
class AMRHierarchy : public amrex::AmrCore {

  public:
    //! Constructor
    AMRHierarchy( const amrex::Geometry& level0Geom,
                  const amrex::Vector< amrex::BCRec >& bcrec,
                  const inciter::ctr::InputDeck& inputdeck );

    //! Allocate and initialize the level-zero hierarchy
    void initialize( tk::real time ) { InitFromScratch(time); }

    //! Compute the level-zero allowable time step size
    tk::real dt() const { return scheme(0).dt(); }

    //! Advance the level-zero solution by one time step
    void step( tk::real time, tk::real dt ) { scheme(0).step(time,dt); }

    //! Const access to the level-zero solution state
    const amrex::MultiFab& solutionVec() const
    { return scheme(0).solutionVec(); }

    //! Const access to the previous level-zero solution state
    const amrex::MultiFab& previousSolutionVec() const
    { return scheme(0).previousSolutionVec(); }

    //! Const access to the level-zero primitive state
    const amrex::MultiFab& primitiveVec() const
    { return scheme(0).primitiveVec(); }

    //! Names of conserved quantities for diagnostics output
    std::vector< std::string > diagnosticNames() const
    { return scheme(0).diagnosticNames(); }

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

    //! Access a level's discretization scheme
    HexScheme& scheme( int lev );
    //! Const access to a level's discretization scheme
    const HexScheme& scheme( int lev ) const;
};

} // inciterhex::

#endif // AMRHierarchy_h
