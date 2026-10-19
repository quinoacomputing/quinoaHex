// *****************************************************************************
/*!
  \file      src/InciterHex/DGIMEX.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Discontinuous Galerkin method with IMEX-RK for inciterhex
*/
// *****************************************************************************
#ifndef DGIMEX_h
#define DGIMEX_h

#include <array>
#include <string>
#include <vector>

#include "NoWarning/AMReX_MultiFab.hpp"
#include "NoWarning/AMReX_iMultiFab.hpp"
#include "NoWarning/AMReX_BoxArray.hpp"
#include "NoWarning/AMReX_DistributionMapping.hpp"
#include "NoWarning/AMReX_Geometry.hpp"
#include "NoWarning/AMReX_BCRec.hpp"
#include "NoWarning/AMReX_YAFluxRegister.hpp"
#include "InciterHex/Options/PDE.hpp"
#include "InciterHex/Options/Problem.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"
#include "PDE.hpp"

namespace amrex { class Interpolater; }

namespace inciterhex {

//! Concrete cell-centered discretization scheme
class DGIMEX {

  public:
    //! Constructor
    //! \param[in] pde PDE type
    //! \param[in] problem Problem type
    //! \param[in] inputdeck Parsed input deck
    explicit DGIMEX(
      inciter::ctr::PDEType pde,
      inciter::ctr::ProblemType problem,
      const inciter::ctr::InputDeck& inputdeck ) :
      m_pde( pde, problem, inputdeck ) {}

    //! Allocate and set up the scheme's solution state
    void setup( const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                const amrex::Geometry& geom,
                const amrex::Vector< amrex::BCRec >& bcrec );

    //! Const-ref access to the solution vector
    const amrex::MultiFab& solutionVec() const { return m_u; }
    //! Non-const-ref access to the solution vector
    amrex::MultiFab& solutionVec() { return m_u; }

    //! Const-ref access to the solution at the start of the current time step
    const amrex::MultiFab& previousSolutionVec() const { return m_un; }

    //! Const-ref access to the primitive variable vector
    const amrex::MultiFab& primitiveVec() const { return m_p; }

    //! Non-const access to the primitive variable vector
    amrex::MultiFab& primitiveVec() { return m_p; }

    //! Compute allowable time step size
    tk::real dt() const
    { return m_pde.dt( m_geom, m_u, m_p, m_srcFlag ); }

    //! Number of Runge-Kutta stages
    std::size_t nstage() const { return m_nstage; }

    //! Save the solution at the start of a Runge-Kutta step
    void beginStep();

    //! Compute the physical time of a Runge-Kutta stage
    tk::real stageTime( std::size_t stage, tk::real t, tk::real dt ) const;

    //! Compute face-centered data for a Runge-Kutta stage
    void computeStage( tk::real t );

    //! Assemble the right hand side for a Runge–Kutta stage
    void assembleStage( tk::real t );

    //! Apply a Runge–Kutta stage update after synchronization
    void updateStage( std::size_t stage, tk::real t, tk::real dt );

    //! Apply a coarse–fine flux-register correction to this level's RHS
    void reflux( amrex::YAFluxRegister& reg )
    { reg.Reflux( m_rhs ); }

    //! Const access to one direction's conservative face fluxes
    const amrex::MultiFab& faceFlux( int dir ) const
    { return m_faceFlux[static_cast<std::size_t>(dir)]; }

    //! Access one direction's Riemann face data
    amrex::MultiFab& faceRiemann( int dir )
    { return m_faceRiemann[static_cast<std::size_t>(dir)]; }

    //! Update solution boundaries and primitives from the conserved state
    void updateBndryAndPrimitives();

    //! Evaluate the PDE-specific AMR error estimate between neighboring cells
    bool errorForAMR(
      const amrex::Array4< const amrex::Real >& u,
      const amrex::Array4< const amrex::Real >& p,
      const amrex::GpuArray< int, 3 >& cell,
      const amrex::GpuArray< int, 3 >& neighbor ) const
    { return m_pde.errorForAMR( u, p, cell, neighbor ); }

    //! Compute the PDE-specific energy density used for diagnostics
    tk::real totalEnergy(
      const amrex::Array4< const amrex::Real >& u,
      int i, int j, int k ) const
    { return m_pde.totalEnergy( u, i, j, k ); }

    //! Return the scheme's coarse-to-fine prolongation operator
    amrex::Interpolater* prolongation() const;

    //! Names of conserved quantities for diagnostics output
    std::vector< std::string > diagnosticNames() const
    { return m_pde.names(); }

  private:
    //! Number of SSP-RK3 stages
    static const std::size_t m_nstage = 3;

    //! SSP-RK3 (Shu-Osher) coefficients
    static const std::array< std::array< tk::real, 3 >, 2 > rkcoef;

    //! PDE solved by this scheme
    PDE m_pde;
    //! Solution vector storage
    amrex::MultiFab m_u;
    //! Primitive variable vector storage
    amrex::MultiFab m_p;
    //! Solution vector at the start of the current time step (u^n)
    amrex::MultiFab m_un;
    //! Scratch right-hand-side storage
    amrex::MultiFab m_rhs;
    //! Reusable conservative face-flux scratch in each Cartesian direction
    std::array< amrex::MultiFab, AMREX_SPACEDIM > m_faceFlux;
    //! Riemann pressure/velocity data on faces in each Cartesian direction
    std::array< amrex::MultiFab, AMREX_SPACEDIM > m_faceRiemann;
    //! \brief Cell volume at the start of the current time step, snapshotted
    //!   once per step (not per stage): AMR is assumed to regrid only at
    //!   step boundaries, so the volume is constant across all 3 RK stages
    //!   of a step, but may differ step-to-step
    tk::real m_voln;
    //! Domain geometry, used by dt() to compute cell size
    amrex::Geometry m_geom;
    //! Per-direction low/high boundary condition types, used by rhs()
    amrex::Vector< amrex::BCRec > m_bcrec;
    //! Per-cell source-term-applied flag
    amrex::iMultiFab m_srcFlag;
};

} // inciterhex::

#endif // DGIMEX_h
