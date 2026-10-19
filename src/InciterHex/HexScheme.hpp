// *****************************************************************************
/*!
  \file      src/InciterHex/HexScheme.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Polymorphic discretization-scheme wrapper for inciterhex
  \details   HexScheme is inciterhex's counterpart of Inciter's Scheme
    (src/Inciter/Scheme.hpp). Inciter's Scheme is a variant of Charm++
    chare-array proxies dispatched from ctr::SchemeType and invoked via
    bcast/ckLocal tag-dispatch helpers -- machinery that is
    fundamentally Charm++-specific and has no chare-free analog. HexScheme
    instead uses a Sean-Parent-style concept/model type-erasure wrapper
    (mirroring the shape of Inciter's CGPDE/DGPDE/FVPDE in src/PDE)
    holding an actual scheme object, invoked via ordinary synchronous
    method calls.
*/
// *****************************************************************************
#ifndef HexScheme_h
#define HexScheme_h

#include <memory>
#include <string>
#include <vector>

#include "NoWarning/AMReX_MultiFab.hpp"
#include "NoWarning/AMReX_BoxArray.hpp"
#include "NoWarning/AMReX_DistributionMapping.hpp"
#include "NoWarning/AMReX_Geometry.hpp"
#include "NoWarning/AMReX_BCRec.hpp"
#include "NoWarning/AMReX_Array.hpp"
#include "NoWarning/AMReX_YAFluxRegister.hpp"
#include "Types.hpp"
#include "InciterHex/Options/Scheme.hpp"
#include "InciterHex/Options/PDE.hpp"
#include "InciterHex/Options/Problem.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"

namespace amrex { class Interpolater; }

namespace inciterhex {

//! Polymorphic discretization-scheme wrapper
class HexScheme {

  public:
    //! Constructor: type-erase a concrete scheme class T
    template< class T >
    explicit HexScheme( T x ) :
      self( std::make_unique< Model<T> >( std::move(x) ) ) {}

    //! \brief Constructor: create the discretization scheme configured by
    //!   the given scheme, PDE, and problem type
    //! \details Only DGP0 is supported today, mapped to DGIMEX. Adding a
    //!   second scheme later means adding one more concrete class and one
    //!   more branch in HexScheme.cpp.
    explicit HexScheme( inciter::ctr::SchemeType scheme,
                        inciter::ctr::PDEType pde,
                        inciter::ctr::ProblemType problem,
                        const inciter::ctr::InputDeck& inputdeck );

    //! Copy constructor and assignment are disabled: concrete schemes may
    //! own non-copyable state (e.g. amrex::MultiFab)
    HexScheme( const HexScheme& ) = delete;
    HexScheme& operator=( const HexScheme& ) = delete;
    //! Move constructor
    HexScheme( HexScheme&& ) noexcept = default;
    //! Move assignment
    HexScheme& operator=( HexScheme&& ) noexcept = default;

    //! Allocate and set up the scheme's solution state
    void setup( const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                const amrex::Geometry& geom,
                const amrex::Vector< amrex::BCRec >& bcrec )
    { self->setup( ba, dm, geom, bcrec ); }

    //! Const access to the solution state
    const amrex::MultiFab& solutionVec() const { return self->solutionVec(); }
    //! Non-const access to the solution state
    amrex::MultiFab& solutionVec() { return self->solutionVec(); }

    //! Const access to the solution at the start of the current time step
    const amrex::MultiFab& previousSolutionVec() const
    { return self->previousSolutionVec(); }

    //! Const access to the primitive variable vector
    const amrex::MultiFab& primitiveVec() const { return self->primitiveVec(); }

    //! Non-const access to the primitive variable vector
    amrex::MultiFab& primitiveVec() { return self->primitiveVec(); }

    //! Compute allowable time step size
    tk::real dt() const { return self->dt(); }

    //! Number of Runge-Kutta stages
    std::size_t nstage() const { return self->nstage(); }

    //! Save the solution at the start of a Runge-Kutta step
    void beginStep() { self->beginStep(); }

    //! Compute the physical time of a Runge-Kutta stage
    tk::real stageTime( std::size_t stage, tk::real t, tk::real dt ) const
    { return self->stageTime( stage, t, dt ); }

    //! Compute face-centered data for a Runge-Kutta stage
    void computeStage( tk::real t ) { self->computeStage(t); }

    //! Assemble the right hand side for a Runge-Kutta stage
    void assembleStage( tk::real t ) { self->assembleStage(t); }

    //! Apply a Runge-Kutta stage update after synchronization
    void updateStage( std::size_t stage, tk::real t, tk::real dt )
    { self->updateStage( stage, t, dt ); }

    //! Apply a coarse–fine flux-register correction to this level's RHS
    void reflux( amrex::YAFluxRegister& reg ) { self->reflux(reg); }

    //! Const access to one direction's conservative face fluxes
    const amrex::MultiFab& faceFlux( int dir ) const
    { return self->faceFlux(dir); }

    //! Access one direction's Riemann face data
    amrex::MultiFab& faceRiemann( int dir )
    { return self->faceRiemann(dir); }

    //! Update solution boundaries and primitives from the conserved state
    void updateBndryAndPrimitives() { self->updateBndryAndPrimitives(); }

    //! Evaluate the PDE-specific AMR error estimate between neighboring cells
    bool errorForAMR(
      const amrex::Array4< const amrex::Real >& u,
      const amrex::Array4< const amrex::Real >& p,
      const amrex::GpuArray< int, 3 >& cell,
      const amrex::GpuArray< int, 3 >& neighbor ) const
    { return self->errorForAMR( u, p, cell, neighbor ); }

    //! Compute the PDE-specific energy density used for diagnostics
    tk::real totalEnergy(
      const amrex::Array4< const amrex::Real >& u,
      int i, int j, int k ) const
    { return self->totalEnergy( u, i, j, k ); }

    //! Return the scheme's coarse-to-fine prolongation operator
    amrex::Interpolater* prolongation() const
    { return self->prolongation(); }

    //! Names of conserved quantities for diagnostics output
    std::vector< std::string > diagnosticNames() const
    { return self->diagnosticNames(); }

  private:
    //! Concept is a pure virtual base class specifying the concrete scheme
    //! interface, used polymorphically
    struct Concept {
      Concept() = default;
      Concept( const Concept& ) = default;
      virtual ~Concept() = default;
      virtual void setup( const amrex::BoxArray& ba,
                           const amrex::DistributionMapping& dm,
                           const amrex::Geometry& geom,
                           const amrex::Vector< amrex::BCRec >& bcrec ) = 0;
      virtual const amrex::MultiFab& solutionVec() const = 0;
      virtual amrex::MultiFab& solutionVec() = 0;
      virtual const amrex::MultiFab& previousSolutionVec() const = 0;
      virtual const amrex::MultiFab& primitiveVec() const = 0;
      virtual amrex::MultiFab& primitiveVec() = 0;
      virtual tk::real dt() const = 0;
      virtual std::size_t nstage() const = 0;
      virtual void beginStep() = 0;
      virtual tk::real stageTime(
        std::size_t stage, tk::real t, tk::real dt ) const = 0;
      virtual void computeStage( tk::real t ) = 0;
      virtual void assembleStage( tk::real t ) = 0;
      virtual void updateStage(
        std::size_t stage, tk::real t, tk::real dt ) = 0;
      virtual void reflux( amrex::YAFluxRegister& reg ) = 0;
      virtual const amrex::MultiFab& faceFlux( int dir ) const = 0;
      virtual amrex::MultiFab& faceRiemann( int dir ) = 0;
      virtual void updateBndryAndPrimitives() = 0;
      virtual bool errorForAMR(
        const amrex::Array4< const amrex::Real >& u,
        const amrex::Array4< const amrex::Real >& p,
        const amrex::GpuArray< int, 3 >& cell,
        const amrex::GpuArray< int, 3 >& neighbor ) const = 0;
      virtual tk::real totalEnergy(
        const amrex::Array4< const amrex::Real >& u,
        int i, int j, int k ) const = 0;
      virtual amrex::Interpolater* prolongation() const = 0;
      virtual std::vector< std::string > diagnosticNames() const = 0;
    };

    //! Model models the Concept above by deriving from it and overriding
    //! its virtual functions
    template< class T >
    struct Model : Concept {
      explicit Model( T x ) : data( std::move(x) ) {}
      void setup( const amrex::BoxArray& ba,
                  const amrex::DistributionMapping& dm,
                  const amrex::Geometry& geom,
                  const amrex::Vector< amrex::BCRec >& bcrec ) override
      { data.setup( ba, dm, geom, bcrec ); }
      const amrex::MultiFab& solutionVec() const override
      { return data.solutionVec(); }
      amrex::MultiFab& solutionVec() override { return data.solutionVec(); }
      const amrex::MultiFab& previousSolutionVec() const override
      { return data.previousSolutionVec(); }
      const amrex::MultiFab& primitiveVec() const override
      { return data.primitiveVec(); }
      amrex::MultiFab& primitiveVec() override { return data.primitiveVec(); }
      tk::real dt() const override { return data.dt(); }
      std::size_t nstage() const override { return data.nstage(); }
      void beginStep() override { data.beginStep(); }
      tk::real stageTime(
        std::size_t stage, tk::real t, tk::real dt ) const override
      { return data.stageTime( stage, t, dt ); }
      void computeStage( tk::real t ) override { data.computeStage(t); }
      void assembleStage( tk::real t ) override { data.assembleStage(t); }
      void updateStage(
        std::size_t stage, tk::real t, tk::real dt ) override
      { data.updateStage( stage, t, dt ); }
      void reflux( amrex::YAFluxRegister& reg ) override
      { data.reflux(reg); }
      const amrex::MultiFab& faceFlux( int dir ) const override
      { return data.faceFlux(dir); }
      amrex::MultiFab& faceRiemann( int dir ) override
      { return data.faceRiemann(dir); }
      void updateBndryAndPrimitives() override
      { data.updateBndryAndPrimitives(); }
      bool errorForAMR(
        const amrex::Array4< const amrex::Real >& u,
        const amrex::Array4< const amrex::Real >& p,
        const amrex::GpuArray< int, 3 >& cell,
        const amrex::GpuArray< int, 3 >& neighbor ) const override
      { return data.errorForAMR( u, p, cell, neighbor ); }
      tk::real totalEnergy(
        const amrex::Array4< const amrex::Real >& u,
        int i, int j, int k ) const override
      { return data.totalEnergy( u, i, j, k ); }
      amrex::Interpolater* prolongation() const override
      { return data.prolongation(); }
      std::vector< std::string > diagnosticNames() const override
      { return data.diagnosticNames(); }
      T data;
    };

    //! \brief Create the concept-model wrapping the configured
    //!   discretization scheme
    static std::unique_ptr< Concept >
      makeConcept( inciter::ctr::SchemeType scheme,
                   inciter::ctr::PDEType pde,
                   inciter::ctr::ProblemType problem,
                   const inciter::ctr::InputDeck& inputdeck );

    std::unique_ptr< Concept > self;    //!< Base pointer used polymorphically
};

} // inciterhex::

#endif // HexScheme_h
