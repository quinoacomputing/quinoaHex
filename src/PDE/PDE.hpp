// *****************************************************************************
/*!
  \file      src/PDE/PDE.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Polymorphic PDE wrapper for inciterhex
  \details   PDE is inciterhex's counterpart of Inciter's DGPDE
    (src/PDE/DGPDE.hpp): a Sean-Parent-style concept/model type-erasure
    wrapper (mirroring the shape of HexScheme) holding an actual PDE
    object, invoked via ordinary synchronous method calls.
*/
// *****************************************************************************
#ifndef PDE_h
#define PDE_h

#include <cstddef>
#include <array>
#include <memory>
#include <string>
#include <vector>

#include "NoWarning/AMReX_MultiFab.hpp"
#include "NoWarning/AMReX_iMultiFab.hpp"
#include "NoWarning/AMReX_Geometry.hpp"
#include "NoWarning/AMReX_BCRec.hpp"
#include "NoWarning/AMReX_BoxArray.hpp"
#include "NoWarning/AMReX_DistributionMapping.hpp"
#include "NoWarning/AMReX_Array.hpp"
#include "Types.hpp"
#include "InciterHex/Options/PDE.hpp"
#include "InciterHex/Options/Problem.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"

namespace inciterhex {

//! Polymorphic PDE wrapper
class PDE {

  public:
    //! Constructor: type-erase a concrete PDE class T
    template< class T >
    explicit PDE( T x ) :
      self( std::make_unique< Model<T> >( std::move(x) ) ) {}

    //! \brief Constructor: create the PDE configured by the given PDE and
    //!   problem type
    //! \details Only multimat is supported today. Adding a second PDE
    //!   later means adding one more concrete class and one more branch
    //!   in PDE.cpp.
    explicit PDE( inciter::ctr::PDEType pde,
                     inciter::ctr::ProblemType problem,
                     const inciter::ctr::InputDeck& inputdeck );

    //! Copy constructor and assignment are disabled: concrete PDEs may
    //! own non-copyable state (e.g. amrex::MultiFab)
    PDE( const PDE& ) = delete;
    PDE& operator=( const PDE& ) = delete;
    //! Move constructor
    PDE( PDE&& ) noexcept = default;
    //! Move assignment
    PDE& operator=( PDE&& ) noexcept = default;

    //! Set initial conditions in the solution vector
    void initialize( amrex::MultiFab& u, const amrex::Geometry& geom ) const
    { self->initialize( u, geom ); }

    //! Allocate PDE storage for a level's grid layout
    void setup( const amrex::BoxArray& ba, const amrex::DistributionMapping& dm )
    { self->setup( ba, dm ); }

    //! Number of scalar components in this PDE system
    std::size_t ncomp() const { return self->ncomp(); }

    //! Number of primitive quantities required for this PDE system
    std::size_t nprim() const { return self->nprim(); }

    //! Number of components in the face-centered Riemann data
    std::size_t riemannFaceNComp() const
    { return self->riemannFaceNComp(); }

    //! Compute conservative fluxes and Riemann data on cell faces
    void computeFaceFluxes(
      const amrex::MultiFab& u, const amrex::MultiFab& p,
      const amrex::Geometry& geom,
      const amrex::Vector< amrex::BCRec >& bcrec,
      std::array< amrex::MultiFab, AMREX_SPACEDIM >& flux,
      std::array< amrex::MultiFab, AMREX_SPACEDIM >& riemann ) const
    { self->computeFaceFluxes( u, p, geom, bcrec, flux, riemann ); }

    //! Compute the right hand side
    void rhs( tk::real t, const amrex::MultiFab& u, const amrex::MultiFab& p,
              const amrex::Geometry& geom,
              const std::array< amrex::MultiFab, AMREX_SPACEDIM >& flux,
              const std::array< amrex::MultiFab, AMREX_SPACEDIM >& riemann,
              amrex::iMultiFab& srcFlag,
              amrex::MultiFab& rhs ) const
    { self->rhs( t, u, p, geom, flux, riemann, srcFlag, rhs ); }

    //! Update primitive quantities from the solution state
    void updatePrimitives( const amrex::MultiFab& u, amrex::MultiFab& p ) const
    { self->updatePrimitives( u, p ); }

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

    //! Compute allowable time step size
    tk::real dt( const amrex::Geometry& geom, const amrex::MultiFab& u,
                 const amrex::MultiFab& p,
                 const amrex::iMultiFab& srcFlag ) const
    { return self->dt( geom, u, p, srcFlag ); }

    //! Names of conserved quantities for diagnostics output
    std::vector< std::string > names() const { return self->names(); }

  private:
    //! Concept is a pure virtual base class specifying the concrete PDE
    //! interface, used polymorphically
    struct Concept {
      Concept() = default;
      virtual ~Concept() = default;
      virtual void initialize( amrex::MultiFab& u,
                               const amrex::Geometry& geom ) const = 0;
      virtual void setup( const amrex::BoxArray& ba,
                          const amrex::DistributionMapping& dm ) = 0;
      virtual std::size_t ncomp() const = 0;
      virtual std::size_t nprim() const = 0;
      virtual std::size_t riemannFaceNComp() const = 0;
      virtual void computeFaceFluxes(
        const amrex::MultiFab& u, const amrex::MultiFab& p,
        const amrex::Geometry& geom,
        const amrex::Vector< amrex::BCRec >& bcrec,
        std::array< amrex::MultiFab, AMREX_SPACEDIM >& flux,
        std::array< amrex::MultiFab, AMREX_SPACEDIM >& riemann ) const = 0;
      virtual void rhs( tk::real t, const amrex::MultiFab& u,
                         const amrex::MultiFab& p,
                         const amrex::Geometry& geom,
                         const std::array< amrex::MultiFab,
                           AMREX_SPACEDIM >& flux,
                         const std::array< amrex::MultiFab,
                           AMREX_SPACEDIM >& riemann,
                         amrex::iMultiFab& srcFlag,
                         amrex::MultiFab& rhs ) const = 0;
      virtual void updatePrimitives( const amrex::MultiFab& u,
                                      amrex::MultiFab& p ) const = 0;
      virtual bool errorForAMR(
        const amrex::Array4< const amrex::Real >& u,
        const amrex::Array4< const amrex::Real >& p,
        const amrex::GpuArray< int, 3 >& cell,
        const amrex::GpuArray< int, 3 >& neighbor ) const = 0;
      virtual tk::real totalEnergy(
        const amrex::Array4< const amrex::Real >& u,
        int i, int j, int k ) const = 0;
      virtual tk::real dt( const amrex::Geometry& geom,
                            const amrex::MultiFab& u,
                            const amrex::MultiFab& p,
                            const amrex::iMultiFab& srcFlag ) const = 0;
      virtual std::vector< std::string > names() const = 0;
    };

    //! Model models the Concept above by deriving from it and overriding
    //! its virtual functions
    template< class T >
    struct Model : Concept {
      explicit Model( T x ) : data( std::move(x) ) {}
      void initialize( amrex::MultiFab& u,
                       const amrex::Geometry& geom ) const override
      { data.initialize( u, geom ); }
      void setup( const amrex::BoxArray& ba,
                  const amrex::DistributionMapping& dm ) override
      { data.setup( ba, dm ); }
      std::size_t ncomp() const override { return data.ncomp(); }
      std::size_t nprim() const override { return data.nprim(); }
      std::size_t riemannFaceNComp() const override
      { return data.riemannFaceNComp(); }
      void computeFaceFluxes(
        const amrex::MultiFab& u, const amrex::MultiFab& p,
        const amrex::Geometry& geom,
        const amrex::Vector< amrex::BCRec >& bcrec,
        std::array< amrex::MultiFab, AMREX_SPACEDIM >& flux,
        std::array< amrex::MultiFab, AMREX_SPACEDIM >& riemann ) const override
      { data.computeFaceFluxes( u, p, geom, bcrec, flux, riemann ); }
      void rhs( tk::real t, const amrex::MultiFab& u, const amrex::MultiFab& p,
                const amrex::Geometry& geom,
                const std::array< amrex::MultiFab,
                  AMREX_SPACEDIM >& flux,
                const std::array< amrex::MultiFab,
                  AMREX_SPACEDIM >& riemann,
                amrex::iMultiFab& srcFlag,
                amrex::MultiFab& rhs ) const override
      { data.rhs( t, u, p, geom, flux, riemann, srcFlag, rhs ); }
      void updatePrimitives( const amrex::MultiFab& u,
                              amrex::MultiFab& p ) const override
      { data.updatePrimitives( u, p ); }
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
      tk::real dt( const amrex::Geometry& geom, const amrex::MultiFab& u,
                   const amrex::MultiFab& p,
                   const amrex::iMultiFab& srcFlag ) const override
      { return data.dt( geom, u, p, srcFlag ); }
      std::vector< std::string > names() const override
      { return data.names(); }
      T data;
    };

    //! \brief Create the concept-model wrapping the configured PDE
    static std::unique_ptr< Concept >
      makeConcept( inciter::ctr::PDEType pde,
                   inciter::ctr::ProblemType problem,
                   const inciter::ctr::InputDeck& inputdeck );

    std::unique_ptr< Concept > self;    //!< Base pointer used polymorphically
};

} // inciterhex::

#endif // PDE_h
