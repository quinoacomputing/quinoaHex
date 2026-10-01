// *****************************************************************************
/*!
  \file      src/InciterHex/PhysicsTerm.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Polymorphic, stackable physics-term wrapper for inciterhex
  \details   PhysicsTerm is a concept/model type-erasure wrapper (the same
    idiom as HexScheme/PDE) for one additive physics contribution. A
    PDE class holds a std::vector<PhysicsTerm> and sums the contributions
    of each, instead of selecting a single Physics policy via a template
    parameter (as real Inciter's DGMultiMat<Physics,Problem> does).
*/
// *****************************************************************************
#ifndef PhysicsTerm_h
#define PhysicsTerm_h

#include <cstddef>
#include <memory>

#include "NoWarning/AMReX_MultiFab.hpp"
#include "NoWarning/AMReX_iMultiFab.hpp"
#include "Types.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"

namespace inciterhex {

//! Polymorphic, stackable physics-term wrapper
class PhysicsTerm {

  public:
    //! Constructor: type-erase a concrete physics-term class T
    template< class T >
    explicit PhysicsTerm( T x ) :
      self( std::make_unique< Model<T> >( std::move(x) ) ) {}

    //! Copy constructor and assignment are disabled: concrete physics
    //! terms may own non-copyable state (e.g. amrex::MultiFab)
    PhysicsTerm( const PhysicsTerm& ) = delete;
    PhysicsTerm& operator=( const PhysicsTerm& ) = delete;
    //! Move constructor
    PhysicsTerm( PhysicsTerm&& ) noexcept = default;
    //! Move assignment
    PhysicsTerm& operator=( PhysicsTerm&& ) noexcept = default;

    //! Add this physics term's source contribution at time t
    void physSrc( tk::real t,
                  amrex::iMultiFab& srcFlag,
                  amrex::MultiFab& src ) const
    { self->physSrc( t, srcFlag, src ); }

    //! Compute this physics term's allowable time step size restriction
    tk::real dtRestriction( const inciter::ctr::InputDeck& inputdeck,
                             const amrex::iMultiFab& srcFlag ) const
    { return self->dtRestriction( inputdeck, srcFlag ); }

  private:
    //! Concept is a pure virtual base class specifying the concrete
    //! physics-term interface, used polymorphically
    struct Concept {
      Concept() = default;
      virtual ~Concept() = default;
      virtual void physSrc( tk::real t,
                            amrex::iMultiFab& srcFlag,
                            amrex::MultiFab& src ) const = 0;
      virtual tk::real dtRestriction(
        const inciter::ctr::InputDeck& inputdeck,
        const amrex::iMultiFab& srcFlag ) const = 0;
    };

    //! Model models the Concept above by deriving from it and overriding
    //! its virtual functions
    template< class T >
    struct Model : Concept {
      explicit Model( T x ) : data( std::move(x) ) {}
      void physSrc( tk::real t,
                    amrex::iMultiFab& srcFlag,
                    amrex::MultiFab& src ) const override
      { data.physSrc( t, srcFlag, src ); }
      tk::real dtRestriction( const inciter::ctr::InputDeck& inputdeck,
                               const amrex::iMultiFab& srcFlag )
        const override
      { return data.dtRestriction( inputdeck, srcFlag ); }
      T data;
    };

    std::unique_ptr< Concept > self;    //!< Base pointer used polymorphically
};

} // inciterhex::

#endif // PhysicsTerm_h
