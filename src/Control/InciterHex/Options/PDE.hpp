// *****************************************************************************
/*!
  \file      src/Control/Inciter/Options/PDE.hpp
  \copyright 2012-2015 J. Bakosi,
             2016-2018 Los Alamos National Security, LLC.,
             2019-2021 Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Partial differential equation options and associations for inciter
  \details   Partial differential equation options and associations for inciter
*/
// *****************************************************************************
#ifndef InciterPDEOptions_h
#define InciterPDEOptions_h

#include <cstdint>
#include <brigand/sequences/list.hpp>

#include "TaggedTuple.hpp"
#include "Toggle.hpp"
#include "Tags.hpp"
#include "InciterHex/Options/Physics.hpp"
#include "InciterHex/Options/Problem.hpp"

namespace inciter {
namespace ctr {

//! Differential equation types
enum class PDEType : uint8_t { MULTIMAT,
                               MULTISPECIES };

//! Differential equation key used to access a diff eq in a factory
using PDEKey =
  tk::TaggedTuple< brigand::list<
      tag::pde,         PDEType
    , tag::physics,     ctr::PhysicsType
    , tag::problem,     ctr::ProblemType
  > >;

//! Class with base templated on the above enum class with associations
class PDE : public tk::Toggle< PDEType > {

  public:
    //! Constructor: pass associations references to base, which will handle
    //! class-user interactions
    explicit PDE() :
      tk::Toggle< PDEType >( "Partial differential equation",
        //! Enums -> names
        { { PDEType::MULTIMAT, "multimat" },
          { PDEType::MULTISPECIES, "multispecies" }
        },
        //! keywords -> Enums
        { { "multimat", PDEType::MULTIMAT },
          { "multispecies", PDEType::MULTISPECIES }
        } ) {}
};

} // ctr::
} // inciter::

#endif // InciterPDEOptions_h
