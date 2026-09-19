// *****************************************************************************
/*!
  \file      src/Control/Inciter/Options/Scheme.hpp
  \copyright 2012-2015 J. Bakosi,
             2016-2018 Los Alamos National Security, LLC.,
             2019-2021 Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Discretization scheme options for inciter
  \details   Discretization scheme options for inciter
*/
// *****************************************************************************
#ifndef SchemeOptions_h
#define SchemeOptions_h

#include <cstdint>
#include <brigand/sequences/list.hpp>

#include "Toggle.hpp"

namespace inciter {
namespace ctr {

//! Scheme types
enum class SchemeType : uint8_t { ALECG
                                , OversetFE
                                , DGP0
                                , P0P1 
                                , DGP1 
                                , DGP2
                                , PDG
                                , FV };

//! \brief Scheme options: outsource to base templated on enum type
class Scheme : public tk::Toggle< SchemeType > {

  public:
    //! \brief Options constructor
    //! \details Simply initialize in-line and pass associations to base, which
    //!    will handle client interactions
    explicit Scheme() :
      tk::Toggle< SchemeType >(
        //! Group, i.e., options, name
        "Scheme",
        //! Enums -> names (if defined, policy codes, if not, name)
        { { SchemeType::ALECG, "alecg" },
          { SchemeType::OversetFE, "oversetfe" },
          { SchemeType::DGP0, "dgp0" },
          { SchemeType::P0P1, "p0p1" },
          { SchemeType::DGP1, "dgp1" },
          { SchemeType::DGP2, "dgp2" },
          { SchemeType::PDG, "pdg" },
          { SchemeType::FV, "fv" } },
        //! keywords -> Enums
        { { "alecg", SchemeType::ALECG },
          { "oversetfe", SchemeType::OversetFE },
          { "dgp0", SchemeType::DGP0 },
          { "p0p1", SchemeType::P0P1 }, 
          { "dgp1", SchemeType::DGP1 }, 
          { "dgp2", SchemeType::DGP2 },
          { "pdg", SchemeType::PDG },
          { "fv", SchemeType::FV } } ) {}
};

} // ctr::
} // inciter::

#endif // SchemeOptions_h
