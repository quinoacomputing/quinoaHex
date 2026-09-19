// *****************************************************************************
/*!
  \file      src/Control/Inciter/Options/Material.hpp
  \copyright 2012-2015 J. Bakosi,
             2016-2018 Los Alamos National Security, LLC.,
             2019-2021 Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Material types for inciter
  \details   Material types for inciter.
*/
// *****************************************************************************
#ifndef MaterialOptions_h
#define MaterialOptions_h

#include <cstdint>
#include <brigand/sequences/list.hpp>

#include "Toggle.hpp"

namespace inciter {
namespace ctr {

//! Material types
enum class MaterialType : uint8_t { STIFFENEDGAS
                                  , JWL
                                  , LINEARMIEGRUNEISEN
                                  , WILKINSALUMINUM
                                  , GODUNOVROMENSKI
                                  };

//! \brief Material options: outsource to base templated on enum type
class Material : public tk::Toggle< MaterialType > {

  public:
    //! \brief Options constructor
    //! \details Simply initialize in-line and pass associations to base, which
    //!    will handle client interactions
    explicit Material() :
      tk::Toggle< MaterialType >(
        //! Group, i.e., options, name
        "Material EOS",
        //! Enums -> names (if defined, policy codes, if not, name)
        { { MaterialType::STIFFENEDGAS, "stiffenedgas" }
        , { MaterialType::JWL, "jwl" }
        , { MaterialType::LINEARMIEGRUNEISEN, "linear_miegruneisen" }
        , { MaterialType::WILKINSALUMINUM, "wilkins_aluminum" }
        , { MaterialType::GODUNOVROMENSKI, "godunovromenski" }
        },
        //! keywords -> Enums
        { { "stiffenedgas", MaterialType::STIFFENEDGAS }
        , { "jwl", MaterialType::JWL }
        , { "linear_miegruneisen", MaterialType::LINEARMIEGRUNEISEN }
        , { "wilkins_aluminum", MaterialType::WILKINSALUMINUM }
        , { "godunovromenski", MaterialType::GODUNOVROMENSKI }
        } )
    {}

};

} // ctr::
} // inciter::

#endif // MaterialOptions_h
