// *****************************************************************************
/*!
  \file      src/PDE/EOS/GetMatProp.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Deck-parameterized material property lookup for inciterhex
  \details   inciterhex has no g_inputdeck Charm++ global, so this provides
    a way to look up a material property given an explicit input deck.
*/
// *****************************************************************************
#ifndef GetMatProp_h
#define GetMatProp_h

#include "InciterHex/InputDeck/InputDeck.hpp"

namespace inciter {

//! Get a property for a material, from an explicitly given input deck
//! \tparam Prop Tag of property required
//! \param[in] deck Input deck to query
//! \param[in] imat Material-id whose property is required
//! \return Material property Prop
template< class Prop >
tk::real
getmatprop( const ctr::InputDeck& deck, std::size_t imat=0 ) {
  const auto& matprop = deck.get< tag::material >();
  const auto& map = deck.get< tag::matidxmap >();
  auto meos = map.template get< tag::eosidx >()[ imat ];
  auto midx = map.template get< tag::matidx >()[ imat ];
  auto pvec = matprop[ meos ].template get< Prop >();

  tk::real mp;
  if (!pvec.empty())
    mp = pvec[ midx ];
  else
    mp = 0.0;
  return mp;
}

} // inciter::

#endif // GetMatProp_h
