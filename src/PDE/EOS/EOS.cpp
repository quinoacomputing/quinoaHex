// *****************************************************************************
/*!
  \file      src/PDE/EOS/EOS.cpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Deck-parameterized EOS construction for inciterhex
  \details   Defines EOS's deck-parameterized constructor, used by
    inciterhex, which has no g_inputdeck Charm++ global.
*/
// *****************************************************************************

#include "EOS/EOS.hpp"
#include "Exception.hpp"
#include "EOS/GetMatProp.hpp"

using inciter::EOS;

//! Constructor: build from an explicitly given input deck
//! \param[in] deck Input deck to query
//! \param[in] mattype Material type
//! \param[in] eq Type of PDE being solved
//! \param[in] k Material/species index
EOS::EOS( const ctr::InputDeck& deck, ctr::MaterialType mattype, EqType eq,
          std::size_t k )
{
  if (eq != EqType::multimat)
    Throw( "Unsupported PDE type for deck-parameterized EOS ctor "
           "(inciterhex only supports multimat today)" );

  if (mattype == ctr::MaterialType::STIFFENEDGAS) {
    auto g = getmatprop< tag::gamma >(deck, k);
    auto ps = getmatprop< tag::pstiff >(deck, k);
    auto c_v = getmatprop< tag::cv >(deck, k);
    auto mu = getmatprop< tag::mu >(deck, k);
    m_material = StiffenedGas(g, ps, c_v, mu);
  }
  else if (mattype == ctr::MaterialType::JWL) {
    auto w = getmatprop< tag::w_gru >(deck, k);
    auto c_v = getmatprop< tag::cv >(deck, k);
    auto A_jwl = getmatprop< tag::A_jwl >(deck, k);
    auto B_jwl = getmatprop< tag::B_jwl >(deck, k);
    auto R1_jwl = getmatprop< tag::R1_jwl >(deck, k);
    auto R2_jwl = getmatprop< tag::R2_jwl >(deck, k);
    auto rho0_jwl = getmatprop< tag::rho0_jwl >(deck, k);
    auto de_jwl = getmatprop< tag::de_jwl >(deck, k);
    auto rhor_jwl = getmatprop< tag::rhor_jwl >(deck, k);
    auto Tr_jwl = getmatprop< tag::Tr_jwl >(deck, k);
    auto Pr_jwl = getmatprop< tag::Pr_jwl >(deck, k);
    m_material = JWL(w, c_v, rho0_jwl, de_jwl, rhor_jwl, Tr_jwl, Pr_jwl,
      A_jwl, B_jwl, R1_jwl, R2_jwl);
  }
  else if (mattype == ctr::MaterialType::LINEARMIEGRUNEISEN) {
    auto gamma0 = getmatprop< tag::w_gru >(deck, k);
    auto alpha = getmatprop< tag::alpha >(deck, k);
    auto c0 = getmatprop< tag::c0 >(deck, k);
    auto s1 = getmatprop< tag::s1 >(deck, k);
    auto c_v = getmatprop< tag::cv >(deck, k);
    auto mu = getmatprop< tag::mu >(deck, k);
    auto rho0_gr = getmatprop< tag::rho0_jwl >(deck, k);
    m_material = LinearMieGruneisen(gamma0, rho0_gr, alpha, c0, s1, c_v, mu);
  }
  else if (mattype == ctr::MaterialType::WILKINSALUMINUM) {
    auto g = getmatprop< tag::gamma >(deck, k);
    auto c_v = getmatprop< tag::cv >(deck, k);
    auto mu = getmatprop< tag::mu >(deck, k);
    m_material = WilkinsAluminum(g, c_v, mu);
  }
  else if (mattype == ctr::MaterialType::GODUNOVROMENSKI) {
    auto g = getmatprop< tag::gamma >(deck, k);
    auto mu = getmatprop< tag::mu >(deck, k);
    auto rho0_gr = getmatprop< tag::rho0_jwl >(deck, k);
    auto alpha = getmatprop< tag::alpha >(deck, k);
    auto K0 = getmatprop< tag::K0 >(deck, k);
    m_material = GodunovRomenski(g, mu, rho0_gr, alpha, K0);
  }
  else
    Throw( "Unknown or unsupported EOS for inciterhex material " +
           std::to_string(k+1) );
}
