// *****************************************************************************
/*!
  \file      src/InciterHex/HexScheme.cpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Polymorphic discretization-scheme wrapper for inciterhex
*/
// *****************************************************************************

#include "HexScheme.hpp"
#include "DGIMEX.hpp"
#include "Exception.hpp"

using inciterhex::HexScheme;

std::unique_ptr< HexScheme::Concept >
HexScheme::makeConcept(
  inciter::ctr::SchemeType scheme,
  inciter::ctr::PDEType pde,
  inciter::ctr::ProblemType problem,
  const inciter::ctr::InputDeck& inputdeck )
// *****************************************************************************
//  Create the concept-model wrapping the configured discretization scheme
//! \param[in] scheme Discretization scheme type
//! \param[in] pde PDE type
//! \param[in] problem Problem type
//! \param[in] inputdeck Parsed input deck
//! \return Concept-model wrapping the configured discretization scheme
// *****************************************************************************
{
  if (scheme == inciter::ctr::SchemeType::DGP0)
    return std::make_unique< Model< DGIMEX > >(
             DGIMEX( pde, problem, inputdeck ) );

  Throw( "Unsupported scheme for inciterhex: only 'dgp0' is supported" );
}

HexScheme::HexScheme(
  inciter::ctr::SchemeType scheme,
  inciter::ctr::PDEType pde,
  inciter::ctr::ProblemType problem,
  const inciter::ctr::InputDeck& inputdeck ) :
  self( makeConcept( scheme, pde, problem, inputdeck ) )
// *****************************************************************************
//  Constructor: create the discretization scheme configured by the given
//  scheme, PDE, and problem type
//! \param[in] scheme Discretization scheme type
//! \param[in] pde PDE type
//! \param[in] problem Problem type
//! \param[in] inputdeck Parsed input deck
// *****************************************************************************
{}
