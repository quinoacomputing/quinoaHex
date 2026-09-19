// *****************************************************************************
/*!
  \file      src/PDE/PDE.cpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Polymorphic PDE wrapper for inciterhex
*/
// *****************************************************************************

#include "PDE.hpp"
#include "MultiMatHex.hpp"
#include "Problem/UserDefined.hpp"
#include "Exception.hpp"

using inciterhex::PDE;

std::unique_ptr< PDE::Concept >
PDE::makeConcept( inciter::ctr::PDEType pde,
                     inciter::ctr::ProblemType problem,
                     const inciter::ctr::InputDeck& inputdeck )
// *****************************************************************************
//  Create the concept-model wrapping the configured PDE
//! \param[in] pde PDE type
//! \param[in] problem Problem type
//! \param[in] inputdeck Parsed input deck
//! \return Concept-model wrapping the configured PDE
// *****************************************************************************
{
  if (pde == inciter::ctr::PDEType::MULTIMAT) {
    if (problem == inciter::ctr::ProblemType::USER_DEFINED)
      return std::make_unique< Model< MultiMatHex< UserDefined > > >(
               MultiMatHex< UserDefined >( inputdeck ) );

    Throw( "Unsupported problem for inciterhex multimat" );
  }

  Throw( "Unsupported PDE for inciterhex" );
}

PDE::PDE( inciter::ctr::PDEType pde, inciter::ctr::ProblemType problem,
                const inciter::ctr::InputDeck& inputdeck )
  : self( makeConcept( pde, problem, inputdeck ) )
// *****************************************************************************
//  Constructor: create the PDE configured by the given PDE and problem type
//! \param[in] pde PDE type
//! \param[in] problem Problem type
//! \param[in] inputdeck Parsed input deck
// *****************************************************************************
{}
