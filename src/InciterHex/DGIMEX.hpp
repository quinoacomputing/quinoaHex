// *****************************************************************************
/*!
  \file      src/InciterHex/DGIMEX.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Discontinuous Galerkin method with IMEX-RK for inciterhex
*/
// *****************************************************************************
#ifndef DGIMEX_h
#define DGIMEX_h

#include "NoWarning/AMReX_MultiFab.hpp"
#include "NoWarning/AMReX_BoxArray.hpp"
#include "NoWarning/AMReX_DistributionMapping.hpp"
#include "InciterHex/Options/PDE.hpp"
#include "InciterHex/Options/Problem.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"
#include "PDE.hpp"

namespace inciterhex {

//! Concrete cell-centered discretization scheme
class DGIMEX {

  public:
    //! Constructor
    //! \param[in] pde PDE type
    //! \param[in] problem Problem type
    //! \param[in] inputdeck Parsed input deck
    explicit DGIMEX(
      inciter::ctr::PDEType pde,
      inciter::ctr::ProblemType problem,
      const inciter::ctr::InputDeck& inputdeck ) :
      m_pde( pde, problem, inputdeck ) {}

    //! Allocate and set up the scheme's solution state
    void setup( const amrex::BoxArray& ba, const amrex::DistributionMapping& dm );

    //! Access the solution state
    const amrex::MultiFab& solutionVec() const { return m_u; }
    //! Access the solution state
    amrex::MultiFab& solutionVec() { return m_u; }

    //! Access the primitive variable vector
    const amrex::MultiFab& primitiveVec() const { return m_p; }
    //! Access the primitive variable vector
    amrex::MultiFab& primitiveVec() { return m_p; }

  private:
    //! PDE solved by this scheme
    PDE m_pde;
    //! Solution state storage
    amrex::MultiFab m_u;
    //! Primitive variable vector storage
    amrex::MultiFab m_p;
};

} // inciterhex::

#endif // DGIMEX_h
