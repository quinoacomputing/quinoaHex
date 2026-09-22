// *****************************************************************************
/*!
  \file      src/PDE/MultiMatIndexing.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Multi-material system indexing functions for inciterhex
  \details   Pure index-arithmetic helpers copied from
    src/PDE/MultiMat/MultiMatIndexing.hpp.
*/
// *****************************************************************************
#ifndef MultiMatIndexing_h
#define MultiMatIndexing_h

#include <array>
#include <cstddef>

#include "Types.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"

namespace inciterhex {

//! Compile-time upper bound on the number of materials
//! \details A fixed bound is required for GpuArray-based stack scratch
//!   storage (unlike std::vector, GpuArray has a compile-time size);
//!   only the first m_nmat entries are ever used at runtime.
static constexpr std::size_t MaxMat = 10;

//! Compile-time upper bound on the number of components, derived from MaxMat
//! \details ncomp = 3*nmat+3 (volfrac, density, momentum(3), energy per
//!   material) and nprim = nmat+3 (pressure per material, velocity(3));
//!   solids are not supported -- nprim() throws if any material is
//!   configured solid, so this bound need not account for their extra
//!   Cauchy stress components.
static constexpr std::size_t MaxNumComp = (3*MaxMat+3) + (MaxMat+3);

//! Get the index of the required material volume fraction
//! \param[in] kmat Index of required material
//! \return Index of the required material volume fraction
inline int volfracIdx( int /*nmat*/, int kmat )
{ return kmat; }

//! Get the index of the required material continuity equation
//! \param[in] nmat Number of materials
//! \param[in] kmat Index of required material
//! \return Index of the required material continuity equation
inline int densityIdx( int nmat, int kmat )
{ return (nmat+kmat); }

//! Get the index of the required momentum equation component
//! \param[in] nmat Number of materials
//! \param[in] idir Required component direction;
//!   0: X-component,
//!   1: Y-component,
//!   2: Z-component.
//! \return Index of the required momentum equation component
inline int momentumIdx( int nmat, int idir )
{ return (2*nmat+idir); }

//! Get the index of the required material total energy equation
//! \param[in] nmat Number of materials
//! \param[in] kmat Index of required material
//! \return Index of the required material total energy equation
inline int energyIdx( int nmat, int kmat )
{ return (2*nmat+3+kmat); }

//! Get the index of the required material deformation gradient equation
//! \param[in] nmat Number of materials
//! \param[in] ksld Index of required solid
//! \param[in] i Row-index of required tensor component
//! \param[in] j Column-index of required tensor component
//! \return Index of the required material deformation gradient equation
inline int deformIdx( int nmat, int ksld, int i, int j )
{ return (2*nmat+3+nmat + 9*(ksld-1)+3*i+j); }

//! Get the index of the required velocity component from vector of primitives
//! \param[in] nmat Number of materials
//! \param[in] idir Required component direction;
//!   0: X-component,
//!   1: Y-component,
//!   2: Z-component.
//! \return Index of the required velocity component from vector of primitives
inline int velocityIdx( int nmat, int idir )
{ return nmat+idir; }

//! Get the index of the required material pressure from vector of primitives
//! \param[in] kmat Index of required material
//! \return Index of the required material pressure from vector of primitives
inline int pressureIdx( int /*nmat*/, int kmat )
{ return kmat; }

//! Get the index of the required material stress component from primitives
//! \param[in] nmat Number of materials
//! \param[in] ksld Index of required solid
//! \param[in] i Index of required stress component
//! \return Index of the required material Cauchy stress component from vector
//!   of primitives
inline int stressIdx( int nmat, int ksld, int i )
{ return (nmat+3 + 6*(ksld-1)+i); }

//! Determine whether a material's volume fraction is above threshold
//! \param[in] deck Input deck to query (used where no g_inputdeck
//!   global is available, e.g. inciterhex)
//! \param[in] volfrac Volume fraction of the material in question
//! \return True if the material's volume fraction is above threshold
inline bool matExists( const inciter::ctr::InputDeck& deck,
  tk::real volfrac )
{
  return
    (volfrac > 100.0*deck.get< tag::multimat, tag::min_volumefrac >())
    ? true : false;
}

//! Volume-fraction pressure-relaxation limit
inline tk::real volfracPRelaxLim()
{ return 1.0e-02; }

//! \brief Index for Cauchy stress components, since only the 6 independent
//!   components are stored.
const std::array< std::array< std::size_t, 3 >, 3 > stressCmp{{
  {{0, 3, 4}},
  {{3, 1, 5}},
  {{4, 5, 2}} }};

} // inciterhex::

#endif // MultiMatIndexing_h
