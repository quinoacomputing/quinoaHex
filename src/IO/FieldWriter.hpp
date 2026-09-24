// *****************************************************************************
/*!
  \file      src/IO/FieldWriter.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     AMReX field output declaration
*/
// *****************************************************************************
#ifndef FieldWriter_h
#define FieldWriter_h

#include <cstdint>
#include <string>
#include <vector>

#include "NoWarning/AMReX_BoxArray.hpp"
#include "NoWarning/AMReX_DistributionMapping.hpp"
#include "NoWarning/AMReX_Geometry.hpp"
#include "NoWarning/AMReX_MultiFab.hpp"
#include "Types.hpp"

namespace tk {

//! Write selected cell-centered fields in an AMReX plotfile
void writeFieldOutput(
  const amrex::BoxArray& ba,
  const amrex::DistributionMapping& dm,
  const amrex::MultiFab& u,
  const amrex::MultiFab& p,
  int nmat,
  const std::vector< std::string >& names,
  const amrex::Geometry& geom,
  uint64_t it,
  tk::real t );

//! Add a plotfile and physical time to the ParaView series index
void appendFieldOutputSeries( const std::string& plotfile, tk::real time );

} // tk::

#endif // FieldWriter_h
