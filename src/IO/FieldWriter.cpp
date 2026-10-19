// *****************************************************************************
/*!
  \file      src/IO/FieldWriter.cpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     AMReX field output implementation
*/
// *****************************************************************************

#include <fstream>
#include <iomanip>
#include <sstream>

#include "NoWarning/AMReX.hpp"
#include "NoWarning/AMReX_PlotFileUtil.hpp"
#include "Exception.hpp"
#include "FieldWriter.hpp"
#include "MultiMatIndexing.hpp"

namespace {

enum class Field {
  BulkDensity,
  MaterialIndicator,
  BulkPressure,
  XVelocity,
  YVelocity,
  ZVelocity
};

Field
fieldKind( const std::string& name )
// *****************************************************************************
// Return the field selector corresponding to an output-variable name
//! \param[in] name Configured field-output variable name
//! \return Field selector used to evaluate the output variable
// *****************************************************************************
{
  if (name == "bulk-density") return Field::BulkDensity;
  if (name == "material-indicator") return Field::MaterialIndicator;
  if (name == "bulk-pressure") return Field::BulkPressure;
  if (name == "x-velocity") return Field::XVelocity;
  if (name == "y-velocity") return Field::YVelocity;
  if (name == "z-velocity") return Field::ZVelocity;

  Throw( "Unsupported field-output variable: '" + name + "'" );
}

#if defined(__clang__)
  #pragma clang diagnostic push
  #pragma clang diagnostic ignored "-Wcovered-switch-default"
#endif

AMREX_GPU_HOST_DEVICE
inline amrex::Real
fieldValue( Field field, const auto& ua, const auto& pa,
            int i, int j, int k, int nmat )
// *****************************************************************************
// Evaluate one selected field at a cell
//! \param[in] field Field selector
//! \param[in] ua Conserved solution data
//! \param[in] pa Primitive solution data
//! \param[in] i Cell index in the x direction
//! \param[in] j Cell index in the y direction
//! \param[in] k Cell index in the z direction
//! \param[in] nmat Number of materials
//! \return Selected field value at the cell
// *****************************************************************************
{
  amrex::Real value = 0.0;
  switch (field) {
    case Field::BulkDensity:
      for (int m=0; m<nmat; ++m)
        value += ua(i,j,k,inciterhex::densityIdx(nmat,m));
      break;
    case Field::MaterialIndicator:
      for (int m=0; m<nmat; ++m)
        value += ua(i,j,k,inciterhex::volfracIdx(nmat,m)) * (m+1);
      break;
    case Field::BulkPressure:
      for (int m=0; m<nmat; ++m)
        value += pa(i,j,k,inciterhex::pressureIdx(nmat,m));
      break;
    case Field::XVelocity:
    case Field::YVelocity:
    case Field::ZVelocity: {
      const auto dir = static_cast<int>(field) -
                       static_cast<int>(Field::XVelocity);
      value = pa(i,j,k,inciterhex::velocityIdx(nmat,dir));
      break;
    }
    default:
      break;
  }
  return value;
}

#if defined(__clang__)
  #pragma clang diagnostic pop
#endif

} // namespace

void
tk::appendFieldOutputSeries( const std::string& plotfile, tk::real time )
// *****************************************************************************
// Append a plotfile entry to the ParaView field-output series index
//! \param[in] plotfile Plotfile directory name
//! \param[in] time Physical time represented by the plotfile
// *****************************************************************************
{
  if (!amrex::ParallelDescriptor::IOProcessor()) return;

  const std::string filename = "plot_files.series";
  std::ifstream input( filename );
  std::stringstream contents;
  contents << input.rdbuf();
  auto text = contents.str();

  std::ostringstream entry;
  entry << "    { \"name\": \"" << plotfile
        << "\", \"time\": " << std::setprecision(17) << time << " }";

  if (text.empty()) {
    std::ofstream output( filename );
    output << "{ \"file-series-version\": \"1.0\", \"files\": [\n"
           << entry.str() << "\n]}\n";
    return;
  }

  const auto close = text.rfind(']');
  if (close == std::string::npos)
    Throw( "Malformed field-output series file: " + filename );

  const auto previous = text.find_last_not_of(" \t\n", close - 1);
  if (previous == std::string::npos)
    Throw( "Malformed field-output series file: " + filename );

  const auto separator = text[previous] == '[' ? "\n" : ",\n";
  const auto insertion = previous + 1;
  text.insert( insertion, separator );
  text.insert( insertion + std::string(separator).size(), entry.str() );

  std::ofstream output( filename, std::ios::trunc );
  output << text;
}

void
tk::writeFieldOutput(
  const amrex::Vector< const amrex::MultiFab* >& u,
  const amrex::Vector< const amrex::MultiFab* >& p,
  int nmat,
  const std::vector< std::string >& names,
  const amrex::Vector< amrex::Geometry >& geom,
  const amrex::Vector< amrex::IntVect >& refRatio,
  uint64_t it,
  tk::real t )
// *****************************************************************************
// Write selected cell-centered fields in a multilevel AMReX plotfile
//! \param[in] u Per-level conservative solution vectors
//! \param[in] p Per-level primitive solution vectors
//! \param[in] nmat Number of materials
//! \param[in] names Names of fields to write
//! \param[in] geom Per-level domain geometries
//! \param[in] refRatio Refinement ratio between adjacent levels
//! \param[in] it Iteration count
//! \param[in] t Physical time
// *****************************************************************************
{
  Assert( !u.empty() && u.size() == p.size() && u.size() == geom.size(),
    "Invalid multilevel field-output data" );
  Assert( refRatio.size()+1 == u.size(),
    "Invalid multilevel field-output refinement ratios" );

  std::vector< Field > fields;
  fields.reserve( names.size() );
  for (const auto& name : names)
    fields.push_back( fieldKind(name) );

  // Get AMR details
  const auto nlevels = static_cast<int>(u.size());
  const auto nlevelSize = static_cast<std::size_t>(nlevels);
  amrex::Vector< amrex::MultiFab > output( nlevelSize );
  amrex::Vector< const amrex::MultiFab* > outputPtr( nlevelSize );

  // Loop over AMR levels
  for (std::size_t l=0; l<nlevelSize; ++l) {
    output[l] = amrex::MultiFab(
      u[l]->boxArray(), u[l]->DistributionMap(),
      static_cast<int>(names.size()), /* ngrow = */ 0 );
    outputPtr[l] = &output[l];

    // Fill in each level's field output
    for (int c=0; c<static_cast<int>(names.size()); ++c) {
      for (amrex::MFIter mfi(output[l]); mfi.isValid(); ++mfi) {
        const auto bx = mfi.validbox();
        auto out = output[l].array(mfi);
        const auto ua = u[l]->const_array(mfi);
        const auto pa = p[l]->const_array(mfi);
        const auto field = fields[static_cast<std::size_t>(c)];
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
          out(i,j,k,c) = fieldValue(field, ua, pa, i, j, k, nmat);
        });
      }
    }
  }

  const amrex::Vector< std::string > amrex_names( names.begin(), names.end() );

  // Output file/dir name
  const auto plotfile = amrex::Concatenate("plt", static_cast<int>(it), 7);
  const amrex::Vector< int > levelSteps( nlevelSize, static_cast<int>(it) );

  // Write field output
  amrex::WriteMultiLevelPlotfile( plotfile, nlevels, outputPtr, amrex_names,
    geom, t, levelSteps, refRatio );

  // Field output series file update
  appendFieldOutputSeries( plotfile, t );
}
