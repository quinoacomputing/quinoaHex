// *****************************************************************************
/*!
  \file      src/InciterHex/TransporterHex.cpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     TransporterHex drives inciterhex, AMReX-based Inciter tool
  \details   TransporterHex drives inciterhex, the plain-executable,
    AMReX-based counterpart of Inciter's Transporter.
*/
// *****************************************************************************

#include <ctime>
#include <unistd.h>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numeric>

#include "NoWarning/AMReX.hpp"
#include "NoWarning/AMReX_Print.hpp"
#include "TransporterHex.hpp"

#include "QuinoaConfig.hpp"
#include "FieldWriter.hpp"
#include "MultiMatIndexing.hpp"

using inciterhex::TransporterHex;

TransporterHex::TransporterHex(
  const tk::Print& print,
  const inciter::ctr::InputDeck& inputdeck,
  int argc, char** argv ) :
  m_print( print ),
  m_inputdeck( inputdeck ),
  m_domainGeom(),
  m_decompBoxArray(),
  m_decompMap(),
  m_bcrec(),
  m_timer(),
  m_compute_timer(),
  m_grind_timer(),
  m_scheme(),
  m_initL2res(),
  m_t( 0.0 ),
  m_it( 0 ),
  m_field_time_floor( 0.0 )
// *****************************************************************************
// Constructor
//! \param[in] print Pretty printer
//! \param[in] inputdeck Parsed input deck
//! \param[in] argc Number of command-line arguments
//! \param[in] argv Command-line arguments
// *****************************************************************************
{
  // Real Transporter is only ever constructed once, by Charm++'s main chare
  // on PE 0. inciterhex has no main chare: every MPI rank runs this
  // constructor, so screen output (but not domain-decomposition setup,
  // which every rank needs) must be explicitly restricted to rank 0 to
  // avoid every rank printing the same banners/config/domain info.
  const bool doprint = amrex::ParallelDescriptor::IOProcessor();

  if (doprint) {
    m_print.headerInciter();
    echoBuildEnv( "inciterhex" );
    echoRunEnv( argc, argv );
    echoInputDeck();
  }

  // If the desired max number of time steps is larger than zero, and the
  // termination time is larger than the initial time, and the constant time
  // step size (if that is used) is smaller than the duration of the time to
  // be simulated, we have work to do, otherwise, finish right away.
  if ( !workToDo() ) {
    if (doprint) m_print << "\nNo time stepping requested. Exiting.\n\n";
  } else {
    createPartitioner( doprint );
    m_scheme->setup( m_decompBoxArray, m_decompMap, m_domainGeom, m_bcrec );
    diagHeader( doprint );
    timeStep( doprint );
  }
}

void
TransporterHex::timeStep( bool doprint )
// *****************************************************************************
// Advance the solution in time until termination
//! \param[in] doprint True if this rank should write diagnostics
// *****************************************************************************
{
  const auto t0 = m_inputdeck.get< tag::t0 >();
  const auto term = m_inputdeck.get< tag::term >();
  const auto nstep = m_inputdeck.get< tag::nstep >();
  const auto cfl = m_inputdeck.get< tag::cfl >();
  const auto diagfreq = m_inputdeck.get< tag::diagnostics, tag::interval >();
  const auto fofreq = m_inputdeck.get< tag::field_output, tag::interval >();
  const auto fotime =
    m_inputdeck.get< tag::field_output, tag::time_interval >();
  const auto disabled = std::numeric_limits< uint32_t >::max();
  const auto eps = std::numeric_limits< tk::real >::epsilon();

  m_it = 0;
  m_t = t0;
  m_field_time_floor = fotime > eps ? std::floor(m_t / fotime) : 0.0;

  if (doprint) {
    m_print.section( "Time integration", "Euler/Navier-Stokes solver" );
    m_print << "     Legend: it - iteration count\n"
            << "             t - physics time\n"
            << "            dt - physics time step size\n"
            << "           ETE - estimated wall-clock time elapsed (h:m:s)\n"
            << "           ETA - estimated wall-clock time for accomplishment (h:m:s)\n"
            << "           EGT - estimated grind wall-clock time (ms/timestep)\n"
            << "           flg - status flags, legend:\n"
            << "                 f - field (volume and surface)\n"
            << "                 d - diagnostics\n"
            << "                 t - physics time history\n"
            << "                 h - h-refinement\n"
            << "                 l - load balancing\n"
            << "                 r - checkpoint\n"
            << "                 a - ALE mesh velocity linear solver did not converge\n"
            << "\n          it             t            dt        ETE        ETA        EGT  flg\n"
            << " -------------------------------------------------------------------------\n";
    m_print.diag( "Starting time stepping ..." );
  }

  m_compute_timer.zero();
  fieldOutput( m_it, m_t );
  m_grind_timer.zero();
  tk::real dt_prev(0.0);

  while (m_it < nstep && m_t < term) {
    auto dt = m_scheme->dt();
    amrex::ParallelDescriptor::ReduceRealMin( dt );
    dt *= cfl;
    // Truncate the size of the last time step to avoid overstepping term
    if (m_t+dt > term) dt = term - m_t;
    m_scheme->step( m_t, dt );
    ++m_it;
    m_t += dt;
    const bool diag_output = m_it % diagfreq == 0 || m_it == 1;
    if (diag_output)
      diagnostics( m_it, m_t, dt, doprint );

    const bool iter_output = fofreq != disabled && m_it % fofreq == 0;
    bool time_output = false;
    if (fotime > eps) {
      const auto current_floor = std::floor(m_t / fotime);
      time_output = current_floor - m_field_time_floor > eps;
      if (time_output) m_field_time_floor = current_floor;
    }
    const bool field_output = iter_output || time_output;
    if (field_output) fieldOutput( m_it, m_t );

    status( dt, field_output, diag_output, doprint );

    dt_prev = dt;
  }

  finish(dt_prev);
}

void
TransporterHex::status( tk::real dt,
                        bool field,
                        bool diagnostics,
                        bool doprint )
// *****************************************************************************
// Output one-line time-step status report
//! \param[in] dt Physical time step size
//! \param[in] field True if field output was written this time step
//! \param[in] diagnostics True if diagnostics were written this time step
//! \param[in] doprint True if this rank should write to screen
// *****************************************************************************
{
  const auto grind_time = static_cast<long long>(
    1000.0 * m_grind_timer.dsec() );
  m_grind_timer.zero();

  const auto tty = m_inputdeck.get< tag::ttyi >();
  if (!doprint || m_it % tty != 0) return;

  const auto term = m_inputdeck.get< tag::term >();
  const auto t0 = m_inputdeck.get< tag::t0 >();
  const auto nstep = m_inputdeck.get< tag::nstep >();

  tk::Timer::Watch ete, eta;
  m_compute_timer.eta( term-t0, m_t-t0, nstep, m_it, ete, eta );

  m_print << std::setfill(' ') << std::setw(8) << m_it << "  "
          << std::scientific << std::setprecision(6)
          << std::setw(12) << m_t << "  "
          << dt << "  "
          << std::setfill('0')
          << std::setw(3) << ete.hrs.count() << ":"
          << std::setw(2) << ete.min.count() << ":"
          << std::setw(2) << ete.sec.count() << "  "
          << std::setw(3) << eta.hrs.count() << ":"
          << std::setw(2) << eta.min.count() << ":"
          << std::setw(2) << eta.sec.count() << "  "
          << std::scientific << std::setprecision(6) << std::setfill(' ')
          << std::setw(9) << grind_time << "  ";

  if (field) m_print << 'f';
  if (diagnostics) m_print << 'd';
  m_print << std::endl;
}

void
TransporterHex::fieldOutput( uint64_t it, tk::real t )
// *****************************************************************************
// Write selected cell-centered fields in an AMReX plotfile
//! \param[in] it Iteration count
//! \param[in] t Physical time
// *****************************************************************************
{
  const auto& requested =
    m_inputdeck.get< tag::field_output, tag::elemvar >();
  const std::vector< std::string > all{
    "bulk-density", "material-indicator", "bulk-pressure",
    "x-velocity", "y-velocity", "z-velocity" };
  const auto& names = requested.empty() ? all : requested;
  const auto nmat = static_cast<int>(
    m_inputdeck.get< tag::multimat, tag::nmat >() );
  tk::writeFieldOutput( m_decompBoxArray, m_decompMap,
    m_scheme->solutionVec(), m_scheme->primitiveVec(), nmat, names,
    m_domainGeom, it, t );
}

std::string
TransporterHex::workdir()
// *****************************************************************************
// Wrapper for POSIX API's getcwd() from unistd.h
//! \return A stirng containing the current working directory
// *****************************************************************************
{
  char cwd[1024];

  if ( getcwd(cwd, sizeof(cwd)) != nullptr )
    return std::string( cwd );
  else
    Throw( "Error from POSIX API's getcwd()" );
}

std::string
TransporterHex::curtime()
// *****************************************************************************
// Wrapper for the standard C library's gettimeofday() from
//! \return A stirng containing the current date and time
// *****************************************************************************
{
  time_t current_time;
  char* c_time_string;

  // Obtain current time as seconds elapsed since the Epoch
  current_time = time( nullptr );

  if (current_time == static_cast<time_t>(-1))
    Throw( "Failure to compute the current time" );

  // Convert to local time format
  c_time_string = ctime(&current_time);

  if (c_time_string == nullptr)
    Throw( "Failure to convert the current time" );

  // Convert to std::string and remove trailing newline
  std::string str( c_time_string );
  str.erase( std::remove(str.begin(), str.end(), '\n'), str.end() );

  return str;
}

void
TransporterHex::echoBuildEnv( const std::string& executable ) const
// *****************************************************************************
// Echo build environment
//! \details Echo information read from build_dir/Base/Config.h filled by
//!    CMake based on src/Main/Config.h.in.
//! \param[in] executable Name of the executable
// *****************************************************************************
{
  m_print.section( "Build environment" );
  m_print.item( "Hostname", tk::build_hostname() );
  m_print.item( "Executable", executable );
  auto sha1 = tk::git_commit();
  if (sha1.find("NOTFOUND") == std::string::npos)
    m_print.item( "Revision SHA1", sha1 );
  m_print.item( "CMake build type", tk::build_type() );

#ifdef NDEBUG
  m_print.item( "Asserts", "off (turn on: CMAKE_BUILD_TYPE=DEBUG)" );
#else
  m_print.item( "Asserts", "on (turn off: CMAKE_BUILD_TYPE=RELEASE)" );
#endif

  m_print.item( "MPI C++ wrapper", tk::mpi_compiler() );
  m_print.item( "Underlying C++ compiler", tk::compiler() );
  m_print.item( "Build date", tk::build_date() );
}

void
TransporterHex::echoRunEnv( int argc, char** argv ) const
// *****************************************************************************
// Echo runtime environment
//! \param[in] argc Number of command-line arguments to executable
//! \param[in] argv C-style string array to command-line arguments to
//!   executable
// *****************************************************************************
{
  m_print.section( "Run-time environment" );

  m_print.item( "Date, time", curtime() );
  m_print.item( "Work directory", workdir() );
  m_print.item( "Executable (relative to work dir)", argv[0] );

  m_print.item( "Command line arguments" );
  m_print << '\'';
  if (argc>1) {
    for (auto i=1; i<argc-1; ++i) {
      m_print << std::string( argv[i] ) + ' ';
    }
    m_print << std::string( argv[argc-1] );
  }
  m_print << "'\n";

  m_print.item( "Number of processing elements",
                std::to_string( amrex::ParallelDescriptor::NProcs() ) );
}

void
TransporterHex::echoInputDeck() const
// *****************************************************************************
// Echo essential parsed input deck configuration to screen
// *****************************************************************************
{
  m_print.part( "Problem" );

  if ( !m_inputdeck.get< tag::title >().empty() )
    m_print.title( m_inputdeck.get< tag::title >() );

  const auto nstep = m_inputdeck.get< tag::nstep >();
  const auto t0 = m_inputdeck.get< tag::t0 >();
  const auto term = m_inputdeck.get< tag::term >();
  const auto cfl = m_inputdeck.get< tag::cfl >();

  m_print.section( "Discretization parameters" );
  m_print.item( "Number of time steps", nstep );
  m_print.item( "Start time", t0 );
  m_print.item( "Terminate time", term );
  m_print.item( "CFL coefficient", cfl );

  const auto& meshes = m_inputdeck.get< tag::mesh >();
  const auto& depvars = m_inputdeck.get< tag::depvar >();
  for (std::size_t i=0; i<meshes.size(); ++i) {
    m_print.item( "Dependent var name and assoc. mesh", std::string{depvars[i]}
      + " - " + meshes[i].get< tag::filename >() );
  }

  // Print I/O filenames
  m_print.section( "Input/Output filenames and directories" );
  m_print.item( "Field output file(s)", "plt#####" );
  m_print.item( "Diagnostics file", "diag" );

  // Print output intervals
  const auto& field = m_inputdeck.get< tag::field_output >();
  const auto& diag = m_inputdeck.get< tag::diagnostics >();
  const auto max_time = std::numeric_limits< tk::real >::max();

  m_print.section( "Output intervals (in units of iteration count)" );
  m_print.item( "Screen", m_inputdeck.get< tag::ttyi >() );
  m_print.item( "Field", field.get< tag::interval >() );
  m_print.item( "Diagnostics", diag.get< tag::interval >() );

  if (field.get< tag::time_interval >() < max_time)
  {
    m_print.section( "Output intervals (in units of physics time)" );
    m_print.item( "Field", field.get< tag::time_interval >() );
  }

  m_print.endpart();
}

int
TransporterHex::bcType( const std::string& bc )
// *****************************************************************************
// Translate a deck BC-type keyword to an AMReX BCType
//! \param[in] bc BC-type keyword as configured in the input deck
//! \return Matching amrex::BCType::mathematicalBndryTypes enum value
// *****************************************************************************
{
  if (bc == "dirichlet") return amrex::BCType::ext_dir;
  else if (bc == "symmetry") return amrex::BCType::reflect_even;
  else if (bc == "outflow") return amrex::BCType::foextrap;
  else if (bc == "periodic") return amrex::BCType::int_dir;
  else Throw( "Unknown boundary condition type: '" + bc + "'" );
}

void
TransporterHex::createPartitioner( bool doprint )
// *****************************************************************************
// Create domain decomposition and boundary conditions
//! \details This is inciterhex's AMReX-native counterpart of Transporter's
//!   createPartitioner(): instead of partitioning an unstructured mesh via
//!   Zoltan2, AMReX decomposes a structured/Cartesian box domain into boxes
//!   distributed across ranks, and boundary conditions are configured per
//!   domain face instead of per mesh sideset.
//! \param[in] doprint True if this rank should echo the configuration
// *****************************************************************************
{
  m_scheme.emplace( m_inputdeck.get< tag::scheme >(),
                    m_inputdeck.get< tag::pde >(),
                    m_inputdeck.get< tag::multimat, tag::problem >(),
                    m_inputdeck );

  const auto& mesh = m_inputdeck.get< tag::mesh >()[0];
  const auto& ext = mesh.get< tag::extents >();
  const auto& nc = mesh.get< tag::ncells >();
  const auto& bc = m_inputdeck.get< tag::bc >()[0];

  std::array< std::string, 6 > face{{ bc.get< tag::bc_xlo >(),
                                      bc.get< tag::bc_xhi >(),
                                      bc.get< tag::bc_ylo >(),
                                      bc.get< tag::bc_yhi >(),
                                      bc.get< tag::bc_zlo >(),
                                      bc.get< tag::bc_zhi >() }};

  amrex::RealBox rb( { ext[0], ext[2], ext[4] }, { ext[1], ext[3], ext[5] } );

  amrex::Box bx( amrex::IntVect(0,0,0),
                 amrex::IntVect( static_cast<int>(nc[0])-1,
                                 static_cast<int>(nc[1])-1,
                                 static_cast<int>(nc[2])-1 ) );

  amrex::Array< int, AMREX_SPACEDIM > isper{{
    face[0] == "periodic" ? 1 : 0,
    face[2] == "periodic" ? 1 : 0,
    face[4] == "periodic" ? 1 : 0 }};

  m_domainGeom = amrex::Geometry( bx, rb, /* coord = */ 0, isper );

  m_decompBoxArray = amrex::BoxArray( bx );
  m_decompBoxArray.maxSize( 32 );

  m_decompMap = amrex::DistributionMapping( m_decompBoxArray );

  // One BCRec (per solved field component; a single component for now, since
  // DOF/PDE-system wiring is not yet ported) translating the deck's 6
  // per-face BC keywords to AMReX's per-direction lo/hi BCType. Periodic
  // faces are handled by m_domainGeom's periodicity and are not consulted
  // here.
  m_bcrec.resize( 1 );
  for (std::size_t dir=0; dir<AMREX_SPACEDIM; ++dir) {
    m_bcrec[0].setLo( static_cast<int>(dir), isper[dir] ? amrex::BCType::int_dir
                                       : bcType( face[2*dir] ) );
    m_bcrec[0].setHi( static_cast<int>(dir), isper[dir] ? amrex::BCType::int_dir
                                       : bcType( face[2*dir+1] ) );
  }

  if (doprint) echoDomain();
}

void
TransporterHex::echoDomain() const
// *****************************************************************************
// Echo domain decomposition and boundary conditions to screen
// *****************************************************************************
{
  const auto& mesh = m_inputdeck.get< tag::mesh >()[0];
  const auto& ext = mesh.get< tag::extents >();
  const auto& nc = mesh.get< tag::ncells >();
  const auto& bc = m_inputdeck.get< tag::bc >()[0];

  m_print.section( "Domain decomposition" );
  m_print.item( "Domain extents (xlo,xhi,ylo,yhi,zlo,zhi)",
    std::to_string(ext[0]) + ',' + std::to_string(ext[1]) + ',' +
    std::to_string(ext[2]) + ',' + std::to_string(ext[3]) + ',' +
    std::to_string(ext[4]) + ',' + std::to_string(ext[5]) );
  m_print.item( "Number of cells (nx,ny,nz)",
    std::to_string(nc[0]) + ',' + std::to_string(nc[1]) + ',' +
    std::to_string(nc[2]) );
  m_print.item( "Total number of cells",
                std::to_string(m_domainGeom.Domain().numPts()) );
  m_print.item( "Number of boxes",
                std::to_string( m_decompBoxArray.size() ) );
  m_print.item( "Number of processing elements",
                std::to_string( amrex::ParallelDescriptor::NProcs() ) );

  m_print.section( "Boundary conditions" );
  m_print.item( "Low-x face (bc_xlo)", bc.get< tag::bc_xlo >() );
  m_print.item( "High-x face (bc_xhi)", bc.get< tag::bc_xhi >() );
  m_print.item( "Low-y face (bc_ylo)", bc.get< tag::bc_ylo >() );
  m_print.item( "High-y face (bc_yhi)", bc.get< tag::bc_yhi >() );
  m_print.item( "Low-z face (bc_zlo)", bc.get< tag::bc_zlo >() );
  m_print.item( "High-z face (bc_zhi)", bc.get< tag::bc_zhi >() );
}

bool
TransporterHex::workToDo() const
// *****************************************************************************
// Query whether there is any time stepping work to do
//! \return True if there is time-stepping work to do
// *****************************************************************************
{
  const auto nstep = m_inputdeck.get< tag::nstep >();
  const auto t0 = m_inputdeck.get< tag::t0 >();
  const auto term = m_inputdeck.get< tag::term >();

  return nstep != 0 && term > t0;
}

void
TransporterHex::diagHeader( bool doprint ) const
// *****************************************************************************
// Write diagnostics file header
//! \param[in] doprint True if this rank should write the file
// *****************************************************************************
{
  if (!doprint) return;

  const auto& diag = m_inputdeck.get< tag::diagnostics >();

  tk::DiagWriter dw( "diag", diag.get< tag::format >(),
                      diag.get< tag::precision >() );

  const auto var = m_scheme->diagnosticNames();
  std::vector< std::string > names;

  for (const auto& v : var) names.push_back( "L2(" + v + ')' );
  for (const auto& v : var) names.push_back( "L2(d" + v + ')' );
  names.push_back( "mE" );

  dw.header( names );
}

void
TransporterHex::diagnostics( uint64_t it, tk::real t, tk::real dt,
                              bool doprint )
// *****************************************************************************
// Compute and write one row of diagnostics
//! \param[in] it Iteration count
//! \param[in] t Physical time
//! \param[in] dt Time step size
//! \param[in] doprint True if this rank should write the file
//! \details AMReX norm and sum functions reduce across MPI ranks internally
// *****************************************************************************
{
  const auto& u = m_scheme->solutionVec();
  const auto& un = m_scheme->previousSolutionVec();
  const int ncomp = u.nComp();
  amrex::Vector< int > comps(static_cast<std::size_t>(ncomp));
  std::iota( begin(comps), end(comps), 0 );

  const auto* dx = m_domainGeom.CellSize();
  const auto cellvol = dx[0] * dx[1] * dx[2];
  const auto meshvol = cellvol *
    static_cast<tk::real>(m_domainGeom.Domain().numPts());

  auto l2u = u.norm2( comps );
  for (auto& norm : l2u) norm *= std::sqrt(cellvol / meshvol);

  std::vector< tk::real > l2res(static_cast<std::size_t>(ncomp), 0.0);
  for (amrex::MFIter mfi(u); mfi.isValid(); ++mfi) {
    const auto& uarr = u.array(mfi);
    const auto& unarr = un.array(mfi);
    amrex::LoopOnCpu( mfi.validbox(), [&] (int i, int j, int k) {
      for (int c=0; c<ncomp; ++c) {
        const auto du = uarr(i,j,k,c) - unarr(i,j,k,c);
        l2res[static_cast<std::size_t>(c)] += du * du;
      }
    } );
  }
  amrex::ParallelDescriptor::ReduceRealSum( l2res.data(), ncomp );
  for (auto& norm : l2res) norm = std::sqrt(cellvol * norm);

  if (m_initL2res.empty())
    m_initL2res.assign( begin(l2res), end(l2res) );
  for (std::size_t c=0; c<l2res.size(); ++c)
    l2res[c] /= m_initL2res[c] + 1.0e-12;

  const auto nmat = static_cast<int>(
    m_inputdeck.get< tag::multimat, tag::nmat >() );
  tk::real totalenergy(0.0);
  for (int m=0; m<nmat; ++m)
    totalenergy += cellvol * u.sum( energyIdx(nmat,m) );

  if (!doprint) return;

  const auto& diag = m_inputdeck.get< tag::diagnostics >();

  tk::DiagWriter dw( "diag", diag.get< tag::format >(),
                      diag.get< tag::precision >(), std::ios_base::app );

  std::vector< tk::real > diagnostics;
  diagnostics.insert( end(diagnostics), begin(l2u), end(l2u) );
  diagnostics.insert( end(diagnostics), begin(l2res), end(l2res) );
  diagnostics.push_back( totalenergy );

  dw.diag( it, t, dt, diagnostics );
}

void
TransporterHex::finish( tk::real dt )
// *****************************************************************************
// Finish time stepping: write final diagnostics, print total runtime
//! \param[in] dt Time step size at final time step
// *****************************************************************************
{
  const auto diagfreq =
    m_inputdeck.get< tag::diagnostics, tag::interval >();
  if (m_it % diagfreq != 0 && m_it != 1)
    diagnostics( m_it, m_t, dt, amrex::ParallelDescriptor::IOProcessor() );

  if (!amrex::ParallelDescriptor::IOProcessor()) return;

  std::vector< std::pair< std::string, tk::Timer::Watch > > timestamp;
  timestamp.emplace_back( "Compute time", m_compute_timer.hms() );
  timestamp.emplace_back( "Total runtime", m_timer.hms() );

  m_print.time( "Timers (h:m:s)", timestamp );
  m_print.endpart();
}
