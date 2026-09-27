// *****************************************************************************
/*!
  \file      src/InciterHex/TransporterHex.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     TransporterHex drives inciterhex, AMReX-based Inciter tool
  \details   TransporterHex drives inciterhex, the plain-executable,
    AMReX-based counterpart of Inciter's Transporter. It replicates
    Transporter's startup sequence (banners, deck parsing, work-to-do
    check) without a Charm++ runtime.
*/
// *****************************************************************************
#ifndef TransporterHex_h
#define TransporterHex_h

#include <string>
#include <array>
#include <optional>
#include <vector>

#include "NoWarning/AMReX.hpp"

#include "AMRHierarchy.hpp"
#include "Print.hpp"
#include "Timer.hpp"
#include "DiagWriter.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"

namespace inciterhex {

//! TransporterHex drives inciterhex
class TransporterHex {

  public:
    //! Constructor
    explicit TransporterHex( const tk::Print& print,
                             const inciter::ctr::InputDeck& inputdeck,
                             int argc, char** argv );

    //! Query whether there is any time stepping work to do
    bool workToDo() const;

    //! Advance the solution in time until termination
    void timeStep( bool doprint );

    //! Write diagnostics file header
    void diagHeader( bool doprint ) const;

    //! Compute and write one row of diagnostics
    void diagnostics( uint64_t it, tk::real t, tk::real dt, bool doprint );

    //! Output one-line time-step status report
    void status( tk::real dt, bool field, bool diagnostics, bool adapted,
                 bool doprint );

    //! Finish time stepping: write final diagnostics, print total runtime
    void finish( tk::real dt );

    //! Write selected cell-centered fields in an AMReX plotfile
    void fieldOutput( uint64_t it, tk::real t );

  private:
    //! Pretty printer
    const tk::Print& m_print;
    //! Parsed input deck
    const inciter::ctr::InputDeck& m_inputdeck;
    //! AMR hierarchy and per-level solution state
    std::optional< AMRHierarchy > m_amr;
    //! Wall-clock timer, started at construction, for total-runtime timing
    tk::Timer m_timer;
    //! Wall-clock timer, started when time stepping begins
    tk::Timer m_compute_timer;
    //! Wall-clock timer measuring the duration of the latest time step
    tk::Timer m_grind_timer;
    //! \brief Initial (baseline) L2 residual norm, seeded by the first call
    //!   to diagnostics(), used to normalize later residuals
    std::vector< tk::real > m_initL2res;
    //! Current physical time
    tk::real m_t;
    //! Current iteration count
    uint64_t m_it;
    //! Recent floor of physical time divided by field output interval
    tk::real m_field_time_floor;

    //! Return current working directory
    static std::string workdir();

    //! Return current date and time
    static std::string curtime();

    //! Echo build environment
    void echoBuildEnv( const std::string& executable ) const;

    //! Echo runtime environment
    void echoRunEnv( int argc, char** argv ) const;

    //! Echo essential parsed input deck configuration to screen
    void echoInputDeck() const;

    //! Create domain decomposition and boundary conditions
    void createPartitioner( bool doprint );

    //! Translate a deck BC-type keyword to an AMReX BCType
    static int bcType( const std::string& bc );

    //! Echo domain decomposition and boundary conditions to screen
    void echoDomain() const;
};

} // inciterhex::

#endif // TransporterHex_h
