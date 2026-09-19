// *****************************************************************************
/*!
  \file      src/Main/InciterHex.cpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     InciterHex, AMReX-based tool, parallel hello-world entry point.
  \details   InciterHex, AMReX-based tool, parallel hello-world entry point.
    This file contains the definition of main(), the entry point of
    inciterhex.
*/
// *****************************************************************************

#include <cstdlib>
#include <iostream>

#include "NoWarning/AMReX.hpp"
#include "NoWarning/AMReX_Print.hpp"
#include "TransporterHex.hpp"

#include "Print.hpp"
#include "Writer.hpp"
#include "TaggedTupleDeepPrint.hpp"
#include "InciterHex/CmdLine/CmdLine.hpp"
#include "InciterHex/InputDeck/InputDeck.hpp"
#include "InciterHex/InputDeck/LuaParser.hpp"

#include "InciterHex/CmdLine/CmdLine.hpp"
#include "InciterHex/CmdLine/Parser.hpp"

//! Required by Base/Exception.cpp for backtrace-on-error control
bool g_trace = true;

int main( int argc, char* argv[] )
{
  amrex::Initialize( argc, argv );

  inciterhex::ctr::CmdLine cmdline;
  inciterhex::parseCmdLine( argc, argv, cmdline );

  tk::Print print( "inciterhex_screen.log",
                   cmdline.verbose ? std::cout : std::clog );

  // Print help on control file keywords or a single keyword, then exit
  if (cmdline.helpctr || !cmdline.helpkw.empty()) {
    inciter::ctr::InputDeck( &cmdline.ctrinfo );
    if (cmdline.helpctr)
      print.help< tk::QUIET >( "inciterhex", cmdline.ctrinfo,
                                "Control File Keywords:" );
    if (!cmdline.helpkw.empty()) {
      const auto it = cmdline.ctrinfo.find( cmdline.helpkw );
      if (it == cmdline.ctrinfo.end()) {
        std::cerr << "inciterhex: unknown keyword '" << cmdline.helpkw
                   << "'\n";
        amrex::Finalize();
        return EXIT_FAILURE;
      }
      print.helpkw< tk::QUIET >( "inciterhex",
        tk::ctr::HelpKw{ it->first, it->second, false } );
    }
    amrex::Finalize();
    return EXIT_SUCCESS;
  }

  inciter::ctr::InputDeck inputdeck;
  inciter::LuaParser( print, cmdline, inputdeck );

  tk::Writer inputlog( "inciterhex_input.log" );
  tk::print( inputlog.stream(), "inputdeck", inputdeck );

  inciterhex::TransporterHex transporter( print, inputdeck, argc, argv );

  // If there's no time-stepping work to do, finish right away, mirroring
  // Transporter's constructor, which calls finish() instead of proceeding
  // with a Charm++ event loop to gracefully finish through.
  if ( !transporter.workToDo() ) {
    amrex::Finalize();
    return 0;
  }

  transporter.finish();
  amrex::Finalize();
  return 0;
}
