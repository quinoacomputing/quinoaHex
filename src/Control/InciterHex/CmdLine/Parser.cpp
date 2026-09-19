// *****************************************************************************
/*!
  \file      src/Control/InciterHex/CmdLine/Parser.cpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     InciterHex's command line parser
  \details   This file defines the command-line argument parser for
     InciterHex, the AMReX-based tool.
*/
// *****************************************************************************

#include <cstdlib>
#include <cstring>
#include <iostream>

#include "InciterHex/CmdLine/Parser.hpp"

namespace inciterhex {

void parseCmdLine( int argc, char** argv, ctr::CmdLine& cmdline )
// *****************************************************************************
//  Parse the command line for InciterHex
//! \param[in] argc Number of C-style character arrays in argv
//! \param[in] argv C-style character array of character arrays
//! \param[in,out] cmdline Command-line stack where data is stored from
//!   parsing
// *****************************************************************************
{
  for (int i=1; i<argc; ++i) {
    const std::string arg( argv[i] );
    if (arg == "-v" || arg == "--verbose") {
      cmdline.verbose = true;
    } else if (arg == "-h" || arg == "--help") {
      cmdline.help = true;
    } else if (arg == "--helpctr") {
      cmdline.helpctr = true;
    } else if (arg == "--helpkw") {
      if (i+1 >= argc) {
        std::cerr << "inciterhex: option '" << arg << "' requires an "
                     "argument\n";
        exit( EXIT_FAILURE );
      }
      cmdline.helpkw = argv[++i];
    } else if (arg == "-c" || arg == "--control") {
      if (i+1 >= argc) {
        std::cerr << "inciterhex: option '" << arg << "' requires an "
                     "argument\n";
        exit( EXIT_FAILURE );
      }
      cmdline.control = argv[++i];
    } else {
      std::cerr << "inciterhex: unknown command-line argument '" << arg
                 << "'\n";
      exit( EXIT_FAILURE );
    }
  }

  if (cmdline.help) {
    std::cout <<
      "Usage: inciterhex [OPTION]...\n\n"
      "  -h, --help              Display this help and exit\n"
      "  -v, --verbose           Verbose screen output\n"
      "  -c, --control <file>    Control file (input deck) name\n"
      "      --helpctr           Display help on control file keywords\n"
      "      --helpkw <keyword>  Display help on a single keyword\n";
    exit( EXIT_SUCCESS );
  }

  // Printing keyword help does not require a control file
  if (cmdline.helpctr || !cmdline.helpkw.empty()) return;

  if (cmdline.control.empty()) {
    std::cerr << "inciterhex: no control file specified, use -c/--control\n";
    exit( EXIT_FAILURE );
  }
}

} // inciterhex::
