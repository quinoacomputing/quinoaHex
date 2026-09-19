// *****************************************************************************
/*!
  \file      src/Control/InciterHex/CmdLine/Parser.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     InciterHex's command line parser
  \details   This file declares the command-line argument parser for
     InciterHex, the AMReX-based tool.
*/
// *****************************************************************************
#ifndef InciterHexCmdLineParser_h
#define InciterHexCmdLineParser_h

#include "InciterHex/CmdLine/CmdLine.hpp"

namespace inciterhex {

//! \brief Command-line parser for InciterHex.
//! \details Parses argv into a ctr::CmdLine. Exits the program with a zero
//!   exit code if --help was requested, or a nonzero exit code if an
//!   unknown argument was given.
void parseCmdLine( int argc, char** argv, ctr::CmdLine& cmdline );

} // inciterhex::

#endif // InciterHexCmdLineParser_h
