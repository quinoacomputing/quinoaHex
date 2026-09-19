// *****************************************************************************
/*!
  \file      src/Control/InciterHex/CmdLine/CmdLine.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     InciterHex's command line definition
  \details   This file defines the data structure that stores the data
     parsed from the command line of InciterHex, the AMReX-based tool.
*/
// *****************************************************************************
#ifndef InciterHexCmdLine_h
#define InciterHexCmdLine_h

#include <string>

#include "HelpFactory.hpp"

namespace inciterhex {
//! InciterHex control facilitating user input to internal data transfer
namespace ctr {

//! CmdLine : command line parameters of InciterHex
struct CmdLine {
  bool verbose = false;      //!< Verbose screen output
  bool help = false;         //!< Display help on command-line arguments
  bool helpctr = false;      //!< Display help on control file keywords
  std::string helpkw;        //!< Display help on this single keyword, if set
  std::string control;       //!< Control file (input deck) name
  //! Help on control file keywords, filled in by InputDeck's constructor
  tk::ctr::HelpFactory ctrinfo;
};

} // ctr::
} // inciterhex::

#endif // InciterHexCmdLine_h
