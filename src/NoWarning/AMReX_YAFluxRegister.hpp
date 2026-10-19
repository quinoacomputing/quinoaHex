// *****************************************************************************
/*!
  \file      src/NoWarning/AMReX_YAFluxRegister.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Include AMReX_YAFluxRegister.H with compiler warnings disabled
*/
// *****************************************************************************
#ifndef nowarning_AMReX_YAFluxRegister_h
#define nowarning_AMReX_YAFluxRegister_h

#include "Macro.hpp"

#if defined(__clang__)
  #pragma clang diagnostic push
  #pragma clang diagnostic ignored "-Wextra-semi-stmt"
  #pragma clang diagnostic ignored "-Wdocumentation"
  #pragma clang diagnostic ignored "-Wdocumentation-unknown-command"
  #pragma clang diagnostic ignored "-Wsign-conversion"
#elif defined(STRICT_GNUC)
  #pragma GCC diagnostic push
  #pragma GCC diagnostic ignored "-Wsign-conversion"
#endif

#include <AMReX_YAFluxRegister.H>

#if defined(__clang__)
  #pragma clang diagnostic pop
#elif defined(STRICT_GNUC)
  #pragma GCC diagnostic pop
#endif

#endif // nowarning_AMReX_YAFluxRegister_h
