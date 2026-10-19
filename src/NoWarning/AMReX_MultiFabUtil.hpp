// *****************************************************************************
/*!
  \file      src/NoWarning/AMReX_MultiFabUtil.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Include AMReX_MultiFabUtil.H with compiler warnings disabled
*/
// *****************************************************************************
#ifndef nowarning_AMReX_MultiFabUtil_h
#define nowarning_AMReX_MultiFabUtil_h

#include "Macro.hpp"

#ifdef Assert
  #pragma push_macro("Assert")
  #undef Assert
  #define QUINOA_RESTORE_ASSERT
#endif

#if defined(__clang__)
  #pragma clang diagnostic push
  #pragma clang diagnostic ignored "-Wextra-semi-stmt"
  #pragma clang diagnostic ignored "-Wold-style-cast"
  #pragma clang diagnostic ignored "-Wsign-conversion"
  #pragma clang diagnostic ignored "-Wimplicit-int-conversion"
  #pragma clang diagnostic ignored "-Wfloat-equal"
  #pragma clang diagnostic ignored "-Wcast-qual"
  #pragma clang diagnostic ignored "-Wswitch-default"
  #pragma clang diagnostic ignored "-Wswitch-enum"
  #pragma clang diagnostic ignored "-Wdocumentation"
  #pragma clang diagnostic ignored "-Wdocumentation-unknown-command"
  #pragma clang diagnostic ignored "-Wcast-align"
  #pragma clang diagnostic ignored "-Wimplicit-fallthrough"
#elif defined(STRICT_GNUC)
  #pragma GCC diagnostic push
  #pragma GCC diagnostic ignored "-Wold-style-cast"
  #pragma GCC diagnostic ignored "-Wsign-conversion"
  #pragma GCC diagnostic ignored "-Wfloat-equal"
  #pragma GCC diagnostic ignored "-Wcast-qual"
  #pragma GCC diagnostic ignored "-Wcast-align"
#endif

#include <AMReX_MultiFabUtil.H>

#ifdef QUINOA_RESTORE_ASSERT
  #pragma pop_macro("Assert")
  #undef QUINOA_RESTORE_ASSERT
#endif

#if defined(__clang__)
  #pragma clang diagnostic pop
#elif defined(STRICT_GNUC)
  #pragma GCC diagnostic pop
#endif

#endif // nowarning_AMReX_MultiFabUtil_h
