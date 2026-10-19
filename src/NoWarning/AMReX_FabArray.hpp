// *****************************************************************************
/*!
  \file      src/NoWarning/AMReX_FabArray.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Include AMReX_FabArray.H with compiler warnings disabled
*/
// *****************************************************************************
#ifndef nowarning_AMReX_FabArray_h
#define nowarning_AMReX_FabArray_h

#include "Macro.hpp"

#if defined(__clang__)
  #pragma clang diagnostic push
  #pragma clang diagnostic ignored "-Wextra-semi-stmt"
  #pragma clang diagnostic ignored "-Wcast-qual"
#elif defined(STRICT_GNUC)
  #pragma GCC diagnostic push
  #pragma GCC diagnostic ignored "-Wcast-qual"
#endif

#include <AMReX_FabArray.H>

#if defined(__clang__)
  #pragma clang diagnostic pop
#elif defined(STRICT_GNUC)
  #pragma GCC diagnostic pop
#endif

#endif // nowarning_AMReX_FabArray_h
