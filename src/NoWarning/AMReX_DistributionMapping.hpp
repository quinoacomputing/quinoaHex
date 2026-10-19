// *****************************************************************************
/*!
  \file      src/NoWarning/AMReX_DistributionMapping.hpp
  \copyright 2026-     Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Include AMReX_DistributionMapping.H with turning off specific
             compiler warnings
*/
// *****************************************************************************
#ifndef nowarning_AMReX_DistributionMapping_h
#define nowarning_AMReX_DistributionMapping_h

#include "Macro.hpp"

#if defined(__clang__)
  #pragma clang diagnostic push
  #pragma clang diagnostic ignored "-Wextra-semi-stmt"
  #pragma clang diagnostic ignored "-Wold-style-cast"
  #pragma clang diagnostic ignored "-Wsign-conversion"
  #pragma clang diagnostic ignored "-Wimplicit-int-conversion"
#elif defined(STRICT_GNUC)
  #pragma GCC diagnostic push
  #pragma GCC diagnostic ignored "-Wold-style-cast"
  #pragma GCC diagnostic ignored "-Wsign-conversion"
#endif

#include <AMReX_DistributionMapping.H>

#if defined(__clang__)
  #pragma clang diagnostic pop
#elif defined(STRICT_GNUC)
  #pragma GCC diagnostic pop
#endif

#endif // nowarning_AMReX_DistributionMapping_h
