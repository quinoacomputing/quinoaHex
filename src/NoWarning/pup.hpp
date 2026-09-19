// *****************************************************************************
/*!
  \file      src/NoWarning/pup.hpp
  \copyright 2012-2015 J. Bakosi,
             2016-2018 Los Alamos National Security, LLC.,
             2019-2021 Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Include pup.h with turning off specific compiler warnings
*/
// *****************************************************************************
#ifndef nowarning_pup_h
#define nowarning_pup_h

#include "Macro.hpp"

#if defined(__clang__)
  #pragma clang diagnostic push
  #pragma clang diagnostic ignored "-Wconversion"
  #pragma clang diagnostic ignored "-Wdocumentation"
  #pragma clang diagnostic ignored "-Wundef"
  #pragma clang diagnostic ignored "-Wpadded"
  #pragma clang diagnostic ignored "-Wdocumentation-unknown-command"
  #pragma clang diagnostic ignored "-Wold-style-cast"
  #pragma clang diagnostic ignored "-Wunused-parameter"
  #pragma clang diagnostic ignored "-Wsign-compare"
  #pragma clang diagnostic ignored "-Wzero-as-null-pointer-constant"
  #pragma clang diagnostic ignored "-Wcast-qual"
  #pragma clang diagnostic ignored "-Wsuggest-override"
#elif defined(STRICT_GNUC)
  #pragma GCC diagnostic push
  #pragma GCC diagnostic ignored "-Wredundant-decls"
  #pragma GCC diagnostic ignored "-Wlong-long"
  #pragma GCC diagnostic ignored "-Wunused-parameter"
  #pragma GCC diagnostic ignored "-Wcast-qual"
  #pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
  #pragma GCC diagnostic ignored "-Wshadow"
  #pragma GCC diagnostic ignored "-Wmissing-field-initializers"
#endif

#ifndef QUINOA_DISABLE_CHARM
  #include <pup.h>
#else
#include <type_traits>
#include <cstddef>
#include <cstdint>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <map>
#include <list>
#include <set>

namespace PUP {
  //! Minimal stand-in for Charm++'s PUP::er, used only so headers that
  //! declare pup(PUP::er&) still compile when Charm++ is not linked in.
  //! Never exercised: nothing in a Charm++-free build calls .pup(). This
  //! provides the same overload shape real Charm's pup.h has for
  //! fundamental/enum/string types (a no-op catch-all), for tuples (used by
  //! TaggedTuple::m_members, unpacked element-wise), and for class types
  //! that actually define their own .pup() (detected via SFINAE, so it
  //! does not misfire on STL class-types like std::tuple/std::vector that
  //! have no .pup()), so Quinoa's existing pup()/operator| overloads for
  //! STL containers (Base/PUPUtil.hpp) keep resolving unambiguously on
  //! top of this.
  class er {
    public:
      template< typename T > er& operator()( T*, std::size_t )
      { return *this; }

      //! Detect if T has a member .pup(er&)
      template< typename T, typename = void >
      struct has_pup : std::false_type {};
      template< typename T >
      struct has_pup< T, std::void_t<
        decltype( std::declval<T&>().pup( std::declval<er&>() ) ) > >
        : std::true_type {};

      template< typename T,
                typename std::enable_if<
                  has_pup<T>::value, int >::type = 0 >
      er& operator|( T& t ) { t.pup(*this); return *this; }

      template< typename T,
                typename std::enable_if<
                  std::is_arithmetic<T>::value ||
                  std::is_enum<T>::value, int >::type = 0 >
      er& operator|( T& ) { return *this; }

      er& operator|( std::string& ) { return *this; }

      template< typename T >
      er& operator|( std::vector<T>& ) { return *this; }

      template< typename T >
      er& operator|( std::list<T>& ) { return *this; }

      template< typename T >
      er& operator|( std::set<T>& ) { return *this; }

      template< typename A, typename B >
      er& operator|( std::pair<A,B>& ) { return *this; }

      template< typename K, typename V, typename... Rest >
      er& operator|( std::map<K,V,Rest...>& ) { return *this; }

      template< std::size_t... I, typename... Ts >
      void pup_tuple( std::tuple<Ts...>& t, std::index_sequence<I...> )
      { (void)std::initializer_list<int>{ ( *this | std::get<I>(t), 0 )... }; }

      template< typename... Ts >
      er& operator|( std::tuple<Ts...>& t ) {
        pup_tuple( t, std::index_sequence_for<Ts...>{} );
        return *this;
      }

      bool isUnpacking() const { return false; }
      bool isSizing() const { return false; }
      bool isPacking() const { return false; }
  };
} // PUP::
#endif

#if defined(__clang__)
  #pragma clang diagnostic pop
#elif defined(STRICT_GNUC)
  #pragma GCC diagnostic pop
#endif

#endif // nowarning_pup_h
