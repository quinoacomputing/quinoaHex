// *****************************************************************************
/*!
  \file      src/PDE/EOS/EOS.hpp
  \copyright 2012-2015 J. Bakosi,
             2016-2018 Los Alamos National Security, LLC.,
             2019-2021 Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Polymorphic variant-style implementation for equations of state,
    where children implement specific EOS functions.
*/
// *****************************************************************************
#ifndef EOS_h
#define EOS_h

#include <cstdint>
#include <variant>

#include "InciterHex/Options/Material.hpp"
#include "EOS/StiffenedGas.hpp"
#include "EOS/JWL.hpp"
#include "EOS/LinearMieGruneisen.hpp"
#include "EOS/WilkinsAluminum.hpp"
#include "EOS/GodunovRomenski.hpp"

namespace inciter { namespace ctr { class InputDeck; } }

namespace inciter {

//! Equation types
enum class EqType : uint8_t { multimat
                            , multispecies
                            };

//! Base class for generic forwarding interface to eos types
class EOS {

  private:
    //! Variant type listing all eos types modeling the same concept
    std::variant< StiffenedGas
                , JWL
                , LinearMieGruneisen
                , WilkinsAluminum
                , GodunovRomenski
                > m_material;

  public:
    //! Empty constructor
    explicit EOS() {}

    //! Constructor: build from an explicitly given input deck
    explicit EOS( const ctr::InputDeck& deck, ctr::MaterialType mattype,
                  EqType eq, std::size_t k );

    //! Entry method tags for specific EOS classes to use with compute()
    struct density {};
    struct pressure {};
    struct pressure_coldcompr {};
    struct soundspeed {};
    struct shearspeed {};
    struct totalenergy {};
    struct temperature {};
    struct min_eff_pressure {};
    struct refDensity {};
    struct refPressure {};
    struct rho0 {};
    struct gas_constant {};
    struct internalenergy {};
    struct cv {};
    struct cp {};
    struct viscCoeff {};
    //! Call EOS function
    //! \tparam Fn Function tag identifying the function to call
    //! \tparam Args Types of arguments to pass to function
    //! \param[in] args Arguments to member function to be called
    //! \details This function issues a call to a member function of the
    //!   EOS vector and is thus equivalent to mat_blk[imat].Fn(...).
    template< typename Fn, typename... Args >
    tk::real compute( Args&&... args ) const {
      return std::visit( [&]( const auto& m )-> tk::real {
          if constexpr( std::is_same_v< Fn, density > )
            return m.density( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, pressure > )
            return m.pressure( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, pressure_coldcompr > )
            return m.pressure_coldcompr( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, soundspeed > )
            return m.soundspeed( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, shearspeed > )
            return m.shearspeed( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, totalenergy > )
            return m.totalenergy( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, temperature > )
            return m.temperature( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, min_eff_pressure > )
            return m.min_eff_pressure( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, refDensity > )
            return m.refDensity( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, refPressure > )
            return m.refPressure( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, rho0 > )
            return m.rho0( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, gas_constant > )
            return m.gas_constant( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, internalenergy > )
            return m.internalenergy( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, cv > )
            return m.cv( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, cp > )
            return m.cp( std::forward< Args >( args )... );

          else if constexpr( std::is_same_v< Fn, viscCoeff > )
            return m.viscCoeff( std::forward< Args >( args )... );
        }, m_material );
    }

    //! Entry method tags for specific EOS classes to use with computeTensor()
    struct CauchyStress {};
    //! Call EOS function returning a tensor
    //! \tparam Fn Function tag identifying the function to call
    //! \tparam Args Types of arguments to pass to function
    //! \param[in] args Arguments to member function to be called
    //! \details This function issues a call to a member function of the
    //!   EOS vector and is thus equivalent to mat_blk[imat].Fn(...).
    template< typename Fn, typename... Args >
    std::array< std::array< tk::real, 3 >, 3 > computeTensor( Args&&... args )
    const {
      return std::visit( [&]( const auto& m )->
        std::array< std::array< tk::real, 3 >, 3 > {
          if constexpr( std::is_same_v< Fn, CauchyStress > )
            return m.CauchyStress( std::forward< Args >( args )... );

        }, m_material );
    }

    //! Entry method tags for specific EOS classes to use with set()
    struct setRho0 {};
    //! Call EOS function
    //! \tparam Fn Function tag identifying the function to call
    //! \tparam Args Types of arguments to pass to function
    //! \param[in] args Arguments to member function to be called
    //! \details This function issues a call to a member function of the
    //!   EOS vector and is thus equivalent to mat_blk[imat].Fn(...).
    template< typename Fn, typename... Args >
    void set( Args&&... args ) {
      std::visit( [&]( auto& m )-> void {
          if constexpr( std::is_same_v< Fn, setRho0 > )
            m.setRho0( std::forward< Args >( args )... );
        }, m_material );
    }

};

} // inciter::

#endif // EOS_h
