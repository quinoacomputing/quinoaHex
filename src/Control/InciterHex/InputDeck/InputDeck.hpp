// *****************************************************************************
/*!
  \file      src/Control/InciterHex/InputDeck/InputDeck.hpp
  \copyright 2012-2015 J. Bakosi,
             2016-2018 Los Alamos National Security, LLC.,
             2019-2021 Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Inciter's new input deck definition
  \details   This file defines the heterogeneous struct that is used for storing
     the data from user input during the control file parsing of the
     computational shock hydrodynamics tool, Inciter.
*/
// *****************************************************************************
#ifndef InputDeck_h
#define InputDeck_h

#include <getopt.h>
#include <set>
#include <limits>
#include "NoWarning/set.hpp"
#include "Types.hpp"
#include "TaggedTuple.hpp"
#include "InciterHex/CmdLine/CmdLine.hpp"
#include "InciterHex/Options/PDE.hpp"
#include "InciterHex/Options/Problem.hpp"
#include "InciterHex/Options/Scheme.hpp"
#include "InciterHex/Options/Limiter.hpp"
#include "InciterHex/Options/Flux.hpp"
#include "InciterHex/Options/Initiate.hpp"
#include "InciterHex/Options/AMRInitial.hpp"
#include "InciterHex/Options/AMRError.hpp"
#include "InciterHex/Options/Material.hpp"
#include "Options/TxtFloatFormat.hpp"
#include "Options/Error.hpp"
#include "Options/UserTable.hpp"

namespace inciter {

namespace ctr {

using ncomp_t = std::size_t;

using bclist = tk::TaggedTuple< brigand::list<
  tag::dirichlet,        std::vector< std::size_t >,
  tag::symmetry,         std::vector< std::size_t >,
  tag::outlet,           std::vector< std::size_t >,
  tag::farfield,         std::vector< std::size_t >,
  tag::extrapolate,      std::vector< std::size_t >,
  tag::noslipwall,       std::vector< std::size_t >,
  tag::slipwall,         std::vector< std::size_t >,
  tag::isothermal_wall,  std::vector< std::size_t >
> >;

// MultiMat
using multimatList = tk::TaggedTuple< brigand::list<
  tag::physics,          PhysicsType,
  tag::nmat,             std::size_t,
  tag::min_volumefrac,   tk::real,
  tag::prelax,           uint64_t,
  tag::prelax_timescale, tk::real,
  tag::intsharp,         int,
  tag::intsharp_param,   tk::real,
  tag::dt_sos_massavg,   int,
  tag::problem,          ProblemType,
  tag::viscous,          bool
> >;

// MultiSpecies
using multispeciesList = tk::TaggedTuple< brigand::list<
  tag::physics,          PhysicsType,
  tag::nspec,            std::size_t,
  tag::problem,          ProblemType,
  tag::viscous,          bool,
  tag::Sutherland,       bool
> >;

// Material/EOS object
using materialList = tk::TaggedTuple< brigand::list<
  tag::eos,                MaterialType,
  tag::id,                 std::vector< uint64_t >,
  tag::gamma,              std::vector< tk::real >,
  tag::pstiff,             std::vector< tk::real >,
  tag::w_gru,              std::vector< tk::real >,
  tag::A_jwl,              std::vector< tk::real >,
  tag::B_jwl,              std::vector< tk::real >,
  tag::C_jwl,              std::vector< tk::real >,
  tag::R1_jwl,             std::vector< tk::real >,
  tag::R2_jwl,             std::vector< tk::real >,
  tag::rho0_jwl,           std::vector< tk::real >,
  tag::de_jwl,             std::vector< tk::real >,
  tag::rhor_jwl,           std::vector< tk::real >,
  tag::Tr_jwl,             std::vector< tk::real >,
  tag::Pr_jwl,             std::vector< tk::real >,
  tag::mu,                 std::vector< tk::real >,
  tag::yield_stress,       std::vector< tk::real >,
  tag::alpha,              std::vector< tk::real >,
  tag::K0,                 std::vector< tk::real >,
  tag::c0,                 std::vector< tk::real >,
  tag::s1,                 std::vector< tk::real >,
  tag::cv,                 std::vector< tk::real >,
  tag::k,                  std::vector< tk::real >,
  tag::plasticity_reltime, std::vector< tk::real >,
  tag::temp_ref,  std::vector< tk::real >,
  tag::mu_ref,    std::vector< tk::real >,
  tag::C,         std::vector< tk::real >
> >;

// Species/EOS object
using speciesList = tk::TaggedTuple< brigand::list<
  tag::id,        std::vector< uint64_t >,
  tag::gamma,     std::vector< tk::real >,
  tag::cv,        std::vector< tk::real >,
  tag::pstiff,    std::vector< tk::real >,
  tag::R,         std::vector< tk::real >,
  tag::cp_coeff,  std::vector< std::vector< std::vector< tk::real > > >,
  tag::t_range,   std::vector< std::vector< tk::real > >,
  tag::dH_ref,    std::vector< tk::real >,
  tag::mu,        std::vector< tk::real >,
  tag::spec_name, std::vector< std::string >,
  tag::temp_ref,  std::vector< tk::real >,
  tag::mu_ref,    std::vector< tk::real >,
  tag::C,         std::vector< tk::real >
> >;

// Boundary conditions block
using bcList = tk::TaggedTuple< brigand::list<
  tag::mesh,             std::vector< std::size_t >,
  tag::dirichlet,        std::vector< std::size_t >,
  tag::symmetry,         std::vector< std::size_t >,
  tag::outlet,           std::vector< std::size_t >,
  tag::farfield,         std::vector< std::size_t >,
  tag::extrapolate,      std::vector< std::size_t >,
  tag::noslipwall,       std::vector< std::size_t >,
  tag::slipwall,         std::vector< std::size_t >,
  tag::isothermal_wall,  std::vector< std::size_t >,
  tag::velocity,         std::vector< tk::real >,
  tag::pressure,         tk::real,
  tag::density,          tk::real,
  tag::temperature,      tk::real,
  tag::wall_temperature, tk::real,
  tag::mass_fractions,   std::vector< tk::real >,
  tag::materialid,       std::size_t,
  tag::inlet,            std::vector<
    tk::TaggedTuple< brigand::list<
      tag::sideset,      std::vector< uint64_t >,
      tag::velocity,     std::vector< tk::real >,
      tag::pressure,     tk::real,
      tag::temperature,  tk::real,
      tag::materialid,   std::size_t
    > >
  >,
  tag::timedep,     std::vector<
    tk::TaggedTuple< brigand::list<
      tag::sideset,    std::vector< uint64_t >,
      tag::fn,         std::vector< tk::real >
    > >
  >,
  tag::back_pressure, tk::TaggedTuple< brigand::list<
    tag::sideset,  std::vector< std::size_t >,
    tag::pressure, tk::real
  > >,
  tag::bc_xlo, std::string,
  tag::bc_xhi, std::string,
  tag::bc_ylo, std::string,
  tag::bc_yhi, std::string,
  tag::bc_zlo, std::string,
  tag::bc_zhi, std::string
> >;

// IC box
using boxList = tk::TaggedTuple< brigand::list<
  tag::materialid,     std::size_t,
  tag::volume,         tk::real,
  tag::mass,           tk::real,
  tag::density,        tk::real,
  tag::velocity,       std::vector< tk::real >,
  tag::pressure,       tk::real,
  tag::energy,         tk::real,
  tag::energy_content, tk::real,
  tag::temperature,    tk::real,
  tag::mass_fractions, std::vector< tk::real >,
  tag::xmin,           tk::real,
  tag::xmax,           tk::real,
  tag::ymin,           tk::real,
  tag::ymax,           tk::real,
  tag::zmin,           tk::real,
  tag::zmax,           tk::real,
  tag::orientation,    std::vector< tk::real >,
  tag::initiate,       inciter::ctr::InitiateType,
  tag::point,          std::vector< tk::real >,
  tag::init_time,      tk::real,
  tag::front_width,    tk::real,
  tag::front_speed,    tk::real
> >;

// IC meshblock
using meshblockList = tk::TaggedTuple< brigand::list<
  tag::blockid,        std::uint64_t,
  tag::materialid,     std::size_t,
  tag::volume,         tk::real,
  tag::mass,           tk::real,
  tag::density,        tk::real,
  tag::velocity,       std::vector< tk::real >,
  tag::pressure,       tk::real,
  tag::energy,         tk::real,
  tag::energy_content, tk::real,
  tag::temperature,    tk::real,
  tag::mass_fractions, std::vector< tk::real >,
  tag::initiate,       inciter::ctr::InitiateType,
  tag::point,          std::vector< tk::real >,
  tag::init_time,      tk::real,
  tag::front_width,    tk::real,
  tag::front_speed,    tk::real
> >;

// Initial conditions (ic) block
using icList = tk::TaggedTuple< brigand::list<
  tag::materialid,     std::size_t,
  tag::pressure,       tk::real,
  tag::temperature,    tk::real,
  tag::mass_fractions, std::vector< tk::real >,
  tag::density,        tk::real,
  tag::energy,         tk::real,
  tag::velocity,       std::vector< tk::real >,
  tag::box,            std::vector< boxList >,
  tag::meshblock,      std::vector< meshblockList >
> >;

// Overset mesh block
using meshList = tk::TaggedTuple< brigand::list<
  tag::filename,          std::string,
  tag::location,          std::vector< tk::real >,
  tag::orientation,       std::vector< tk::real >,
  tag::mass,              tk::real,
  tag::moment_of_inertia, std::vector< std::vector< tk::real > >,
  tag::center_of_mass,    std::vector< tk::real >,
  tag::body_force,        std::vector< tk::real >,
  tag::extents,           std::vector< tk::real >,
  tag::ncells,            std::vector< uint64_t >
> >;

// Field output block
using fieldOutputList = tk::TaggedTuple< brigand::list<
  tag::interval, uint32_t,
  tag::time_interval, tk::real,
  tag::time_range,    std::vector< tk::real >,
  tag::refined,       bool,
  tag::sideset,       std::vector< uint64_t >,
  tag::elemvar,       std::vector< std::string >,  // only for error checking
  tag::nodevar,       std::vector< std::string >   // only for error checking
> >;

// Diagnostics block
using diagnosticsList = tk::TaggedTuple< brigand::list<
  tag::interval, uint32_t,
  tag::error,         tk::ctr::ErrorType,
  tag::format,        tk::ctr::TxtFloatFormatType,
  tag::precision,     std::streamsize
> >;

// History output block
using historyOutputList = tk::TaggedTuple< brigand::list<
  tag::interval, uint32_t,
  tag::time_interval, tk::real,
  tag::time_range,    std::vector< tk::real >,
  tag::format,        tk::ctr::TxtFloatFormatType,
  tag::precision,     std::streamsize,
  tag::point,         std::vector<
    tk::TaggedTuple< brigand::list<
      tag::id,    std::string,
      tag::coord, std::vector< tk::real >
    > >
  >
> >;

using ConfigMembers = brigand::list<

  tag::title, std::string,

  // time stepping options
  tag::nstep,            uint64_t,
  tag::term,             tk::real,
  tag::t0,               tk::real,
  tag::dt,               tk::real,
  tag::cfl,              tk::real,
  tag::cfl_ramping,      bool,
  tag::cfl_ramping_steps,uint32_t,
  tag::ttyi,             uint32_t,
  tag::imex_runge_kutta, uint32_t,
  tag::imex_maxiter,     uint32_t,
  tag::imex_reltol,      tk::real,
  tag::imex_abstol,      tk::real,
  tag::operator_split_plasticity, uint32_t,

  // steady-state solver options
  tag::implicit_timestepping, bool,
  tag::steady_state,          bool,
  tag::residual,              tk::real,
  tag::rescomp,               uint32_t,

  // discretization scheme choices
  tag::scheme,      SchemeType,
  tag::ndof,        std::size_t,
  tag::rdof,        std::size_t,
  tag::flux,        FluxType,
  tag::lowspeed_kp, tk::real,
  tag::lowspeed_ku, tk::real,

  // limiter options
  tag::limiter,              LimiterType,
  tag::cweight,              tk::real,
  tag::shock_detector_coeff, tk::real,
  tag::accuracy_test,        bool,
  tag::limsol_projection,    bool,

  // PDE options
  tag::ncomp,        std::size_t,
  tag::pde,          PDEType,
  tag::multimat,     multimatList,
  tag::multispecies, multispeciesList,

  // Dependent variable name
  tag::depvar, std::vector< char >,

  tag::sys, std::map< std::size_t, std::size_t >,

  tag::material, std::vector< materialList >,

  tag::species, std::vector< speciesList >,

  tag::matidxmap, tk::TaggedTuple< brigand::list<
    tag::eosidx, std::vector< std::size_t >,
    tag::matidx, std::vector< std::size_t >,
    tag::solidx, std::vector< std::size_t >
  > >,

  // Conditions
  tag::bc, std::vector< bcList >,
  tag::ic, icList,
  tag::mesh, std::vector< meshList >,

  // Rigid-body motion solver
  tag::rigid_body_motion, tk::TaggedTuple< brigand::list<
    tag::rigid_body_movt, bool,
    tag::rigid_body_dof,  std::size_t,
    tag::symmetry_plane,  std::vector< tk::real >
  > >,

  // AMR block
  // ---------------------------------------------------------------------------
  tag::amr, tk::TaggedTuple< brigand::list<
    tag::amr,           bool,
    tag::t0ref,         bool,
    tag::dtref,         bool,
    tag::dtref_uniform, bool,
    tag::dtfreq,        std::size_t,
    tag::maxlevels,     std::size_t,
    tag::initial,       std::vector< AMRInitialType >,
    tag::edgelist,      std::vector< std::size_t >,
    tag::coords,        tk::TaggedTuple< brigand::list<
      tag::xminus, tk::real,
      tag::xplus,  tk::real,
      tag::yminus, tk::real,
      tag::yplus,  tk::real,
      tag::zminus, tk::real,
      tag::zplus,  tk::real
    > >,
    tag::error,         AMRErrorType,
    tag::refvar,        std::vector< char >,
    tag::tol_refine,    tk::real,
    tag::tol_derefine,  tk::real
  > >,

  // Output options
  tag::field_output,   fieldOutputList,
  tag::diagnostics,    diagnosticsList,
  tag::history_output, historyOutputList
>;

// Class storing the Config params
class InputDeck : public tk::TaggedTuple< ConfigMembers > {

  public:
    //! Set of tags to ignore when printing this InputDeck
    using ignore = brigand::set<>;

    //! \brief Constructor: set defaults
    //! \param[in,out] ctrinfo Help on control file keywords is filled here if
    //!   given, for inciterhex's --helpctr command-line argument
    //! \details Anything not set here is initialized by the compiler using the
    //!   default constructor for the corresponding type.
    explicit InputDeck( tk::ctr::HelpFactory* ctrinfo = nullptr ) {
      // Default time stepping params
      get< tag::dt >() = 0.0;
      get< tag::cfl >() = 0.0;
      get< tag::cfl_ramping >() = false;
      // Default AMR settings
      auto rmax =
        std::numeric_limits< tk::real >::max() / 100;
      get< tag::amr, tag::coords, tag::xminus >() = rmax;
      get< tag::amr, tag::coords, tag::xplus >() = -rmax;
      get< tag::amr, tag::coords, tag::yminus >() = rmax;
      get< tag::amr, tag::coords, tag::yplus >() = -rmax;
      get< tag::amr, tag::coords, tag::zminus >() = rmax;
      get< tag::amr, tag::coords, tag::zplus >() = -rmax;

      // -----------------------------------------------------------------------
      /*
                                  Keyword vector
         The following code generates a vector of keywords, for the sole purpose
         of documentation and user-help (accessible via the --helpctr and
         --helpkw cmdline arguments. If entries for a keyword are not added to
         this vector, help will not be output for it. The entries follow the
         function signature of the tk::entry_t constructor (defined in
         Base/Types.hpp).
      */
      // -----------------------------------------------------------------------
      std::set< tk::entry_t > keywords;

      keywords.insert({"inciter",
        "Start configuration block for inciter",
        R"(This keyword is used to select inciter. Inciter, is a continuum-realm
        shock hydrodynamics tool, solving a system of PDEs. The entire control
        file must be enclosed within the inciter block)", "block-title"});

      keywords.insert({"title", "Title", R"(The title may be specified in
        the input file. It is optional.)", "string"});

      // -----------------------------------------------------------------------
      // time stepping options
      // -----------------------------------------------------------------------

      keywords.insert({"nstep", "Set number of time steps to take",
        R"(This keyword is used to specify the number of time steps to take in a
        simulation. The number of time steps are used in conjunction with the
        maximmum time specified by keyword 'term': the simulation stops whichever
        is reached first. Both 'nstep' and 'term' can be left unspecified, in
        which case their default values are used. See also 'term'.)", "uint"});

      keywords.insert({"term", "Set maximum physical time to simulate",
        R"(This keyword is used to specify the termination time in a simulation.
        The termination time and number of time steps, specified by 'nstep', are
        used in conjunction to determine when to stop a simulation: whichever is
        reached first. Both 'nstep' and 'term' can be left unspecified, in which
        case their default values are used. See also 'nstep'.)", "real"});

      keywords.insert({"t0", "Set starting non-dimensional time",
        R"(This keyword is used to specify the starting time in a simulation.)",
        "real"});

      keywords.insert({"dt", "Select constant time step size",
        R"(This keyword is used to specify the time step size that used as a
        constant during simulation. Setting 'cfl' and 'dt' are mutually
        exclusive. If both 'cfl' and 'dt' are set, 'dt' wins.)", "real"});

      keywords.insert({"cfl",
      "Set the Courant-Friedrichs-Lewy (CFL) coefficient",
      R"(This keyword is used to specify the CFL coefficient for
      variable-time-step-size simulations. Setting 'cfl' and 'dt' are mutually
      exclusive. If both 'cfl' and 'dt' are set, 'dt' wins.)", "real"});

      keywords.insert({"cfl_ramping",
      "Determines whether a ramping coefficient is applied to the CFL coefficient.",
      R"(This keyword is used to specify a boolean that determines
      whether a ramping coefficient is applied to the CFL coefficient.
      If true, the CFL would be scaled down by 1/'cfl_ramping_steps' at the
      first step, and linearly increased to the full CFL value.)", "bool"});

      keywords.insert({"cfl_ramping_steps",
      "Specify the number of steps the CFL coefficient is ramped over.",
      R"(This keyword is used to specify the number of steps over which the
      the CFL coefficient ramping is active. Only used if 'cfl_ramping' is set
      to true. Default value is 100.)", "uint"});

      keywords.insert({"ttyi", "Set screen output interval",
        R"(This keyword is used to specify the interval in time steps for screen
        output during a simulation.)", "uint"});

      keywords.insert({"implicit_timestepping",
        "Toggle use of an implicit time-stepping scheme",
        R"(This keywords is used to trigger implicit time integration BDF1
        (backward Euler) for the DG/DGP1/DGP2/PDG spatial discretizations. This
        will activate the implicit BDF1 scheme which replaces the explicit RK3
        that is usually used. This requires PDE-specific implementation of the
        Jacobian matrix. Jacobian implementation is complete only for
        PDEType::MULTISPECIES, i.e. implicit_timestepping can only be used for
        multispecies currently.)", "bool"});

      keywords.insert({"imex_runge_kutta",
        "Toggle use of IMplicit-EXplicit Runge-Kutta scheme",
        R"(This keywords is used to turn IMEX integrator on/off for solid materials
        in a multimat run. Plastic terms are integrated implicitly in time. This
        flag will activate an Implicit-Explicit Runge-Kutta scheme to replace the
        explicit one that is usually used. Scheme taken from Cavaglieri, D., &
        Bewley, T. (2015). Low-storage implicit/explicit Runge–Kutta schemes for
        the simulation of stiff high-dimensional ODE systems. Journal of
        Computational Physics, 286, 172-193.)", "uint 0/1"});

      keywords.insert({"imex_maxiter",
        "Set maximum number of iterations for non-linear solver with IMEX-RK scheme",
        R"(This keywords is used to specify the maximum number of iterations that
        the non-linear solver uses to obtain the implicit unknowns within the
        Implicit-Explicit Runge-Kutta scheme.)", "uint"});

      keywords.insert({"imex_reltol",
        "Set relative tolerance for non-linear solver with IMEX-RK scheme",
        R"(This keywords is used to specify the relative tolerance that
        the non-linear solver uses to obtain the implicit unknowns within the
        Implicit-Explicit Runge-Kutta scheme.)", "real"});

      keywords.insert({"imex_abstol",
        "Set absolute tolerance for non-linear solver with IMEX-RK scheme",
        R"(This keywords is used to specify the absolute tolerance that
        the non-linear solver uses to obtain the implicit unknowns within the
        Implicit-Explicit Runge-Kutta scheme.)", "real"});

      keywords.insert({"operator_split_plasticity",
        "Toggle use of operator-split plasticity around explicit SSP-RK3",
        R"(This keyword toggles a Lie operator-split treatment of the
        stiff plasticity source for solid materials in multimat, as an SSP
        alternative to imex_runge_kutta. The explicit SSP-RK3 scheme
        advances all equations over the full time step, then the plastic terms
        are relaxed once per step by a per-element backward-Euler solve. The
        non-linear solver reuses imex_maxiter/imex_reltol/imex_abstol. Mutually
        exclusive with imex_runge_kutta and implicit_timestepping.)",
        "uint 0/1"});

      // -----------------------------------------------------------------------
      // steady-state solver options
      // -----------------------------------------------------------------------

      keywords.insert({"steady_state", "March to steady state",
        R"(This keyword is used indicate that local time stepping should be used
        to march towards a stationary solution.)", "bool"});

      keywords.insert({"residual",
        "Set the convergence criterion for the residual to reach",
        R"(This keyword is used to specify a convergence criterion for the local
        time stepping marching to steady state, below which the simulation is
        considered converged.)", "real"});

      keywords.insert({"rescomp",
        "Equation system component index for convergence",
        R"(This keyword is used to specify a single integer that is used to denote
        the equation component index in the complete system of equations
        configured, to use for the convergence criterion for local
        time stepping marching towards steady state.)", "uint"});

      keywords.insert({"scheme", "Select discretization scheme",
        R"(This keyword is used to select a spatial discretization scheme,
        necessarily connected to the temporal discretization scheme. See
        Control/InciterHex/Options/Scheme.hpp for valid options.)", "string"});

      keywords.insert({"alecg",
        "Select continuous Galerkin with ALE + Runge-Kutta",
        R"(This keyword is used to select the continuous Galerkin finite element
        scheme in the arbitrary Lagrangian-Eulerian (ALE) reference frame combined
        with Runge-Kutta (RK) time stepping.
        See Control/InciterHex/Options/Scheme.hpp for other valid options.)"});

      keywords.insert({"oversetfe",
        "Select continuous Galerkin finite element with overset meshes + "
        "Runge-Kutta",
        R"(This keyword is used to select the continuous Galerkin finite element
        scheme with Runge-Kutta (RK) time stepping, combined with overset grids.
        See Control/InciterHex/Options/Scheme.hpp for other valid options.)"});

      keywords.insert({"dgp0",
        "Select 1st-order discontinuous Galerkin discretization + Runge-Kutta",
        R"(This keyword is used to select the first-order accurate discontinuous
        Galerkin, DG(P0), spatial discretiztaion used in Inciter. As this is first
        order accurate, it is intended for testing and debugging purposes only.
        Selecting this spatial discretization also selects the Runge-Kutta scheme
        for time discretization. See Control/InciterHex/Options/Scheme.hpp for other
        valid options.)"});

      keywords.insert({"p0p1",
        "Select 2nd-order finite volume discretization + Runge-Kutta",
        R"(This keyword is used to select the second-order accurate finite volume,
        P0P1, spatial discretiztaion used in Inciter. This method uses a
        least-squares procedure to reconstruct the second-order solution from the
        first-order one. Selecting this spatial discretization also selects the
        Runge-Kutta scheme for time discretization.
        See Control/InciterHex/Options/Scheme.hpp for other valid options.)"});

      keywords.insert({"dgp1",
        "Select 2nd-order discontinuous Galerkin discretization + Runge-Kutta",
        R"(This keyword is used to select the second-order accurate discontinuous
        Galerkin, DG(P1), spatial discretiztaion used in Inciter. Selecting this
        spatial discretization also selects the Runge-Kutta scheme for time
        discretization. See Control/InciterHex/Options/Scheme.hpp for other
        valid options.)"});

      keywords.insert({"dgp2",
        "Select 3nd-order discontinuous Galerkin discretization + Runge-Kutta",
        R"(This keyword is used to select the third-order accurate discontinuous
        Galerkin, DG(P2), spatial discretiztaion used in Inciter. Selecting this
        spatial discretization also selects the Runge-Kutta scheme for time
        discretization. See Control/InciterHex/Options/Scheme.hpp for other
        valid options.)"});

      keywords.insert({"pdg",
        "Select p-adaptive discontinuous Galerkin discretization + Runge-Kutta",
        R"(This keyword is used to select the polynomial adaptive discontinuous
        Galerkin spatial discretizaion used in Inciter. Selecting this spatial
        discretization also selects the Runge-Kutta scheme for time
        discretization. See Control/InciterHex/Options/Scheme.hpp for other valid
        options.)"});

      keywords.insert({"fv",
        "Select 2nd-order finite volume discretization + Runge-Kutta",
        R"(This keyword is used to select the second-order accurate finite volume,
        P0P1, spatial discretiztaion used in Inciter. This method uses a
        least-squares procedure to reconstruct the second-order solution from the
        first-order one. See Control/InciterHex/Options/Scheme.hpp for other valid
        options.)"});

      keywords.insert({"ndof", "Number of evolved solution DOFs",
        R"(The number of solution DOFs that are evolved.)", "uint"});

      keywords.insert({"rdof", "Total number of solution DOFs",
        R"(The total number of solution DOFs, including the reconstructed and the
        evolved ones.)", "uint"});

      // -----------------------------------------------------------------------
      // limiter options
      // -----------------------------------------------------------------------

      keywords.insert({"limiter", "Select limiter function",
        R"(This keyword is used to select a limiter function, used for
        discontinuous Galerkin (DG) spatial discretization used in inciter. See
        Control/InciterHex/Options/Limiter.hpp for valid options.)", "string"});

      keywords.insert({"nolimiter", "No limiter used",
        R"(This keyword is used for discontinuous Galerkin (DG) spatial
        discretization without any limiter in inciter. See
        Control/InciterHex/Options/Limiter.hpp for other valid options.)"});

      keywords.insert({"wenop1",
        "Select the Weighted Essentially Non-Oscillatory (WENO) limiter for DGP1",
        R"(This keyword is used to select the Weighted Essentially Non-Oscillatory
        limiter used for discontinuous Galerkin (DG) P1 spatial discretization
        used in inciter. See Control/InciterHex/Options/Limiter.hpp for other valid
        options.)"});

      keywords.insert({"cweight",
        "Set value for central linear weight used by WENO, cweight",
        R"(This keyword is used to set the central linear weight used for the
        central stencil in the Weighted Essentially Non-Oscillatory (WENO) limiter
        for discontinuous Galerkin (DG) methods.)", "real"});

      keywords.insert({"superbeep1",
        "Select the Superbee limiter for DGP1",
        R"(This keyword is used to select the Superbee limiter used for
        discontinuous Galerkin (DG) P1 spatial discretization used in inciter.
        See Control/InciterHex/Options/Limiter.hpp for other valid options.)"});

      keywords.insert({"shock_detector_coeff",
        "Configure the coefficient used in shock indicator",
        R"(This keyword can be used to configure the coefficient used in the
        threshold calculation for the shock indicator.)", "real"});

      keywords.insert({"vertexbasedp1",
        "Select the vertex-based limiter for DGP1",
        R"(This keyword is used to select the vertex-based limiter used for
        discontinuous Galerkin (DG) P1 spatial discretization used in inciter.
        Ref. Kuzmin, D. (2010). A vertex-based hierarchical slope limiter for
        p-adaptive discontinuous Galerkin methods. Journal of computational and
        applied mathematics, 233(12), 3077-3085.
        See Control/InciterHex/Options/Limiter.hpp for other valid options.)"});

      keywords.insert({"accuracy_test", "Toggle accuracy test setup",
        R"(This keyword is used to specify if the current setup is for an
        order-of-accuracy testing, used for discontinuous Galerkin (DG) spatial
        discretization in inciter. This deactivates certain robustness corrections
        which might impact order-of-accuracy. Only intended for simple test
        problems and not for real problems.)", "bool"});

      keywords.insert({"limsol_projection",
        "Toggle limited solution projection",
        R"(This keyword is used to specify limited solution projection.
        This is used for discontinuous Galerkin (DG) spatial discretization in
        inciter, for multi-material hydrodynamics. This uses a projection to
        obtain bulk momentum and material energies from the limited primitive
        quantities. This step is essential to obtain closure-law obeying limited
        quantities. See Pandare et al. (2023). On the Design of Stable,
        Consistent, and Conservative High-Order Methods for Multi-Material
        Hydrodynamics. J Comp Phys (490).)", "bool"});

      // -----------------------------------------------------------------------
      // flux options
      // -----------------------------------------------------------------------

      keywords.insert({"flux", "Select flux function",
        R"(This keyword is used to select a flux function, used for
        discontinuous Galerkin (DG) spatial discretization used in inciter. See
        Control/InciterHex/Options/Flux.hpp for valid options.)", "string"});

      keywords.insert({"laxfriedrichs",
        "Select Lax-Friedrichs flux function",
        R"(This keyword is used to select the Lax-Friedrichs flux function used
        for discontinuous Galerkin (DG) spatial discretization used in inciter.
        See Control/InciterHex/Options/Flux.hpp for other valid options.)"});

      keywords.insert({"hllc",
        "Select the Harten-Lax-van Leer-Contact (HLLC) flux function",
        R"(This keyword is used to select the Harten-Lax-van Leer-Contact flux
        function used for discontinuous Galerkin (DG) spatial discretization
        used in inciter. See Control/InciterHex/Options/Flux.hpp for other valid
        options.)"});

      keywords.insert({"upwind", "Select the upwind flux function",
        R"(This keyword is used to select the upwind flux
        function used for discontinuous Galerkin (DG) spatial discretization
        used in inciter. It is only usable for scalar transport.
        See Control/InciterHex/Options/Flux.hpp for other valid options.)"});

      keywords.insert({"ausm",
        "Select the Advection Upstream Splitting Method (AUSM) flux function",
        R"(This keyword is used to select the AUSM flux
        function used for discontinuous Galerkin (DG) spatial discretization
        used in inciter. It is only set up for for multi-material hydro, and
        not selectable for anything else.)"});

      keywords.insert({"ldfss",
        "Select the Low Diffusion Flux Splitting Scheme (LDFSS)",
        R"(This keyword is used to select the LDFSS flux
        function used for discontinuous Galerkin (DG) spatial discretization
        used in inciter. It is only set up for for multi-species PDEs, and
        not selectable for anything else.)"});

      keywords.insert({"lowspeed_kp",
        "Select the low-speed coefficient K_p in the AUSM+up flux function",
        R"(This keyword is used to select the low-speed coefficient K_p in the
        AUSM+up flux function used for the DG or FV spatial discretization for
        multi-material hydro, and not used for anything else. The default
        value is 0, and recommended value for low speed flows (Mach < 0.1) is
        1.)"});

      keywords.insert({"lowspeed_ku",
        "Select the low-speed coefficient K_u in the AUSM+up flux function",
        R"(This keyword is used to select the low-speed coefficient K_u in the
        AUSM+up flux function used for the DG or FV spatial discretization for
        multi-material hydro, and not used for anything else. The default
        value is 1, and recommended value for low speed flows (Mach < 0.1) is
        1.)"});

      keywords.insert({"hll",
        "Select the Harten-Lax-vanLeer (HLL) flux function",
        R"(This keyword is used to select the HLL flux
        function used for discontinuous Galerkin (DG) spatial discretization
        used in inciter. It is only set up for for multi-material hydro, and
        not selectable for anything else.)"});

      keywords.insert({"hlld",
        "Select the Harten-Lax-vanLeer-Discontinuities (HLLD) flux function",
        R"(This keyword is used to select the HLLD flux
        function used for discontinuous Galerkin (DG) spatial discretization
        used in inciter. It is only set up for for multi-material runs. This
        flux is designed to handle normal and shear waves within solid
        materials)"});

      // -----------------------------------------------------------------------
      // PDE keywords
      // -----------------------------------------------------------------------

      keywords.insert({"problem",
        "Specify problem configuration for partial differential equation solver",
        R"(This keyword is used to specify the problem configuration for the
        partial differential equation solver.)", "string"});

      keywords.insert({"ncomp",
        "Set number of scalar components for a system of transport equations",
        R"(This keyword is used to specify the number of scalar
        components of transport (linear advection) equations.)", "uint"});

      keywords.insert({"multimat",
        "Start configuration block for the compressible multi-material equations",
        R"(This keyword is used to introduce the multimat block,
        used to specify the configuration for a system of partial differential
        equations, governing compressible multi-material hydrodynamics assuming
        velocity equilibrium (single velocity).)", "block-title"});

      keywords.insert({"multispecies",
        "Start configuration block for the compressible multi-species equations",
        R"(This keyword is used to introduce the multispecies block,
        used to specify the configuration for a system of partial differential
        equations, governing compressible multi-species fluid dynamics.)",
        "block-title"});

      keywords.insert({"nmat",
        "Set number of materials for the multi-material system",
        R"(This keyword is used to specify the number of materials for
        multi-material flow, see also the keyword 'multimat'.)", "uint"});

      keywords.insert({"min_volumefrac",
        "Minimum volume fraction of a material in a cell",
        R"(This keyword is used to specify the minimum volume fraction that a
        material can occupy in a computational element. The default value is
        1.0e-12. It is used only for multimat, and has no effect for the other
        PDE types.)", "real"});

      keywords.insert({"nspec",
        "Set number of species for the multi-species system",
        R"(This keyword is used to specify the number of species for
        multi-species flow, see also the keyword 'multispecies'.)", "uint"});

      keywords.insert({"prelax",
        "Toggle multi-material finite pressure relaxation",
        R"(This keyword is used to turn finite pressure relaxation between
        multiple materials on/off. It is used only for the multi-material solver,
        and has no effect when used for the other PDE types.)", "uint 0/1"});

      keywords.insert({"prelax_timescale",
        "Time-scale for multi-material finite pressure relaxation",
        R"(This keyword is used to specify the time-scale at which finite pressure
        relaxation between multiple materials occurs. The default value of 0.25
        corresponds to a relaxation time that is 4 times the time required for a
        sound wave to pass through a computational element. It is used only for
        multimat, and has no effect for the other PDE types.)", "real"});

      keywords.insert({"intsharp",
        "Toggle multi-material interface sharpening",
        R"(This keyword is used to turn interface sharpening on/off. It uses the
        multi-material THINC interface reconstruction.
        Ref. Pandare A. K., Waltz J., & Bakosi J. (2021) Multi-Material
        Hydrodynamics with Algebraic Sharp Interface Capturing. Computers &
        Fluids, doi: https://doi.org/10.1016/j.compfluid.2020.104804. It is used
        for the multi-material and the transport solver, and has no effect when
        used for the other PDE types.)", "uint 0/1"});

      keywords.insert({"intsharp_param",
        "Parameter for multi-material interface sharpening",
        R"(This keyword is used to specify the parameter for the interface
        sharpening. This parameter affects how many cells the material interfaces
        span, after the use of sharpening. It is used for multimat and transport,
        and has no effect for the other PDE types.)", "real" });

      keywords.insert({"dt_sos_massavg",
        "Toggle method for calculating speed of sound used for time step in a cell",
        R"(This keyword is used to specify the method to calculate the speed of
        sound in a cell used for the time step. If set to 1, the speed of sound
        will be calculated using the mass average, rather than the maximum value
        across materials. It is used for multimat, and has no effect for the
        other PDE types.)", "uint 0/1" });

      // Dependent variable name
      keywords.insert({"depvar",
        "Select dependent variable name for PDE.",
        R"(Select dependent variable name for PDE.)", "string"});

      // -----------------------------------------------------------------------
      // physics choices
      // -----------------------------------------------------------------------

      keywords.insert({"physics",
        "Specify the physics configuration for a system of PDEs",
        R"(This keyword is used to select the physics configuration for a
        particular PDE system. Valid options depend on the system of PDEs in
        which the keyword is used.)", "string"});

      keywords.insert({"advection",
        "Specify the advection physics",
        R"(This keyword is used to select the advection physics for the transport
        PDE system. Only usable for 'transport'.)"});

      keywords.insert({"advdiff",
        "Specify the advection + diffusion physics",
        R"(This keyword is used to select the advection + diffusion physics
        for transport PDEs. Only usable for 'transport'.)"});

      keywords.insert({"euler",
        "Specify the Euler (inviscid) compressible flow physics",
        R"(This keyword is used to select the Euler (inviscid) compressible
        flow physics configuration. Usable for 'compflow' and 'multimat')"});

      keywords.insert({"energy_pill",
        "Specify the energy pill physics",
        R"(This keyword is used to select an energy pill initialization as physics
        configuration for multiple material compressible flow. Parameters for the
        linearly traveling front are required to be specified when energy_pill is
        selected. See 'linear' for more details. Currently setup only for
        'multimat')"});

      // -----------------------------------------------------------------------
      // material/eos object
      // -----------------------------------------------------------------------

      keywords.insert({"material",
        "Start configuration block for material (eos) properties",
        R"(This keyword is used to introduce a material block, used to
        specify material properties.)", "vector block-title"});

      keywords.insert({"species",
        "Start configuration block for species (eos) properties",
        R"(This keyword is used to introduce a species block, used to
        specify species properties in the multi species solver.)",
        "vector block-title"});

      keywords.insert({"id", "ID",
        R"(This keyword is used to specify an ID, a positive integer. Usage is
        context specific, i.e. what block it is specified in. E.g. Inside the
        material block, it is used to specify a block consisting of IDs of
        materials of that EOS type)", "vector of uints"});

      keywords.insert({"eos", "Select equation of state (type)",
        R"(This keyword is used to select an equation of state for a material.)",
        "string"});

      keywords.insert({"gamma", "ratio of specific heats",
        R"(This keyword is used to specify the material property, ratio of
        specific heats.)", "vector of reals"});

      keywords.insert({"pstiff", "EoS stiffness parameter",
        R"(This keyword is used to specify the material property, stiffness
        parameter in the stiffened gas equation of state.)", "vector of reals"});

        keywords.insert({"w_gru", "Grueneisen coefficient",
        R"(This keyword is used to specify the material property, Gruneisen
        coefficient for the Jones-Wilkins-Lee equation of state, and the
        reference Gruneisen coefficient for the linear Mie-Gruneisen equation
        of state.)",
        "vector of reals"});

      keywords.insert({"A_jwl", "JWL EoS A parameter",
        R"(This keyword is used to specify the material property A (units: Pa)
        for the Jones-Wilkins-Lee equation of state.)", "vector of reals"});

      keywords.insert({"B_jwl", "JWL EoS B parameter",
        R"(This keyword is used to specify the material property B (units: Pa)
        for the Jones-Wilkins-Lee equation of state.)", "vector of reals"});

      keywords.insert({"C_jwl", "JWL EoS C parameter",
        R"(This keyword is used to specify the material property C (units: Pa)
        for the Jones-Wilkins-Lee equation of state.)", "vector of reals"});

      keywords.insert({"R1_jwl", "JWL EoS R1 parameter",
        R"(This keyword is used to specify the material property R1 for the
        Jones-Wilkins-Lee equation of state.)", "vector of reals"});

      keywords.insert({"R2_jwl", "JWL EoS R2 parameter",
        R"(This keyword is used to specify the material property R2 for the
        Jones-Wilkins-Lee equation of state.)", "vector of reals"});

      keywords.insert({"rho0_jwl", "JWL EoS rho0 parameter",
        R"(This keyword is used to specify the material property rho0, which is
        the density of initial state (units: kg/m3) for the Jones-Wilkins-Lee
        equation of state.)", "vector of reals"});

      keywords.insert({"de_jwl", "JWL EoS de parameter",
        R"(This keyword is used to specify the material property de, which is the
        heat of detonation for products; and for reactants, it is chosen such that
        the ambient internal energy (e0) is 0 (units: J/kg). Used for the
        Jones-Wilkins-Lee equation of state.)", "vector of reals"});

      keywords.insert({"rhor_jwl", "JWL EoS rhor parameter",
        R"(This keyword is used to specify the material property rhor, which is
        the density of reference state (units: kg/m3) for the Jones-Wilkins-Lee
        equation of state.)", "vector of reals"});

      keywords.insert({"Tr_jwl", "JWL EoS Tr parameter",
        R"(This keyword is used to specify the material property Tr, which is the
        temperature of reference state (units: K) for the Jones-Wilkins-Lee
        equation of state.)", "vector of reals"});

      keywords.insert({"Pr_jwl", "JWL EoS er parameter",
        R"(This keyword is used to specify the material property Pr, which is the
        pressure at the reference state (units: Pa) for the Jones-Wilkins-Lee
        equation of state. It is used to calculate the reference temperature for
        the EoS.)", "vector of reals"});

      keywords.insert({"mu", "shear modulus/dynamic viscosity",
        R"(This keyword is used to specify the material property, shear modulus
        for solids, or dynamic viscosity for fluids.)", "vector of reals"});

      keywords.insert({"yield_stress", "Yield stress of solid material",
        R"(This keyword is used to specify the material property yield stress,
        which indicates the stress (units: Pa) after which the material begins
        plastic flow.)", "vector of reals"});

      keywords.insert({"alpha", "alpha EOS parameter",
        R"(This keyword is used to specify the alpha parameter for
        Godunov-Romenski EOS for solids, and the density-dependence
        exponent for the Gruneisen coefficient in the linear Mie-Gruneisen
        equation of state.)", "vector of reals"});

      keywords.insert({"K0", "K0 parameter for Godunov-Romenski EOS",
        R"(This keyword is used to specify the K0 parameter for
        Godunov-Romenski EOS for solids.)", "vector of reals"});

      keywords.insert({"c0", "c0 parameter for Linear Mie-Gruneisen EOS",
        R"(This keyword is used to specify the c0 parameter in the linear
        Us-Up Hugoniot relation for the linear Mie-Gruneisen equation of
        state. Units: m/s)", "vector of reals"});

      keywords.insert({"s1", "s1 parameter for Linear Mie-Gruneisen EOS",
        R"(This keyword is used to specify the s1 slope parameter in the linear
        Us-Up Hugoniot relation for the linear Mie-Gruneisen equation of
        state.)", "vector of reals"});

      keywords.insert({"cv", "specific heat at constant volume",
        R"(This keyword is used to specify the material property, specific heat at
        constant volume.)", "vector of reals"});

      keywords.insert({"k", "heat conductivity",
        R"(This keyword is used to specify the material property, heat
        conductivity.)", "vector of reals"});

      keywords.insert({"plasticity_reltime", "Relaxation time for plasticity",
        R"(This keyword is used to specify the base relaxation time for a solid
        subject to perfect plasticity. See Ortega, A. López, et al. "Numerical
        simulation of elastic–plastic solid mechanics using an Eulerian stretch
        tensor approach and HLLD Riemann solver." Journal of Computational
        Physics 257 (2014): 414-441.)", "vector of reals"});

      keywords.insert({"R", "Specific gas constant",
        R"(This keyword is used to specify the species property, specific gas
        constant, in units J/kg.K.)", "vector of reals"});

      keywords.insert({"mu_ref", "Reference dynamic viscosity",
        R"(This keyword is used to specify the species reference viscosity at
        the reference temperature (temp_ref) for Sutherland's Law in units of 
        N.s/m^2)", "vector of reals"});

      keywords.insert({"temp_ref", "Reference temperature", 
        R"(This keyword is used to specify the species reference temperature 
        for Sutherland's Law in units of K)", "vector of reals"});

      keywords.insert({"C", "Sutherland constant",
        R"(This keyword is used to specify the species Sutherland constant, 
        which is an effective temperature in units of K)", "vector of reals"});

      keywords.insert({"Sutherland", "Sutherland's Law boolean",
        R"(This keyword is used to toggle between using Sutherland's Law and
        holding viscosity constant. A value of 'true' enables Sutherland's 
        Law and a value of 'false' enables constant viscosity. Default is 'false'.)",
        "bool"});

      keywords.insert({"stiffenedgas",
        "Select the stiffened gas equation of state",
        R"(This keyword is used to select the stiffened gas equation of state.)"});

      keywords.insert({"jwl", "Select the JWL equation of state",
        R"(This keyword is used to select the Jones, Wilkins, Lee equation of
        state.)"});

      keywords.insert({"linear_miegruneisen",
        "Select the Linear Mie-Gruneisen equation of state (a.k.a. shock-wave EOS)",
        R"(This keyword is used to select the linear Mie-Gruneisen equation of
        state for solids. This EOS uses a linear Us-Up Hugoniot with a
        density-dependent Gruneisen coefficient for the hydrodynamic
        contribution, and a small-shear approximation for the
        elastic contribution. This EOS is described in Shyue, J Comp Phys (2001)
        171(2), 678-707.)"});

      keywords.insert({"wilkins_aluminum",
        "Select Wilkins' equation of state for aluminum",
        R"(This keyword is used to select Wilkin's equation of state for solids
        and a hydro EoS for aluminum. These functions were taken from Example 4
        of Barton, Philip T. "An interface-capturing Godunov method
        for the simulation of compressible solid-fluid problems." Journal
        of Computational Physics 390 (2019): 25-50.)"});

      keywords.insert({"godunovromenski",
        "Select godunovromenski equation of state for solids",
        R"(This keyword is used to select Godunov-Romenski equation of state
        for solids. These functions were taken from Example 1
        of Barton, Philip T. "An interface-capturing Godunov method
        for the simulation of compressible solid-fluid problems." Journal
        of Computational Physics 390 (2019): 25-50.)"});

      keywords.insert({"matidxmap",
      "AUTO-GENERATED Material index map for EOS",
      R"(The following AUTO-GENERATED data structure is used to index into the
      correct material vector entry. This is done using the following three maps:
      1. eosidx: This vector provides the eos-index (value) in the
      vector<tag::material> for the given user-spec material id (index).
      2. matidx: This vector provides the material-index (value) inside the
      vector<tag::material>[eosidx] block for the given user-specified
      material id (index).
      3. solidx: This vector provides the solid-index (value) assigned to
      the given user-specified material id (index). It is 0 for fluids.)"});

      // -----------------------------------------------------------------------
      // output object
      // -----------------------------------------------------------------------

      keywords.insert({"field_output",
        "Start of field_output input block",
        R"(This keyword is used to start a block in the input file containing the
        list and settings of requested field output.)", "block-title"});

      keywords.insert({"interval",
        "Set interval (in units of iteration count)",
        R"(This keyword is used to specify an interval in units of iteration count
        (i.e., number of time steps). This must be used within a relevant
        block.)", "uint"});

      keywords.insert({"time_interval",
        "Set interval (in units of physics time)",
        R"(This keyword is used to specify an interval in units of physics time.
        This must be used within a relevant block.)", "real"});

      keywords.insert({"time_range",
        "Configure physics time range for output (in units of physics time)",
        R"(This keyword is used to configure field-, or history-output, specifying
        a start time, a stop time, and an output frequency in physics time units.
        Example: 'time_range = {0.2, 0.3, 0.001}', which specifies that from t=0.2 to
        t=0.3 output should happen at physics time units of dt=0.001. This must be
        used within a relevant block.)", "vector of 3 reals"});

      keywords.insert({"refined", "Toggle refined field output on/off",
        R"(This keyword can be used to turn on/off refined field output, which
        refines the mesh and evaluates the solution on the refined mesh for saving
        the solution.)", "bool"});

      keywords.insert({"elemvar",
        "Specify list of elem-centered variables for output",
        R"(This keyword is used to specify elem-centered variables for output to
        file. It is used in field_output blocks.)", "vector of string"});

      keywords.insert({"nodevar",
        "Specify list of node-centered variables for output",
        R"(This keyword is used to specify node-centered variables for output to
        file. It is used in field_output blocks.)", "vector of string"});

      keywords.insert({"sideset",
        "Specify list of side sets",
        R"(This keyword is used to specify side sets. Usage is context specific,
        i.e. depends on what block it is specified in. Eg. in the field_output
        block it specifies the sidesets on which field output is desired.)",
        "vector of uints"});

      keywords.insert({"diagnostics",
        "Specify the diagnostics block",
        R"(This keyword is used to introduce the dagnostics block, used to
        configure diagnostics output.)", "block-title"});

      keywords.insert({"interval",
        "Set interval (in units of iteration count)",
        R"(This keyword is used to specify an interval in units of iteration count
        (i.e., number of time steps). Usage is context specific, and this must
        be used within a relevant block.)", "uint"});

      keywords.insert({"error", "Select an error type",
        R"(This keyword is used to select the error type. Used either in the
        diagnostics block to specify error norm, or in the AMR block to specify
        the error for solution-adaptive mesh refinement.)", "string"});

      keywords.insert({"format",
        "Specify the ASCII floating-point output format",
        R"(This keyword is used to select the
        floating-point output format for ASCII floating-point number output.
        Valid options are 'default', 'fixed', and 'scientific'. For more info on
        these various formats, see
        http://en.cppreference.com/w/cpp/io/manip/fixed.)", "string"});

      keywords.insert({"precision",
        "Precision in digits for ASCII floating-point output",
        R"(This keyword is used to select
        the precision in digits for ASCII floating-point real number output.
        Example: "precision=10", which selects ten digits for floating-point
        output, e.g., 3.141592654. The number of digits must be larger than zero
        and lower than the maximum representable digits for the given
        floating-point type. For more info on setting the precision in C++, see
        http://en.cppreference.com/w/cpp/io/manip/setprecision, and
        http://en.cppreference.com/w/cpp/types/numeric_limits/digits10)", "uint"});

      keywords.insert({"history_output",
        "Start of history_output input block",
        R"(This keyword is used to start a block in the input file containing the
        descriptions and settings of requested history output.)", "string"});

      keywords.insert({"point",
        "Start configuration block for history point, or a single point in IC blocks",
        R"(This keyword is used to either introduce a vector block used to
        specify probes for history output, or in the IC/BC block to specify
        a single point. When used in history output, it takes sub-entries of
        'id' and 'coord'. When used in IC/BC, directly takes three reals as
        coordinates.)", "vector block-title"});

      keywords.insert({"coord", "Specify point coordinates",
        R"(This keyword is used to specify coordinates of the history-point.)",
        "3 reals"});

      keywords.insert({"density", "Request/specify density",
        R"(This keyword is used to request/specify the density. Usage is
        context specific. When specifed as 'elemvar' or 'nodevar' inside
        field_output, requests density as an output quantity. Otherwise,
        specifies density at IC/BC.)", "real"});

      keywords.insert({"x-momentum",
        "Request x-momentum",
        R"(This keyword is used to request the fluid x-momentum as an output
        variable.)"});

      keywords.insert({"y-momentum",
        "Request y-momentum",
        R"(This keyword is used to request the fluid y-momentum as an output
        variable.)"});

      keywords.insert({"z-momentum",
        "Request z-momentum",
        R"(This keyword is used to request the fluid z-momentum as an output
        variable.)"});

      keywords.insert({
        "specific_total_energy", "Request specific total energy",
        R"(This keyword is used to request the specific total energy as an output
        variable.)"});

      keywords.insert({
        "volumetric_total_energy", "Request total volumetric energy",
        R"(This keyword is used to request the volumetric total energy as an output
        variable.)"});

      keywords.insert({"x-velocity",
        "Request x-velocity",
        R"(This keyword is used to request the fluid x-velocity as an output
        variable.)"});

      keywords.insert({"y-velocity",
        "Request y-velocity",
        R"(This keyword is used to request the fluid y-velocity as an output
        variable.)"});

      keywords.insert({"z-velocity",
        "Request z-velocity",
        R"(This keyword is used to request the fluid z-velocity as an output
        variable.)"});

      keywords.insert({"pressure", "Request/specify pressure",
        R"(This keyword is used to request/specify the pressure. Usage is
        context specific. When specifed as 'elemvar' or 'nodevar' inside
        field_output, requests pressure as an output quantity. Otherwise,
        specifies pressure at IC/BC.)", "real"});

      keywords.insert({"material_indicator",
        "Request material_indicator",
        R"(This keyword is used to request the material indicator function as an
        output variable.)"});

      keywords.insert({"analytic",
        "Request analytic solution",
        R"(This keyword is used to request the analytic solution (if exist) as an
        output variable.)"});

      keywords.insert({"l2", "Select the L2 norm",
        R"(This keyword is used to enable computing the L2 norm.)"});

      keywords.insert({"linf", "Select the L_{infinity} norm",
        R"(This keyword is used to enable computing the L-infinity norm.)"});

      keywords.insert({"default",
        "Select the default ASCII floating-point output",
        R"(This keyword is used to select the
        'default' floating-point output format for ASCII floating-point real
        number output. For more info on these various formats, see
        http://en.cppreference.com/w/cpp/io/manip/fixed.)"});

      keywords.insert({"fixed",
        "Select the fixed ASCII floating-point output",
        R"(This keyword is used to select the
        'fixed' floating-point output format for ASCII floating-point real
        number output. For more info on these various formats, see
        http://en.cppreference.com/w/cpp/io/manip/fixed.)"});

      keywords.insert({"scientific",
        "Select the scientific ASCII floating-point output",
        R"(This keyword is used to select the
        'scientific' floating-point output format for ASCII floating-point real
        number output. For more info on these various formats, see
        http://en.cppreference.com/w/cpp/io/manip/fixed.)"});

      // -----------------------------------------------------------------------
      // h/p adaptation objects
      // -----------------------------------------------------------------------

      keywords.insert({"amr",
        "Start configuration block configuring adaptive mesh refinement",
        R"(This keyword is used to introduce the amr block, used to
        configure adaptive mesh refinement.)", "block-title"});

      keywords.insert({"t0ref", "Enable mesh refinement at t<0",
        R"(This keyword is used to enable initial mesh refinement, which can be
        configured to perform multiple levels of mesh refinement based on various
        refinement criteria and configuration settings.)", "bool"});

      keywords.insert({"dtref", "Enable mesh refinement at t>0",
        R"(This keyword is used to enable solution-adaptive mesh refinement during
        time stepping.)", "bool"});

      keywords.insert({"dtref_uniform",
        "Enable mesh refinement at t>0 but only perform uniform refinement",
        R"(This keyword is used to force uniform-only solution-adaptive mesh
        refinement during time stepping.)", "bool"});

      keywords.insert({"dtfreq",
        "Set mesh refinement frequency during time stepping",
        R"(This keyword is used to configure the frequency of mesh refinement
        during time stepping.)", "uint"});

      keywords.insert({"maxlevels",
        "Set maximum allowed mesh refinement levels",
        R"(This keyword is used to configure the maximum allowed mesh refinement
        levels.)", "uint"});

      keywords.insert({"initial",
        "Configure initial mesh refinement (before time stepping)",
        R"(This keyword is used to add to a list of initial mesh refinement types
        that happens before t = 0. Allowed options are 'uniform',
        'uniform_derefine', 'initial_conditions', 'coords', 'edgelist')",
        "vector of strings"});

      keywords.insert({"coords",
        "Configure initial refinement using coordinate planes",
        R"(This keyword can be used to configure entire volumes on a given side of
        a plane in 3D space. The keyword introduces an coords block within
        an amr block. All edges of the input mesh will be tagged for refinement
        whose end-points lie within the given ranges.
        Example: 'xminus 0.5' refines all edges whose end-point coordinates are
        less than 0.5. Multiple specifications are understood by combining with
        a logical AND. That is: 'xminus 0.5 yplus 0.3' refines all edges whose
        end-point x coordinates are less than 0.5 AND y coordinates are larger than
        0.3.)", "block-title"});

      keywords.insert({"xminus",
        "Configure initial refinement for coordinates lower than an x-normal plane",
        R"(This keyword can be used to configure a mesh refinement volume for edges
        whose end-points are less than the x coordinate of a plane perpendicular
        to coordinate x in 3D space. The keyword must be used in a coords-block
        within an amr-block with syntax 'xminus <real>'. All edges of the
        input mesh will be tagged for refinement whose end-points lie less than (-)
        the real number given. Example: 'xminus 0.5' refines all edges whose end-point
        x-coordinates are less than 0.5.)", "real"});

      keywords.insert({"xplus",
        "Configure initial refinement for coordinates larger than an x-normal plane",
        R"(This keyword can be used to configure a mesh refinement volume for edges
        whose end-points are larger than the x coordinate of a plane perpendicular
        to coordinate x in 3D space. The keyword must be used in a coords-block
        within an amr-block with syntax 'xplus <real>'. All edges of the
        input mesh will be tagged for refinement whose end-points lie larger than
        (+) the real number given. Example: 'xplus 0.5' refines all edges whose
        end-point coordinates are larger than 0.5.)", "real"});

      keywords.insert({"yminus",
        "Configure initial refinement for coordinates lower than an y-normal plane",
        R"(This keyword can be used to configure a mesh refinement volume for edges
        whose end-points are less than the y coordinate of a plane perpendicular
        to coordinate y in 3D space. The keyword must be used in a coords-block
        within an amr-block with syntax 'yminus <real>'. All edges of the
        input mesh will be tagged for refinement whose end-points lie less than (-)
        the real number given. Example: 'yminus 0.5' refines all edges whose end-point
        coordinates are less than 0.5.)", "real"});

      keywords.insert({"yplus",
        "Configure initial refinement for coordinates larger than an y-normal plane",
        R"(This keyword can be used to configure a mesh refinement volume for edges
        whose end-points are larger than the y coordinate of a plane perpendicular
        to coordinate y in 3D space. The keyword must be used in a coords-block
        within an amr-block with syntax 'yplus <real>'. All edges of the
        input mesh will be tagged for refinement whose end-points lie larger than
        (+) the real number given. Example: 'yplus 0.5' refines all edges whose
        end-point coordinates are larger than 0.5.)", "real"});

      keywords.insert({"zminus",
        "Configure initial refinement for coordinates lower than an z-normal plane",
        R"(This keyword can be used to configure a mesh refinement volume for edges
        whose end-points are less than the z coordinate of a plane perpendicular
        to coordinate z in 3D space. The keyword must be used in a coords-block
        within an amr-block with syntax 'zminus <real>'. All edges of the
        input mesh will be tagged for refinement whose end-points lie less than (-)
        the real number given. Example: 'zminus 0.5' refines all edges whose end-point
        coordinates are less than 0.5.)", "real"});

      keywords.insert({"zplus",
        "Configure initial refinement for coordinates larger than an z-normal plane",
        R"(This keyword can be used to configure a mesh refinement volume for edges
        whose end-points are larger than the z coordinate of a plane perpendicular
        to coordinate z in 3D space. The keyword must be used in a coords-block
        within an amr-block with syntax 'zplus <real>'. All edges of the
        input mesh will be tagged for refinement whose end-points lie larger than
        (+) the real number given. Example: 'zplus 0.5' refines all edges whose
        end-point coordinates are larger than 0.5.)", "real"});

      keywords.insert({"edgelist",
        "Configure edge-node pairs for initial refinement",
        R"(This keyword can be used to configure a list of edges that are explicitly
        tagged for initial refinement during setup in inciter. The keyword
        introduces an edgelist block within an amr block and must
        contain a list of integer pairs, i.e., the number of ids must be even,
        denoting the end-points of the nodes (=edge) which should be tagged for
        refinement.)", "vector of uints"});

      keywords.insert({"error",
        "Configure the error type for solution-adaptive mesh refinement",
        R"(This keyword is used to select the algorithm used to estimate the error
        for solution-adaptive mesh refinement. Available options are 'jump' and
        'hessian')", "string"});

      keywords.insert({"refvar",
        "Configure dependent variables used for adaptive mesh refinement",
        R"(This keyword is used to configured a list of dependent variables that
        trigger adaptive mesh refinement based on estimating their numerical error.
        These refinement variables are used for both initial (i.e., before time
        stepping) mesh refinement as well as during time stepping. Only previously
        (i.e., earlier in the input file) selected dependent variables can be
        configured as refinement variables. Dependent variables are required to be
        defined in all equation system configuration blocks, e.g., transport ...
        end, by using the 'depvar' keyword. Example: transport depvar c end amr
        refvar c end end. Selecting a particular scalar component in a system is
        done by appending the equation number to the refvar: Example: transport
        depvar q ncomp 3 end amr refvar q1 q2 end end, which configures two
        refinement variables: the first and third scalar component of the previously
        configured transport equation system.)", "vector of char"});

      keywords.insert({"tol_refine", "Configure refine tolerance",
        R"(This keyword is used to set the tolerance used to tag an edge for
        refinement if the relative error exceeds this value.)", "real"});

      keywords.insert({"tol_derefine",
        "Configure derefine tolerance",
        R"(This keyword is used to set the tolerance used to tag an edge for
        derefinement if the relative error is below this value.)", "real"});

      keywords.insert({"uniform",
        "Select uniform initial mesh refinement",
        R"(This keyword is used to select uniform initial mesh refinement.)",
        "string"});

      keywords.insert({"uniform_derefine",
        "Select uniform initial mesh de-refinement",
        R"(This keyword is used to select uniform initial mesh de-refinement.)",
        "string"});

      keywords.insert({"initial_conditions",
        "Select initial-conditions-based initial mesh refinement",
        R"(This keyword is used to select initial-conditions-based initial mesh
        refinement.)", "string"});

      keywords.insert({"jump",
        "Error estimation based on the solution jump normalized by solution value",
        R"(This keyword is used to select the jump-based error indicator for
        solution-adaptive mesh refinement. The error is estimated by computing the
        magnitude of the jump in the solution value normalized by the solution
        value.)", "string"});

      keywords.insert({"hessian",
        "Error estimation based on the Hessian normalized by solution value",
        R"(This keyword is used to select the Hessian-based error indicator for
        solution-adaptive mesh refinement. The error is estimated by computing the
        Hessian (2nd derivative matrix) of the solution normalized by sum of the
        absolute values of the gradients at edges-end points.)", "string"});

      // -----------------------------------------------------------------------
      // boundary condition options
      // -----------------------------------------------------------------------

      keywords.insert({"bc",
        "Start configuration block for boundary conditions",
        R"(This keyword is used to introduce the bc block, used for
        boundary conditions. This is a vector block, where each vector entry
        specifies BCs for a particular mesh)", "vector block-title"});

      keywords.insert({"mesh",
        "List meshes on which the following BCs apply",
        R"(This keyword is used to list multiple meshes on which the boundary
        conditions listed in this particular bc-block apply.)",
        "vector of uints"});

      keywords.insert({"dirichlet",
        "List sidesets with Dirichlet boundary conditions",
        R"(This keyword is used to list Dirichlet sidesets.
        This keyword is used to list multiple sidesets on
        which a prescribed Dirichlet BC is then applied. Such prescribed BCs
        at each point in space and time are evaluated using a built-in function,
        e.g., using the method of manufactured solutions.)", "vector of uint(s)"});

      keywords.insert({"symmetry",
        "List sidesets with symmetry boundary conditions",
        R"(This keyword is used to list (multiple) symmetry BC sidesets.)",
        "vector of uint(s)"});

      keywords.insert({"inlet",
        "List sidesets with inlet boundary conditions",
        R"(This keyword is used to list (multiple) inlet BC sidesets.)",
        "vector of uint(s)"});

      keywords.insert({"outlet",
        "List sidesets with outlet boundary conditions",
        R"(This keyword is used to list (multiple) outlet BC sidesets.)",
        "vector of uint(s)"});

      keywords.insert({"farfield",
        "List sidesets with farfield boundary conditions",
        R"(This keyword is used to list (multiple) farfield BC sidesets.
        Keywords allowed in a bc_farfield block are 'density', 'velocity',
        'pressure')", "vector of uint(s)"});

      keywords.insert({"extrapolate",
        "List sidesets with Extrapolation boundary conditions",
        R"(This keyword is used to list (multiple) extrapolate BC sidesets.)",
        "vector of uint(s)"});

      keywords.insert({"noslipwall",
        "List sidesets with no-slip wall boundary conditions",
        R"(This keyword is used to list (multiple) no-slip wall BC sidesets.)",
        "vector of uint(s)"});

      keywords.insert({"slipwall",
        "List sidesets with slip wall boundary conditions",
        R"(This keyword is used to list (multiple) slip wall BC sidesets.)",
        "vector of uint(s)"});

      keywords.insert({"isothermal_wall",
        "List sidesets with isothermal wall boundary conditions",
        R"(This keyword is used to list (multiple) isothermal wall BC sidesets.)",
        "vector of uint(s)"});

      keywords.insert({"timedep",
        "Start configuration block describing time dependent boundary conditions",
        R"(This keyword is used to introduce a bc_timedep block, used to
        specify the configuration of time dependent boundary conditions for a
        partial differential equation. A discrete function in time t in the form
        of a table with 6 columns (t, pressure(t), density(t), vx(t), vy(t), vz(t))
        is expected inside a fn ... end block, specified within the bc_timedep
        block. Multiple such bc_timedep blocks can be specified for different
        time dependent BCs on different groups of side sets.)", "block-title"});

      keywords.insert({"back_pressure",
        "Start configuration block describing back pressure boundary conditions",
        R"(This keyword is used to introduce a back pressure BC block. This
        block requires a 'sideset' vector and 'pressure' to be specified within
        it.)", "block-title"});

      keywords.insert({"bc_xlo",
        "Set boundary condition type on the domain's low-x face",
        R"(This keyword is used, for a structured/Cartesian box domain (as
        used by inciterhex, which has no sidesets), to set the boundary
        condition type applied on the low-x (xlo) face of the domain.)",
        "string"});

      keywords.insert({"bc_xhi",
        "Set boundary condition type on the domain's high-x face",
        R"(This keyword is used, for a structured/Cartesian box domain (as
        used by inciterhex, which has no sidesets), to set the boundary
        condition type applied on the high-x (xhi) face of the domain.)",
        "string"});

      keywords.insert({"bc_ylo",
        "Set boundary condition type on the domain's low-y face",
        R"(This keyword is used, for a structured/Cartesian box domain (as
        used by inciterhex, which has no sidesets), to set the boundary
        condition type applied on the low-y (ylo) face of the domain.)",
        "string"});

      keywords.insert({"bc_yhi",
        "Set boundary condition type on the domain's high-y face",
        R"(This keyword is used, for a structured/Cartesian box domain (as
        used by inciterhex, which has no sidesets), to set the boundary
        condition type applied on the high-y (yhi) face of the domain.)",
        "string"});

      keywords.insert({"bc_zlo",
        "Set boundary condition type on the domain's low-z face",
        R"(This keyword is used, for a structured/Cartesian box domain (as
        used by inciterhex, which has no sidesets), to set the boundary
        condition type applied on the low-z (zlo) face of the domain.)",
        "string"});

      keywords.insert({"bc_zhi",
        "Set boundary condition type on the domain's high-z face",
        R"(This keyword is used, for a structured/Cartesian box domain (as
        used by inciterhex, which has no sidesets), to set the boundary
        condition type applied on the high-z (zhi) face of the domain.)",
        "string"});

      keywords.insert({"velocity", "Specify velocity",
        R"(This keyword is used to configure a velocity vector used in a
        context-specific way, e.g., for boundary or initial conditions.)",
        "vector of 3 reals"});

      // -----------------------------------------------------------------------
      // Rigid-body motion solver
      // -----------------------------------------------------------------------

      keywords.insert({"rigid_body_motion", "Specify a rigid body motion block",
        R"(This keyword is used to specify a rigid body motion block, to move an
        overset mesh as a rigid body. Number of degrees of freedom and the
        symmetry plane (if any) are specified within this block.)",
        "block-title"});

      keywords.insert({"rigid_body_dof",
        "Number of rigid body degrees of freedom", R"(This keyword is used to
        specify the number of degrees of freedom the rigid body has. Valid
        options are 3 and 6. 3 DOFs indicate translation in two dimensions and
        rotation about symmetry plane axis; 6 DOFs indication translation in
        three dimensions and rotation about three axes. If 3 DOFs is specified,
        symmetry plane is required; if 6 DOFs is specified symmetry plane is not
        used.)", "uint"});

      keywords.insert({"symmetry_plane", "Symmetry plane for rigid body motion",
        R"(This keyword is used to specify the symmetry plane for a 3 DOF rigid
        body motion solver, given as a vector normal to the plane)",
        "vector of 3 reals"});

      // -----------------------------------------------------------------------
      // IC object
      // -----------------------------------------------------------------------

      keywords.insert({"ic",
        "Introduce an ic block used to configure initial conditions",
        R"(This keyword is used to introduce an ic block used to set initial
        conditions.)", "block-title"});

      keywords.insert({"materialid", "Specify material id",
        R"(This keyword is used to configure the material id within an IC box,
        IC mesh-block, farfield BC, or in the background as a part of the
        initialization.)", "uint"});

      keywords.insert({"temperature", "Specify temperature",
        R"(This keyword is used to configure temperature, used for, e.g.,
        boundary or initial conditions.)" , "real"});

      keywords.insert({"wall_temperature", "Specify wall temperature",
        R"(This keyword is used to configure wall temperature, used for
        isothermal boundary conditions.)" , "real"});

      keywords.insert({"mass_fractions", "Specify species mass fractions",
        R"(This keyword is used to configure species mass fractions, used for,
        e.g., boundary or initial conditions.)" , "vector of reals"});

      keywords.insert({"box",
        "Introduce a box block used to assign initial conditions",
        R"(This keyword is used to introduce a IC box block used to assign
        initial conditions within a box given by spatial coordinates.)",
        "vector block-title"});

      keywords.insert({"meshblock",
        "Introduce a meshblock block used to assign initial conditions",
        R"(This keyword is used to introduce a IC meshblock block used to
        assign initial conditions within a mesh block specified in the mesh file.)",
        "vector block-title"});

      keywords.insert({"blockid", "Specify mesh block id",
        R"(This keyword is used to configure the mesh block id within the
        meshblock-block as a part of the initialization. It is strongly
        recommended to use contiguous block ids in mesh file starting from 1.)",
        "uint"});

      keywords.insert({"volume", "Specify volume",
        R"(This keyword is used to configure the volume of a meshblock.)",
        "real"});

      keywords.insert({"mass", "Specify mass",
        R"(This keyword is used to configure the mass within a box/meshblock,
        or mass of the rigid body which is conformally meshed using the overset
        mesh.)", "real"});

      keywords.insert({"energy", "Specify energy per unit mass",
        R"(This keyword is used to configure energy per unit mass, used for, e.g.,
        boundary or initial conditions.)", "real"});

      keywords.insert({"energy_content", "Specify energy per unit volume",
        R"(This keyword is used to configure energy per unit volume, used for
        initial conditions.)", "real"});

      keywords.insert({"xmin", "Minimum x coordinate",
        R"(This keyword used to configure a minimum x coordinate to specify
        a box.)", "real"});

      keywords.insert({"xmax", "Maximum x coordinate",
        R"(This keyword used to configure a maximum x coordinate to specify
        a box.)", "real"});

      keywords.insert({"ymin", "Minimum y coordinate",
        R"(This keyword used to configure a minimum y coordinate to specify
        a box.)", "real"});

      keywords.insert({"ymax", "Maximum y coordinate",
        R"(This keyword used to configure a maximum y coordinate to specify
        a box.)", "real"});

      keywords.insert({"zmin", "Minimum z coordinate",
        R"(This keyword used to configure a minimum z coordinate to specify
        a box.)", "real"});

      keywords.insert({"zmax", "Maximum z coordinate",
        R"(This keyword used to configure a maximum z coordinate to specify
        a box.)", "real"});

      keywords.insert({"orientation", "Configure orientation",
        R"(Configure orientation of an IC box for rotation about centroid of
        box (when specified within an IC 'box' block); or configure orientation
        of a mesh (when specified within a 'mesh' block). Requires specification
        of three angles about which the entity (box or mesh) is to be rotated.
        The entity is rotated about the cartesian coordinate axes.)",
        "vector of 3 reals"});

      keywords.insert({"initiate", "Initiation type",
        R"(This keyword is used to select an initiation type to configure how
        values are assigned for a box/meshblock initialization. This can be used
        to specify, how the values are assigned to mesh nodes within a box. Uses:
        (1) impulse: assign the full values at t=0 for all points in a box,
        (2) linear: use a linear function in time and space, configured with an
        initiation point in space, a constant velocity of the growing spherical
        front in time (and space) linearly, and width of the front and assigns
        values to mesh points falling within the growing spherical shell inside
        a configured box.)", "string"});

      keywords.insert({"init_time","Specify the initialization time",
        R"(This keyword is used to specify the time at which the propagating front
        is initialized for a mesh block or box IC, with 'initiate linear' type.
        Delays in initializing separate mesh blocks or boxes can be achieved using
        different initialization times.)", "real"});

      keywords.insert({"front_width", "Specify a front width",
        R"(This keyword is used to specify the width of the propagating front for
        a mesh block or box IC, with 'initiate linear' type. The suggested value
        of the front width is about 4-5 times the mesh size inside the mesh block
        or box.)", "real"});

      keywords.insert({"front_speed", "Specify a front speed",
        R"(This keyword is used to specify the speed at which a front propagates
        for a mesh block or box IC, with 'initiate linear' type.)", "real"});

      keywords.insert({"impulse",
        "Select the impulse initiation type, for a box/meshblock IC",
        R"(This keyword can be used to select the 'impulse' initiation/assignment
        type for box initial conditions. It simply assigns the prescribed values
        to all mesh points within a configured box at t=0.)"});

      keywords.insert({"linear",
        "Select the linear initiation type, for a box/meshblock IC",
        R"(This keyword is be used to specify the 'linear' initiation parameters
        for a particular box or meshblock, as a part of the 'energy_pill'
        initialization. Linear initiation uses a linear function in time and space,
        configured with an initiation point in space, a constant velocity of the
        growing spherical front in time (and space) linearly, and width of the front
        and assigns values to mesh points falling within the growing spherical shell
        inside a configured box or meshblock. The following keywords are required
        in the box/meshblock block if 'linear' is used: 'init_time',
        'front_width', 'front_speed')"});

      // -----------------------------------------------------------------------
      // Overset mesh object
      // -----------------------------------------------------------------------

      keywords.insert({"mesh",
        "Start configuration block assigning a mesh to a solver",
        R"(This keyword is used to introduce a mesh block, used to
        assign and configure a mesh to a solver.)", "vector block-title"});

      keywords.insert({"filename", "Set filename",
        R"(Set filename, e.g., mesh filename for solver coupling.)", "string"});

      keywords.insert({"location", "Configure location of mesh",
        R"(Configure location of a mesh relative to its local coordinate
        system. Requires specification of three distances which are used to
        relocate the mesh.)", "vector of 3 reals"});

      keywords.insert({"moment_of_inertia", "Moment of inertia of rigid body",
        R"(Moment of inertia of rigid body for rotational motion)",
        "3-by-3 vector of vector of reals"});

      keywords.insert({"center_of_mass", "Center of mass of rigid body",
        R"(Center of mass of rigid body used to compute force for translational
        motion)", "vector of 3 reals"});

      keywords.insert({"body_force", "Body force applied to rigid body",
        R"(Vector representing the force per unit mass applied to a body)",
        "vector of 3 reals"});

      keywords.insert({"extents",
        "Set physical extents of a structured/Cartesian box domain",
        R"(This keyword is used, in place of 'filename', to specify the
        physical extents of a structured/Cartesian box domain (as used by
        inciterhex, which builds its domain natively via AMReX instead of
        reading a mesh file). Requires 6 values: xlo, xhi, ylo, yhi, zlo,
        zhi. Required whenever 'filename' is not specified.)",
        "vector of 6 reals"});

      keywords.insert({"ncells",
        "Set cell counts of a structured/Cartesian box domain",
        R"(This keyword is used, in place of 'filename', to specify the
        number of cells along each axis of a structured/Cartesian box
        domain (as used by inciterhex, which builds its domain natively via
        AMReX instead of reading a mesh file). Requires 3 values: nx, ny,
        nz. Required whenever 'filename' is not specified.)",
        "vector of 3 uints"});

      // -----------------------------------------------------------------------
      // pre-configured problems
      // -----------------------------------------------------------------------

      keywords.insert({"user_defined",
        "Select user-defined specification for a problem",
        R"(This keyword is used to select the user-defined specification for an
        option. This could be a 'problem' to be solved by a partial differential
        equation, but can also be a 'user-defined' mesh velocity specification for
        ALE mesh motion.)"});

      // -----------------------------------------------------------------------

      // Fill help on control file keywords, if requested
      if (ctrinfo) {
        tk::ctr::Info ctrinfoFill( *ctrinfo );
        for (const auto& i : keywords) ctrinfoFill.fill( i );
      }
    }

};

} // ctr::
} // inciter::

#endif // InputDeck_h
