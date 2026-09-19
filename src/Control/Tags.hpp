// *****************************************************************************
/*!
  \file      src/Control/Tags.hpp
  \copyright 2012-2015 J. Bakosi,
             2016-2018 Los Alamos National Security, LLC.,
             2019-2021 Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Tags
  \details   Tags are unique types, used for metaprogramming.
*/
// *****************************************************************************
#ifndef Tags_h
#define Tags_h

#include <string>
#include "TaggedTuple.hpp"

//! Tags used as unique-type labels for compile-time code-generation
namespace tag {

struct c0 { static std::string name() { return "c0"; } };

DEFTAG(title);
DEFTAG(nstep);
DEFTAG(term);
DEFTAG(t0);
DEFTAG(dt);
DEFTAG(cfl);
DEFTAG(cfl_ramping);
DEFTAG(cfl_ramping_steps);
DEFTAG(ttyi);
DEFTAG(steady_state);
DEFTAG(residual);
DEFTAG(rescomp);
DEFTAG(scheme);
DEFTAG(ndof);
DEFTAG(rdof);
DEFTAG(flux);
DEFTAG(lowspeed_kp);
DEFTAG(lowspeed_ku);
DEFTAG(limiter);
DEFTAG(cweight);
DEFTAG(shock_detector_coeff);
DEFTAG(accuracy_test);
DEFTAG(limsol_projection);
DEFTAG(implicit_timestepping);
DEFTAG(imex_runge_kutta);
DEFTAG(imex_maxiter);
DEFTAG(imex_reltol);
DEFTAG(imex_abstol);
DEFTAG(operator_split_plasticity);

DEFTAG(ncomp);
DEFTAG(pde);
DEFTAG(problem);
DEFTAG(multimat);
DEFTAG(multispecies);
DEFTAG(alpha);
DEFTAG(nmat);
DEFTAG(min_volumefrac);
DEFTAG(nspec);
DEFTAG(prelax);
DEFTAG(prelax_timescale);
DEFTAG(intsharp);
DEFTAG(intsharp_param);
DEFTAG(dt_sos_massavg);
DEFTAG(viscous);
DEFTAG(depvar);
DEFTAG(sys);
DEFTAG(physics);

DEFTAG(material);
DEFTAG(species);
DEFTAG(eos);
DEFTAG(id);
DEFTAG(gamma);
DEFTAG(pstiff);
DEFTAG(w_gru);
DEFTAG(A_jwl);
DEFTAG(B_jwl);
DEFTAG(C_jwl);
DEFTAG(R1_jwl);
DEFTAG(R2_jwl);
DEFTAG(rho0_jwl);
DEFTAG(de_jwl);
DEFTAG(rhor_jwl);
DEFTAG(Tr_jwl);
DEFTAG(Pr_jwl);
DEFTAG(mu);
DEFTAG(cv);
DEFTAG(k);
DEFTAG(matidxmap);
DEFTAG(eosidx);
DEFTAG(matidx);
DEFTAG(solidx);
DEFTAG(yield_stress);
DEFTAG(K0);
DEFTAG(s1);
DEFTAG(spec_name);
DEFTAG(R);
DEFTAG(cp_coeff);
DEFTAG(t_range);
DEFTAG(dH_ref);
DEFTAG(plasticity_reltime);
DEFTAG(temp_ref);
DEFTAG(mu_ref);
DEFTAG(C);
DEFTAG(Sutherland);

DEFTAG(field_output);
DEFTAG(interval);
DEFTAG(time_interval);
DEFTAG(time_range);
DEFTAG(refined);
DEFTAG(elemvar);
DEFTAG(nodevar);
DEFTAG(sideset);
DEFTAG(diagnostics);
DEFTAG(error);
DEFTAG(format);
DEFTAG(precision);
DEFTAG(history_output);
DEFTAG(point);
DEFTAG(coord);

DEFTAG(fn);

DEFTAG(amr);
DEFTAG(t0ref);
DEFTAG(dtref);
DEFTAG(dtref_uniform);
DEFTAG(dtfreq);
DEFTAG(maxlevels);
DEFTAG(initial);
DEFTAG(edgelist);
DEFTAG(coords);
DEFTAG(xminus);
DEFTAG(xplus);
DEFTAG(yminus);
DEFTAG(yplus);
DEFTAG(zminus);
DEFTAG(zplus);
DEFTAG(refvar);
DEFTAG(tol_refine);
DEFTAG(tol_derefine);

DEFTAG(bc);
DEFTAG(mesh);
DEFTAG(dirichlet);
DEFTAG(symmetry);
DEFTAG(inlet);
DEFTAG(outlet);
DEFTAG(farfield);
DEFTAG(extrapolate);
DEFTAG(noslipwall);
DEFTAG(timedep);
DEFTAG(slipwall);
DEFTAG(back_pressure);
DEFTAG(isothermal_wall);

DEFTAG(rigid_body_motion);
DEFTAG(rigid_body_movt);
DEFTAG(rigid_body_dof);
DEFTAG(symmetry_plane);

DEFTAG(ic);
DEFTAG(materialid);
DEFTAG(pressure);
DEFTAG(temperature);
DEFTAG(wall_temperature);
DEFTAG(velocity);
DEFTAG(mass_fractions);
DEFTAG(box);
DEFTAG(meshblock);
DEFTAG(blockid);
DEFTAG(volume);
DEFTAG(mass);
DEFTAG(density);
DEFTAG(energy);
DEFTAG(energy_content);
DEFTAG(xmin);
DEFTAG(xmax);
DEFTAG(ymin);
DEFTAG(ymax);
DEFTAG(zmin);
DEFTAG(zmax);
DEFTAG(orientation);
DEFTAG(initiate);
DEFTAG(init_time);
DEFTAG(front_width);
DEFTAG(front_speed);

DEFTAG(filename);
DEFTAG(location);
DEFTAG(moment_of_inertia);
DEFTAG(center_of_mass);
DEFTAG(body_force);
DEFTAG(extents);
DEFTAG(ncells);
DEFTAG(bc_xlo);
DEFTAG(bc_xhi);
DEFTAG(bc_ylo);
DEFTAG(bc_yhi);
DEFTAG(bc_zlo);
DEFTAG(bc_zhi);

} // tag::

#endif // Tags_h
