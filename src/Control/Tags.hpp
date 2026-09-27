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
DEFTAG(scheme);
DEFTAG(ndof);
DEFTAG(rdof);
DEFTAG(flux);
DEFTAG(limiter);
DEFTAG(shock_detector_coeff);
DEFTAG(accuracy_test);
DEFTAG(limsol_projection);
DEFTAG(imex_runge_kutta);
DEFTAG(imex_maxiter);
DEFTAG(imex_reltol);
DEFTAG(imex_abstol);
DEFTAG(operator_split_plasticity);

DEFTAG(ncomp);
DEFTAG(pde);
DEFTAG(problem);
DEFTAG(multimat);
DEFTAG(alpha);
DEFTAG(nmat);
DEFTAG(min_volumefrac);
DEFTAG(prelax);
DEFTAG(prelax_timescale);
DEFTAG(intsharp);
DEFTAG(intsharp_param);
DEFTAG(dt_sos_massavg);
DEFTAG(depvar);
DEFTAG(sys);
DEFTAG(physics);

DEFTAG(material);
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
DEFTAG(plasticity_reltime);

DEFTAG(field_output);
DEFTAG(interval);
DEFTAG(time_interval);
DEFTAG(time_range);
DEFTAG(refined);
DEFTAG(elemvar);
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
DEFTAG(frequency);
DEFTAG(levels);

DEFTAG(bc);
DEFTAG(mesh);
DEFTAG(dirichlet);
DEFTAG(symmetry);
DEFTAG(farfield);
DEFTAG(extrapolate);
DEFTAG(noslipwall);
DEFTAG(timedep);
DEFTAG(slipwall);
DEFTAG(isothermal_wall);

DEFTAG(ic);
DEFTAG(materialid);
DEFTAG(pressure);
DEFTAG(temperature);
DEFTAG(wall_temperature);
DEFTAG(velocity);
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
