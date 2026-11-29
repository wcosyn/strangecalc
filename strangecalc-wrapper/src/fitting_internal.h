// SPDX-License-Identifier: GPL-2.0-or-later
// Declarations shared by observables.cpp and chisquared.cpp (formerly local to fitting.cpp).
#pragma once
#include "fitting.h"



struct Electro_observable
{
  Electro* datapoint; 
  Observable* observ;
  Class* workparticles;
  Class* workparticles_2;
  double w;
  double k;
  double pk;
  double s;
};

// Integrand of the angular integration of the electroproduction observables (defined in observables.cpp, also used by
// electro_chi in chisquared.cpp).
double calc_elec_obs_cos(double theta_k, void *params);
