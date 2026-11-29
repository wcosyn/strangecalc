/*!
 * \file vertex.cpp
 * \ingroup wrapper
 *
 * \author Lesley De Cruz <lesley.decruz@ugent.be>
 * \author Pieter Vancraeyveld <pieter.vancraeyveld@ugent.be>
 * \author Tom Vrancx <tom.vrancx@ugent.be>
 
 * \copyright
 * This program is free software; you can redistribute it and/or
 * modify it under the terms of the GNU General Public License as
 * published by the Free Software Foundation; either version 2 of
 * the License, or (at your option) any later version.
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * General Public License for more details at
 * http://www.gnu.org/copyleft/gpl.html
 *
 */

#include "version.h"
#include <cstdio>
#include <cstring>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <TMatrixElement.h>
#include <TDataset.h>
#include "strange_func.h"
#include "fitting.h"
#include "calcMatrixElement.h"
#include "FormFactorSpecification.h"
#include <gsl/gsl_integration.h>

using std::cerr;
using std::string;
using std::ifstream;
using std::stringstream;
using std::vector;
// This file is part of the former fitting.cpp, which was split by function without any code change:
//   observables.cpp, dataset_import.cpp, chisquared.cpp, fit_driver.cpp (declarations stay in fitting.h).
// The vertex helpers shared by the calculator and the fit driver: store_vertex_value() and insertvertex().
// (The fit driver itself, fittingprocess(), lives in fitting/src/fit_driver.cpp.)




/*!
 * In this function, the vertex[] array and the limits[] structure 
 * are generated. This function is called in the makestartvertex()
 * function in simannealing process, as e.g.
 * store_vertex_value(tempvertex, limits, ndim, particles[i].partic[j].G,
 * varinfo[i].partic[j][0]);
 * If the parameter to which "value" corresponds is a free one,
 * "value" is stored in the component vertex[ndim]; the limits
 * array is filled in this function as well.
 */
int store_vertex_value(double vertex[], Limits limits[], int* ndim, 
		       double value, Celinfo partic_info)
{
  if(partic_info.var)
    {
      vertex[*ndim] = value;

      // if variable varies within boundaries
      if(partic_info.bound)
	{
	  limits[*ndim].bound = 1;
	  limits[*ndim].low = partic_info.low;
	  limits[*ndim].up = partic_info.up;

	  // check if initial value fits in the boundaries
	  if(value < limits[*ndim].low || value > limits[*ndim].up)
	    {
	      fprintf(stderr, "Value %d out of boundaries: %.6e %.2f %.2f\n", 
		      *ndim, value, limits[*ndim].low, limits[*ndim].up); 
//	      exit(1);
	    }
	}

      // unbound variable
      else
      {
	limits[*ndim].bound = 0;
	limits[*ndim].low = 0;
	limits[*ndim].up = 0;
      }

      // Increase number of free parameters
      (*ndim)++;
    }
  
  return 0;
}

/*!
 * The vertex with the modified coupling constants is together with
 * the unchanged parameters of the particles[] list copied into 
 * the workparticles[] structure.
 */
int insertvertex(Class workparticles[], Class particles[], Varinfo varinfo[],
		 Observable* observ, double* vertex)
{
  int i, j, count = 0, born_cc_used = 0, new_cutoff = 0;
  

  /* ***********************
   * Copy coupling constants
   * from - particles[]
   *      - vertex[]
   * *********************** */

  // loop over diagrams
  for(i=0; i< CLASSMAX; i++)
    {
      // loop over particles of same CLASS
      for(j=0; j<particles[i].particount; j++)
	{

	  // Born channels
	  if(i == 0 || i == 1 || i == 2)
	    {
	      // Free parameters
	      if(varinfo[i].partic[j][0].var)
		{
		  // Count does not increase, because if g_NKY is fitted
		  // is needs to be the same for all 3 born channels
		  workparticles[i].partic[j].H = vertex[count];
		  born_cc_used = 1;
		}
	      else
		workparticles[i].partic[j].H = particles[i].partic[j].H;
	      
	      // Fixed parameters
	      workparticles[i].partic[j].E = particles[i].partic[j].E;
	      workparticles[i].partic[j].G = particles[i].partic[j].G;
	      workparticles[i].partic[j].gic = particles[i].partic[j].gic;
	    }

	  // A-channel
	  else if(i == 3)
	    {
	      // Free parameters
	      if(varinfo[i].partic[j][0].var)
		workparticles[i].partic[j].H = vertex[count++];
	      else
		workparticles[i].partic[j].H = particles[i].partic[j].H;
	      
	      // Fixed parameters
	      workparticles[i].partic[j].E = particles[i].partic[j].E;
	      workparticles[i].partic[j].G = particles[i].partic[j].G;
	      workparticles[i].partic[j].gic = particles[i].partic[j].gic;
	    }

	  // B- and C-channel
	  else if(i == 4 || i == 5)
	    {
	      // Free parameters
	      if(varinfo[i].partic[j][0].var)
		workparticles[i].partic[j].H = vertex[count++];
	      else
		workparticles[i].partic[j].H = particles[i].partic[j].H;
	      
	      if(varinfo[i].partic[j][1].var)
		workparticles[i].partic[j].I = vertex[count++];
	      else
		workparticles[i].partic[j].I = particles[i].partic[j].I;

	      // Fixed parameters
	      workparticles[i].partic[j].E = particles[i].partic[j].E;
	      workparticles[i].partic[j].G = particles[i].partic[j].G;	 
	      workparticles[i].partic[j].gic = particles[i].partic[j].gic;
	    }

	  // D,E,F,G-channel
	  else if(i >= 6 && i <=9)
	    {
	      // Free parameters
	      if(varinfo[i].partic[j][0].var)
		workparticles[i].partic[j].H = vertex[count++];
	      else
		workparticles[i].partic[j].H = particles[i].partic[j].H;

	      // Fixed parameters
	      workparticles[i].partic[j].E = particles[i].partic[j].E;
	      workparticles[i].partic[j].G = particles[i].partic[j].G;
	      workparticles[i].partic[j].gic = particles[i].partic[j].gic;
	    }

	  // H,I,J,L-channel
	  else if(i >= 10 && i<= 13)
	    {
	      // Free parameters
	      if(varinfo[i].partic[j][0].var)
		workparticles[i].partic[j].G = vertex[count++];
	      else
		workparticles[i].partic[j].G = particles[i].partic[j].G;
	      
	      if(varinfo[i].partic[j][1].var)
		workparticles[i].partic[j].H = vertex[count++];
	      else
		workparticles[i].partic[j].H = particles[i].partic[j].H;
	      
	      if(varinfo[i].partic[j][2].var)
		workparticles[i].partic[j].X = vertex[count++];
	      else
		workparticles[i].partic[j].X = particles[i].partic[j].X;
	      
	      if(varinfo[i].partic[j][3].var)
		workparticles[i].partic[j].Y = vertex[count++];
	      else
		workparticles[i].partic[j].Y = particles[i].partic[j].Y;
	      
	      if(varinfo[i].partic[j][4].var)
		workparticles[i].partic[j].Z = vertex[count++];
	      else
		workparticles[i].partic[j].Z = particles[i].partic[j].Z;

	      // Fixed parameters
	      workparticles[i].partic[j].E = particles[i].partic[j].E;
	      workparticles[i].partic[j].I = particles[i].partic[j].I;  
	      workparticles[i].partic[j].gic = particles[i].partic[j].gic;
	    }

	  // M,N,O,Q-channel
	  else if(i >= 14 && i<= 17)
	    {
	      // Free parameters
	      if(varinfo[i].partic[j][0].var)
		workparticles[i].partic[j].G = vertex[count++];
	      else
		workparticles[i].partic[j].G = particles[i].partic[j].G;
	      
	      if(varinfo[i].partic[j][1].var)
		workparticles[i].partic[j].H = vertex[count++];
	      else
		workparticles[i].partic[j].H = particles[i].partic[j].H;
	      
	      if(varinfo[i].partic[j][2].var)
		workparticles[i].partic[j].X = vertex[count++];
	      else
		workparticles[i].partic[j].X = particles[i].partic[j].X;
	      
	      if(varinfo[i].partic[j][3].var)
		workparticles[i].partic[j].Y = vertex[count++];
	      else
		workparticles[i].partic[j].Y = particles[i].partic[j].Y;
	      
	      if(varinfo[i].partic[j][4].var)
		workparticles[i].partic[j].Z = vertex[count++];
	      else
		workparticles[i].partic[j].Z = particles[i].partic[j].Z;
	      
	      // Fixed parameters
	      workparticles[i].partic[j].E = particles[i].partic[j].E;
	      workparticles[i].partic[j].I = particles[i].partic[j].I;  
	      workparticles[i].partic[j].gic = particles[i].partic[j].gic;
	    }	
	  // R-channel
	  else if(i == 18)
	    {
	      //Free parameters
	      if(varinfo[i].partic[j][0].var)
		workparticles[i].partic[j].H = vertex[count++];
	      else
		workparticles[i].partic[j].H = particles[i].partic[j].H;

	      if(varinfo[i].partic[j][1].var)
		workparticles[i].partic[j].I = vertex[count++];
	      else
		workparticles[i].partic[j].I = particles[i].partic[j].I;

	      if(varinfo[i].partic[j][2].var)
		workparticles[i].partic[j].X = vertex[count++];
	      else
		workparticles[i].partic[j].X = particles[i].partic[j].X;

	      if(varinfo[i].partic[j][3].var)
		workparticles[i].partic[j].Y = vertex[count++];
	      else
		workparticles[i].partic[j].Y = particles[i].partic[j].Y;

	      if(varinfo[i].partic[j][4].var)
		workparticles[i].partic[j].Z = vertex[count++];
	      else
		workparticles[i].partic[j].Z = particles[i].partic[j].Z;

	      //Fixed parameters
	      workparticles[i].partic[j].E = particles[i].partic[j].E;
	      workparticles[i].partic[j].G = particles[i].partic[j].G;  
	      workparticles[i].partic[j].gic = particles[i].partic[j].gic;
	    }
	  // V-channel
	  else if(i == 19)
	    {
	      //Free parameters
	      if(varinfo[i].partic[j][0].var)
		workparticles[i].partic[j].G = vertex[count++];
	      else
		workparticles[i].partic[j].G = particles[i].partic[j].G;

	      if(varinfo[i].partic[j][1].var)
		workparticles[i].partic[j].H = vertex[count++];
	      else
		workparticles[i].partic[j].H = particles[i].partic[j].H;

	      //Fixed parameters
	      workparticles[i].partic[j].E = particles[i].partic[j].E;
	      workparticles[i].partic[j].I = particles[i].partic[j].I;
	      workparticles[i].partic[j].gic = particles[i].partic[j].gic;
	    }
	  // W-channel
	  else if(i == 20)
	    {
	      //Free parameters
	      if(varinfo[i].partic[j][0].var)
		workparticles[i].partic[j].G = vertex[count++];
	      else
		workparticles[i].partic[j].G = particles[i].partic[j].G;

	      if(varinfo[i].partic[j][1].var)
		workparticles[i].partic[j].H = vertex[count++];
	      else
		workparticles[i].partic[j].H = particles[i].partic[j].H;

	      //Fixed parameters
	      workparticles[i].partic[j].E = particles[i].partic[j].E;
	      workparticles[i].partic[j].I = particles[i].partic[j].I;
	      workparticles[i].partic[j].gic = particles[i].partic[j].gic;
	    }
	  

	} // end particle loop
      
      
      /* 
       * Make sure that the free parameters for the Born terms, if they occur,
       * are  nicely stored in the first 3 channels, if they occur.
       */
       if(i >= 2 && born_cc_used)
	{
	  count++;
	  born_cc_used = 0;
	} 

    } // end loop over diagrams


  /* ***********************************
   * Copy form factor cutoff information
   * *********************************** */

  /* Form factor info is stored in the (CLASSMAX)th cel */
  if(observ->hadronformfac) 
    {
      i = CLASSMAX;
      j = 0;

      // Update strong form factor cutoffs
      if(varinfo[i].partic[j][0].var)
	{
	  observ->ffac.born_cutoff = vertex[count++];
	  new_cutoff = 1;
	}

      if(varinfo[i].partic[j][1].var)
	{
	  observ->ffac.res_cutoff = vertex[count++];
	  new_cutoff = 1;
	}

      /* Update FormFactor objects in particles[],
       * if necessary */
      if(new_cutoff)
	{
	  update_strong_formfactor(observ,particles);
	  new_cutoff = 0;
	}

    }
      

  /* *************************
   * Copy all the obvious info
   * ************************* */

  // loop over all diagrams
  for(i=0; i< CLASSMAX; i++)
    {
      // nr. of particles
      workparticles[i].particount = particles[i].particount;
      
      // loop over all particles
      for(j=0; j<particles[i].particount; j++)
	{

	  // name of particle
	  strcpy(workparticles[i].partic[j].nickname, 
		 particles[i].partic[j].nickname);

	  // properties
	  workparticles[i].partic[j].mass = particles[i].partic[j].mass;      
	  workparticles[i].partic[j].width = particles[i].partic[j].width;
	  workparticles[i].partic[j].spin = particles[i].partic[j].spin;

	  // EM transition coefficients
	  workparticles[i].partic[j].r_kappa_n_p = 
	    particles[i].partic[j].r_kappa_n_p;
	  workparticles[i].partic[j].r_kappa_1_n_p = 
	    particles[i].partic[j].r_kappa_1_n_p;
	  workparticles[i].partic[j].r_kappa_2_n_p = 
	    particles[i].partic[j].r_kappa_2_n_p;

	  // gauge-invariant couplings
	  workparticles[i].partic[j].gic = 
	    particles[i].partic[j].gic;

	  // regge phase
	  workparticles[i].partic[j].regge_phase = 
	    particles[i].partic[j].regge_phase;
	  workparticles[i].partic[j].regge_phase_nonbase = 
	    particles[i].partic[j].regge_phase_nonbase;

	  // longitudinal coupling for resonances?
	  workparticles[i].partic[j].long_coupling = 
	    particles[i].partic[j].long_coupling;

	  // formfactor info
	  workparticles[i].partic[j].formfactorE = 
	    particles[i].partic[j].formfactorE;
	  workparticles[i].partic[j].formfactorG = 
	    particles[i].partic[j].formfactorG;
	  workparticles[i].partic[j].formfactorH = 
	    particles[i].partic[j].formfactorH;
	  workparticles[i].partic[j].formfactorI = 
	    particles[i].partic[j].formfactorI;
	}

      // Make sure that the masses/widths/charges of the three born terms are copied!
      if(i <= 2 &&  particles[i].particount == 0)
	{
	  strcpy(workparticles[i].partic[0].nickname,
		 particles[i].partic[0].nickname);
	  workparticles[i].partic[0].mass = particles[i].partic[0].mass;
	  workparticles[i].partic[0].width = particles[i].partic[0].width;
	  workparticles[i].partic[0].E = particles[i].partic[0].E;
	}


      /* If duality corrections to the Regge propagator are included,
       * make sure that the s-channel trajectory properties are copied.*/
      /* Obsolete:
	if(observ->reg.dual_corr)
	{
	  workparticles[i].traject.mass = particles[i].traject.mass;
	  workparticles[i].traject.sign = particles[i].traject.sign;
	  workparticles[i].traject.rel_sign = particles[i].traject.rel_sign;
	  workparticles[i].traject.r_slope = particles[i].traject.r_slope;
	  workparticles[i].traject.i_slope = particles[i].traject.i_slope;
	  workparticles[i].traject.i_intercept = 
	    particles[i].traject.i_intercept;
	  if(i == 0)
	    workparticles[i].trajectcount = particles[i].trajectcount;
	}
       */
	  
    } // end diagram loop
  
  return 0;
}
