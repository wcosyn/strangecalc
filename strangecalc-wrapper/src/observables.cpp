/*!
 * \file fitting.cpp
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
// The observable computation: photo-, electro- and kaon-capture observables at one kinematic point.

#include "fitting_internal.h"


/*!
 * Calculates one photoproduction observable in one kinematic point
 * based on the the info in the Data-struct and the Observable-struct.
 *
 * We can calculate different observables:
 * \verbatim
 datapoint->observable | Actual observable
 --------------------- | ------------------------------------------
 dcs                   | differential cross section
 tcs                   | total cross section
 rec                   | recoil polarization (P) (along y')
 pho                   | photon polarization (Sigma)
 tar                   | target polarization (T) (along y)
 c_x                   | beam(circ)-recoil polarization (along x)
 c_xp                  | beam(circ)-recoil polarization (along x')
 c_z                   | beam(circ)-recoil polarization (along z)
 c_zp                  | beam(circ)-recoil polarization (along z')
 o_x                   | beam(lin)-recoil polarization (along x)
 o_xp                  | beam(lin)-recoil polarization (along x')
 o_z                   | beam(lin)-recoil polarization (along z)
 o_zp                  | beam(lin)-recoil polarization (along z')
 b1^2                  | transversity amplitudes
 b2^2                  |        with - linear photon polarization
 b3^2                  |             - hyperon and nucleon polarized along y axis
 b4^2                  |               
 b1_R                  |
 b2_R                  |          ^2: norm
 b3_R                  |          _R: real part 
 b4_R                  |          _I: imaginary part
 b1_I                  |
 b2_I                  |
 b3_I                  |
 b4_I                  |
 H1^2                  | helicity amplitudes
 H2^2                  |
 H3^2                  |          ^2: norm
 H4^2                  |          _R: real part
 H1_R                  |          _I: imaginary part
 H2_R                  |
 H3_R                  |
 H4_R                  |
 H1_I                  |
 H2_I                  |
 H3_I                  |
 H4_I                  |
 \endverbatim
 *
 * Transversity amplitudes implementation:
 * \verbatim
 datapoint->observable | Actual observable
 --------------------- | ------------------
 diffcs                | differential cross section
 totcs                 | total cross section
 S                     | beam asymmetry
 T                     | target asymmetry
 P                     | recoil asymmetry
 C_x                   | beam(c)-recoil(x) asymmetry
 C_xp                  | beam(c)-recoil(x') asymmetry
 C_z                   | beam(c)-recoil(z) asymmetry
 C_zp                  | beam(c)-recoil(z') asymmetry
 O_x                   | beam(l)-recoil(x) asymmetry
 O_xp                  | beam(l)-recoil(x') asymmetry
 O_z                   | beam(l)-recoil(z) asymmetry
 O_zp                  | beam(l)-recoil(z') asymmetry
 E                     | beam(c)-target(z) asymmetry
 F                     | beam(c)-target(x) asymmetry
 G                     | beam(l)-target(z) asymmetry
 H                     | beam(l)-target(x) asymmetry
 T_x                   | target(x)-recoil(x) asymmetry
 T_xp                  | target(x)-recoil(x') asymmetry
 T_z                   | target(x)-recoil(z) asymmetry
 T_zp                  | target(x)-recoil(z') asymmetry
 L_x                   | target(z)-recoil(x) asymmetry
 L_xp                  | target(z)-recoil(x') asymmetry
 L_z                   | target(z)-recoil(z) asymmetry
 L_zp                  | target(z)-recoil(z') asymmetry
 \endverbatim
 *
 * Note: The z' axis is chosen along the kaon momentum (drechsel convention).
 */
double calculate_photo_observable(Photo *datapoint, Observable *observ, Class *particles,
				  Class *particles_2, double w, double k, double costhk, double pk)
{
  double amplitude = 0.0;
  double asym = 0.0;
  double asym_x=0.0;
  double asym_z= 0.0;
  double unpol= 0.0;
  double mp =0.0;
  double mk =0.0;
  double my =0.0;
  int iang=0;
  double kincoeff, spinaver;
  double a_delta =0.0;
  TMatrixElement* matrixelement;

  /* Allocate the Born masses */
  allocate_born_masses(&mp,&mk,&my,observ->iso.isospin);

  // Set the observable specification for photoproduction !!
  observ->photoprod = 1;
  observ->electroprod = 0;
  observ->kaoncapture = 0;

  // Coeff for conversion from MeV^-2 to mubarn
  double convertcoeff = 197.32 * 197.32 * 1e4;  

  
  /* Calculate observable
   * -------------------- */

  // Fit to differential cross section data
  // --------------------------------------
  if(!strcmp(datapoint->observable, "dcs")) 
    {
      observ->photo.pol.nopol = 1;          // no polarization
      spinaver = spinaveraging(observ);     // spinaveraging
      kincoeff = kincoeff_photo(w, pk, mp); // kinematic coefficient
	      
      // Determine amplitude
      if (!observ->reg.t_and_u_channel)
	amplitude = determine_M2_photo(w, w,costhk, pk,particles, observ, datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  amplitude = determine_M2_photo(w, w, costhk, pk, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  amplitude = determine_M2_photo(w, w, costhk, pk, particles_2, observ, datapoint->label);
	}
      }
	      
      amplitude *= kincoeff * convertcoeff * spinaver;
	      
      // Conversion from dsigma / dOmega  --> dsigma / dt(u)
      if(datapoint->ds_dt || datapoint->ds_du) {
	// dOmega / dt(u) = 2*pi / (2*pk*k)
	// Factor 1e-6 since d sigma / dt(u) in (mub * GeV^-2).
	amplitude *= PI / ( pk * w * 1e-6 ); 
      }

      observ->photo.pol.nopol = 0;
    }

  // Fit to total cross section
  // --------------------------
  else if(!strcmp(datapoint->observable, "tcs"))
    {
      observ->photo.pol.nopol = 1;          // no polarization
      spinaver = spinaveraging(observ);     // spinaveraging
      kincoeff = kincoeff_photo(w, pk, mp); // kinematic coefficient
	      
      amplitude = 0; // reset amplitude
      
      // Set the stepsize for the integration
      observ->photo.kin.anglestep = 3;

      // Loop over angle
      for(iang=0; iang <= 180; iang += observ->photo.kin.anglestep)// #calculations = fl(180/anglestep)+1 = 61
	{
	  if(iang == 0 || iang >= 180) // fully fwd and bckwd bin have only half the width
	    a_delta = observ->photo.kin.anglestep / 2.0;
	  else
	    a_delta = observ->photo.kin.anglestep;
		  

	  if (!observ->reg.t_and_u_channel)
	    amplitude += determine_M2_photo(w, w, cos(iang*PI/180.0), pk, 
					    particles, observ, datapoint->label)
	      * (2 * PI) * sin(iang*PI/180.0) * a_delta * PI/180.0;

	  else {
	    if (cos(iang*PI/180.0) > 0.0 || datapoint->tch) {
	      observ->reg.t_channel = 1;
	      amplitude += determine_M2_photo(w, w, cos(iang*PI/180.0), pk, 
					      particles, observ, datapoint->label)
		* (2 * PI) * sin(iang*PI/180.0) * a_delta * PI/180.0;
	    }
	    else {
	      observ->reg.t_channel = 0;
	      amplitude += determine_M2_photo(w, w, cos(iang*PI/180.0), pk, 
					      particles_2, observ, datapoint->label)
		* (2 * PI) * sin(iang*PI/180.0) * a_delta * PI/180.0;
	    }
	  }
	  if (datapoint->label>=0) datapoint->label++;
	} // end loop over angle
	      	      
      amplitude *= kincoeff * convertcoeff * spinaver;
	      
      observ->photo.pol.nopol = 0;
    }

  // Fit to recoil polarization data
  // -------------------------------
  else if(!strcmp(datapoint->observable,"rec"))
    {
	observ->photo.pol.spol = 1;          // single polarization
	observ->photo.pol.sinpol.recpol = 1; // recoil polarization
		
	// Construct matrixelement for recoil polarization
	if (!observ->reg.t_and_u_channel)
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	else {
	  if (costhk > 0.0 || datapoint->tch) {
	    observ->reg.t_channel = 1;
	    matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	  }
	  else {
	    observ->reg.t_channel = 0;
	    matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	  }
	}
		
	// Calculate <g_5>
	spinaver =  spinaveraging(observ); // spinaveraging
	asym = determine_M2_photo_withME(matrixelement,observ);
	asym *= spinaver;   //  *kincoeff*convertcoeff;
		
	// Reset polarizations
	observ->photo.pol.spol = 0;
	observ->photo.pol.sinpol.recpol = 0;
	observ->photo.pol.nopol = 1;         // no polarization
		
	// Reconstruct matrixelement for unpolarized case
	updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
		
	// Calculate unpolarized cross section
	spinaver =  spinaveraging(observ);
	unpol = determine_M2_photo_withME(matrixelement,observ);
	unpol *= spinaver; //   *kincoeff*convertcoeff;
		
	// Determine asymmetry
	amplitude += 2*asym / unpol;
		
	// Reset everything
	observ->photo.pol.nopol = 0;
	release_matrixelement(matrixelement);

    }

  // Fit to photon polarization data
  // -------------------------------
  else if(!strcmp(datapoint->observable,"pho"))
    {
      observ->photo.pol.spol = 1;          // single polarization
      observ->photo.pol.sinpol.phopol = 1; // photon polarization

      // Construct matrixelement for photon polarization
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }

      // Calculate <g_5>
      spinaver = spinaveraging(observ);
      asym = determine_M2_photo_withME(matrixelement, observ);
      asym *= spinaver; // *kincoeff*convertcoeff
	      
      // Reset polarizations
      observ->photo.pol.spol = 0;
      observ->photo.pol.sinpol.phopol = 0;
      observ->photo.pol.nopol = 1;         // no polarization
	      
      // Reconstruct matrixelement for unpolarized case
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
      // Calculate unpolarized cross section
      spinaver = spinaveraging(observ);
      unpol = determine_M2_photo_withME(matrixelement, observ);
      unpol *= spinaver; // *kincoeff*convertcoeff
	      
      // Determine asymmetry
      amplitude = asym / unpol;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Fit to target polarization data
  // ------------------------------- 
  else if(!strcmp(datapoint->observable, "tar"))
    {
      observ->photo.pol.spol = 1;          // single polarization
      observ->photo.pol.sinpol.tarpol = 1; // target polarization
		  
      // Construct matrixelement for target polarization
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }

      // Calculate <g_5>
      spinaver =  spinaveraging(observ);
      asym = determine_M2_photo_withME(matrixelement,observ);
      asym *= spinaver;   // *kincoeff*convertcoeff;

      // Reset polarizations
      observ->photo.pol.spol = 0;
      observ->photo.pol.sinpol.tarpol = 0;
      observ->photo.pol.nopol = 1;         // no polarization

      // Reconstruct matrixelement for unpolarized case
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
	      
      // Calculate unpolarized cross section
      spinaver =  spinaveraging(observ);
      unpol = determine_M2_photo_withME(matrixelement,observ);
      unpol *= spinaver; // *kincoeff*convertcoeff;
	      
      // Determine asymmetry
      amplitude = asym / unpol;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Fit to beam-recoil polarization data (along x)
  // -----------------------------------------------
  else if(!strcmp(datapoint->observable, "c_x"))
    {
      observ->photo.pol.dpol = 1;             // double polarization
      observ->photo.pol.doubpol.beamrec = 1;  // beam-recoil pol.
      observ->photo.pol.doubpol.circbeam = 1; // circular photons
      observ->photo.pol.doubpol.beamhel = 1;  // positive beam helicity
      observ->photo.pol.doubpol.x_barvec = 1; // hyperon pol. along x'
      observ->quant_axis_drechsel = 1;        // z' along kaon momentum
      observ->quant_axis_thesis = 0;

      // Construct matrixelement for beam-recoil polarization along x'
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }

      // Calculate <g_5^x+>
      spinaver =  spinaveraging(observ);
      asym_x = determine_M2_photo_withME(matrixelement,observ);
      asym_x *= spinaver;   // *kincoeff*convertcoeff;

      // Set polarization to hyperon along z'
      observ->photo.pol.doubpol.x_barvec = 0;
      observ->photo.pol.doubpol.z_barvec = 1;
	      
      // Reconstruct matrixelement for hyperon polarized along z'
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
	      
      // Calculate <g_5^z+>
      spinaver =  spinaveraging(observ);
      asym_z = determine_M2_photo_withME(matrixelement,observ);
      asym_z *= spinaver;   // *kincoeff*convertcoeff;

      // Reset polarizations
      observ->photo.pol.dpol = 0;            
      observ->photo.pol.doubpol.beamrec = 0; 
      observ->photo.pol.doubpol.circbeam = 0;
      observ->photo.pol.doubpol.beamhel = 0; 
      observ->photo.pol.doubpol.x_barvec = 0;
      observ->photo.pol.nopol = 1;         // no polarization

      // Reconstruct matrixelement for unpolarized case
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
	      
      // Calculate unpolarized cross section
      spinaver =  spinaveraging(observ);
      unpol = determine_M2_photo_withME(matrixelement,observ);
      unpol *= spinaver; // *kincoeff*convertcoeff;
	      
      // Determine asymmetry C_x = C_x' costh + C_z' sinth
      amplitude = 
	2 * (asym_x * costhk + asym_z * sqrt(1.0 - costhk*costhk)) / unpol;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Fit to beam-recoil polarization data (along z)
  // -----------------------------------------------
  else if(!strcmp(datapoint->observable, "c_z"))
    {
      observ->photo.pol.dpol = 1;             // double polarization
      observ->photo.pol.doubpol.beamrec = 1;  // beam-recoil pol.
      observ->photo.pol.doubpol.circbeam = 1; // circular photons
      observ->photo.pol.doubpol.beamhel = 1;  // positive beam helicity
      observ->photo.pol.doubpol.x_barvec = 1; // hyperon pol. along x'
      observ->quant_axis_drechsel = 1;        // z' along kaon momentum
      observ->quant_axis_thesis = 0;

      // Construct matrixelement for beam-recoil polarization along x'
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }

      // Calculate <g_5^x+>
      spinaver =  spinaveraging(observ);
      asym_x = determine_M2_photo_withME(matrixelement,observ);
      asym_x *= spinaver;   // *kincoeff*convertcoeff;

      // Set polarization to hyperon along z'
      observ->photo.pol.doubpol.x_barvec = 0;
      observ->photo.pol.doubpol.z_barvec = 1;
	      
      // Reconstruct matrixelement for hyperon polarized along z'
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
	      
      // Calculate <g_5^z+>
      spinaver =  spinaveraging(observ);
      asym_z = determine_M2_photo_withME(matrixelement,observ);
      asym_z *= spinaver;   // *kincoeff*convertcoeff;

      // Reset polarizations
      observ->photo.pol.dpol = 0;            
      observ->photo.pol.doubpol.beamrec = 0; 
      observ->photo.pol.doubpol.circbeam = 0;
      observ->photo.pol.doubpol.beamhel = 0; 
      observ->photo.pol.doubpol.x_barvec = 0;
      observ->photo.pol.nopol = 1;         // no polarization

      // Reconstruct matrixelement for unpolarized case
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
	      
      // Calculate unpolarized cross section
      spinaver =  spinaveraging(observ);
      unpol = determine_M2_photo_withME(matrixelement,observ);
      unpol *= spinaver; // *kincoeff*convertcoeff;
	      
      // Determine asymmetry C_z = -C_x' sinth + C_z' costh
      amplitude = 
	2 * (-1.0 * asym_x * sqrt(1.0 - costhk*costhk) + asym_z * costhk) / unpol;

      asym_x *= kincoeff_photo(w, pk, mp)*convertcoeff;
      asym_z *= kincoeff_photo(w, pk, mp)*convertcoeff;
      unpol *= kincoeff_photo(w, pk, mp)*convertcoeff;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Fit to beam-recoil polarization data (along x')
  // -----------------------------------------------
  else if(!strcmp(datapoint->observable, "c_xp"))
    {
      observ->photo.pol.dpol = 1;             // double polarization
      observ->photo.pol.doubpol.beamrec = 1;  // beam-recoil pol.
      observ->photo.pol.doubpol.circbeam = 1; // circular photons
      observ->photo.pol.doubpol.beamhel = 1;  // positive beam helicity
      observ->photo.pol.doubpol.x_barvec = 1; // hyperon pol. along x'
      observ->quant_axis_drechsel = 1;        // z' along kaon momentum
      observ->quant_axis_thesis = 0;

      // Construct matrixelement for beam-recoil polarization along x'
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }

      // Calculate <g_5^x+>
      spinaver =  spinaveraging(observ);
      asym_x = determine_M2_photo_withME(matrixelement,observ);
      asym_x *= spinaver;   // *kincoeff*convertcoeff;

      // Reset polarizations
      observ->photo.pol.dpol = 0;            
      observ->photo.pol.doubpol.beamrec = 0; 
      observ->photo.pol.doubpol.circbeam = 0;
      observ->photo.pol.doubpol.beamhel = 0; 
      observ->photo.pol.doubpol.x_barvec = 0;
      observ->photo.pol.nopol = 1;         // no polarization

      // Reconstruct matrixelement for unpolarized case
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
	      
      // Calculate unpolarized cross section
      spinaver =  spinaveraging(observ);
      unpol = determine_M2_photo_withME(matrixelement,observ);
      unpol *= spinaver; // *kincoeff*convertcoeff;
	      
      // Determine asymmetry
      amplitude = 2 * asym_x  / unpol;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Fit to beam-recoil polarization data (along z')
  // -----------------------------------------------
  else if(!strcmp(datapoint->observable, "c_zp"))
    {
      observ->photo.pol.dpol = 1;             // double polarization
      observ->photo.pol.doubpol.beamrec = 1;  // beam-recoil pol.
      observ->photo.pol.doubpol.circbeam = 1; // circular photons
      observ->photo.pol.doubpol.beamhel = 1;  // positive beam helicity
      observ->photo.pol.doubpol.z_barvec = 1; // hyperon pol. along z'
      observ->quant_axis_drechsel = 1;        // z' along kaon momentum
      observ->quant_axis_thesis = 0;

      // Construct matrixelement for beam-recoil polarization along z'
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }

      // Calculate <g_5^z+>
      spinaver =  spinaveraging(observ);
      asym_z = determine_M2_photo_withME(matrixelement,observ);
      asym_z *= spinaver;   // *kincoeff*convertcoeff;

      // Reset polarizations
      observ->photo.pol.dpol = 0;            
      observ->photo.pol.doubpol.beamrec = 0; 
      observ->photo.pol.doubpol.circbeam = 0;
      observ->photo.pol.doubpol.beamhel = 0; 
      observ->photo.pol.doubpol.z_barvec = 0;
      observ->photo.pol.nopol = 1;         // no polarization

      // Reconstruct matrixelement for unpolarized case
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
	      
      // Calculate unpolarized cross section
      spinaver =  spinaveraging(observ);
      unpol = determine_M2_photo_withME(matrixelement,observ);
      unpol *= spinaver; // *kincoeff*convertcoeff;
	      
      // Determine asymmetry
      amplitude = 2 * asym_z  / unpol;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Fit to beam-recoil polarization data (along x)
  // -----------------------------------------------
  else if(!strcmp(datapoint->observable, "o_x"))
    {
      observ->photo.pol.dpol = 1;             // double polarization
      observ->photo.pol.doubpol.beamrec = 1;  // beam-recoil pol.
      observ->photo.pol.doubpol.linbeam = 1;  // linear photons
      observ->photo.pol.doubpol.beamhel = 1;  // positive beam helicity
      observ->photo.pol.doubpol.x_barvec = 1; // hyperon pol. along x'
      observ->quant_axis_drechsel = 1;        // z' along kaon momentum
      observ->quant_axis_thesis = 0;

      // Construct matrixelement for beam-recoil polarization along x'
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }

      // Calculate <g_5^x+>
      spinaver =  spinaveraging(observ);
      asym_x = determine_M2_photo_withME(matrixelement,observ);
      asym_x *= spinaver;   // *kincoeff*convertcoeff;

      // Set polarization to hyperon along z'
      observ->photo.pol.doubpol.x_barvec = 0;
      observ->photo.pol.doubpol.z_barvec = 1;
	      
      // Reconstruct matrixelement for hyperon polarized along z'
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
	      
      // Calculate <g_5^z+>
      spinaver =  spinaveraging(observ);
      asym_z = determine_M2_photo_withME(matrixelement,observ);
      asym_z *= spinaver;   // *kincoeff*convertcoeff;

      // Reset polarizations
      observ->photo.pol.dpol = 0;            
      observ->photo.pol.doubpol.beamrec = 0; 
      observ->photo.pol.doubpol.linbeam = 0;
      observ->photo.pol.doubpol.beamhel = 0; 
      observ->photo.pol.doubpol.x_barvec = 0;
      observ->photo.pol.nopol = 1;         // no polarization

      // Reconstruct matrixelement for unpolarized case
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
	      
      // Calculate unpolarized cross section
      spinaver =  spinaveraging(observ);
      unpol = determine_M2_photo_withME(matrixelement,observ);
      unpol *= spinaver; // *kincoeff*convertcoeff;
	      
      // Determine asymmetry O_x = O_x' costh + O_z' sinth
      amplitude = 
	2 * (asym_x * costhk + asym_z * sqrt(1.0 - costhk*costhk)) / unpol;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Fit to beam-recoil polarization data (along z)
  // -----------------------------------------------
  else if(!strcmp(datapoint->observable, "o_z"))
    {
      observ->photo.pol.dpol = 1;             // double polarization
      observ->photo.pol.doubpol.beamrec = 1;  // beam-recoil pol.
      observ->photo.pol.doubpol.linbeam = 1;  // linear photons
      observ->photo.pol.doubpol.beamhel = 1;  // positive beam helicity
      observ->photo.pol.doubpol.x_barvec = 1; // hyperon pol. along x'
      observ->quant_axis_drechsel = 1;        // z' along kaon momentum
      observ->quant_axis_thesis = 0;

      // Construct matrixelement for beam-recoil polarization along x'
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }

      // Calculate <g_5^x+>
      spinaver =  spinaveraging(observ);
      asym_x = determine_M2_photo_withME(matrixelement,observ);
      asym_x *= spinaver;   // *kincoeff*convertcoeff;

      // Set polarization to hyperon along z'
      observ->photo.pol.doubpol.x_barvec = 0;
      observ->photo.pol.doubpol.z_barvec = 1;
	      
      // Reconstruct matrixelement for hyperon polarized along z'
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
	      
      // Calculate <g_5^z+>
      spinaver =  spinaveraging(observ);
      asym_z = determine_M2_photo_withME(matrixelement,observ);
      asym_z *= spinaver;   // *kincoeff*convertcoeff;

      // Reset polarizations
      observ->photo.pol.dpol = 0;            
      observ->photo.pol.doubpol.beamrec = 0; 
      observ->photo.pol.doubpol.linbeam = 0;
      observ->photo.pol.doubpol.beamhel = 0; 
      observ->photo.pol.doubpol.x_barvec = 0;
      observ->photo.pol.nopol = 1;         // no polarization

      // Reconstruct matrixelement for unpolarized case
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
	      
      // Calculate unpolarized cross section
      spinaver =  spinaveraging(observ);
      unpol = determine_M2_photo_withME(matrixelement,observ);
      unpol *= spinaver; // *kincoeff*convertcoeff;
	      
      // Determine asymmetry O_z = -O_x' sinth + O_z' costh
      amplitude = 
	2 * (-1.0 * asym_x * sqrt(1.0 - costhk*costhk) + asym_z * costhk) / unpol;

      asym_x *= kincoeff_photo(w, pk, mp)*convertcoeff;
      asym_z *= kincoeff_photo(w, pk, mp)*convertcoeff;
      unpol *= kincoeff_photo(w, pk, mp)*convertcoeff;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Fit to beam-recoil polarization data (along x')
  // -----------------------------------------------
  else if(!strcmp(datapoint->observable, "o_xp"))
    {
      observ->photo.pol.dpol = 1;             // double polarization
      observ->photo.pol.doubpol.beamrec = 1;  // beam-recoil pol.
      observ->photo.pol.doubpol.linbeam = 1;  // linear photons
      observ->photo.pol.doubpol.beamhel = 1;  // positive beam helicity
      observ->photo.pol.doubpol.x_barvec = 1; // hyperon pol. along x'
      observ->quant_axis_drechsel = 1;        // z' along kaon momentum
      observ->quant_axis_thesis = 0;

      // Construct matrixelement for beam-recoil polarization along x'
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }

      // Calculate <g_5^x+>
      spinaver =  spinaveraging(observ);
      asym_x = determine_M2_photo_withME(matrixelement,observ);
      asym_x *= spinaver;   // *kincoeff*convertcoeff;

      // Reset polarizations
      observ->photo.pol.dpol = 0;            
      observ->photo.pol.doubpol.beamrec = 0; 
      observ->photo.pol.doubpol.linbeam = 0;
      observ->photo.pol.doubpol.beamhel = 0; 
      observ->photo.pol.doubpol.x_barvec = 0;
      observ->photo.pol.nopol = 1;         // no polarization

      // Reconstruct matrixelement for unpolarized case
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
	      
      // Calculate unpolarized cross section
      spinaver =  spinaveraging(observ);
      unpol = determine_M2_photo_withME(matrixelement,observ);
      unpol *= spinaver; // *kincoeff*convertcoeff;
	      
      // Determine asymmetry
      amplitude = 2 * asym_x  / unpol;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Fit to beam-recoil polarization data (along z')
  // -----------------------------------------------
  else if(!strcmp(datapoint->observable, "o_zp"))
    {
      observ->photo.pol.dpol = 1;             // double polarization
      observ->photo.pol.doubpol.beamrec = 1;  // beam-recoil pol.
      observ->photo.pol.doubpol.linbeam = 1;  // linear photons
      observ->photo.pol.doubpol.beamhel = 1;  // positive beam helicity
      observ->photo.pol.doubpol.z_barvec = 1; // hyperon pol. along z'
      observ->quant_axis_drechsel = 1;        // z' along kaon momentum
      observ->quant_axis_thesis = 0;

      // Construct matrixelement for beam-recoil polarization along z'
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }

      // Calculate <g_5^z+>
      spinaver =  spinaveraging(observ);
      asym_z = determine_M2_photo_withME(matrixelement,observ);
      asym_z *= spinaver;   // *kincoeff*convertcoeff;

      // Reset polarizations
      observ->photo.pol.dpol = 0;            
      observ->photo.pol.doubpol.beamrec = 0; 
      observ->photo.pol.doubpol.linbeam = 0;
      observ->photo.pol.doubpol.beamhel = 0; 
      observ->photo.pol.doubpol.z_barvec = 0;
      observ->photo.pol.nopol = 1;         // no polarization

      // Reconstruct matrixelement for unpolarized case
      updateSpinDependencies_matrixelement(matrixelement, &(datapoint->label));
	      
      // Calculate unpolarized cross section
      spinaver =  spinaveraging(observ);
      unpol = determine_M2_photo_withME(matrixelement,observ);
      unpol *= spinaver; // *kincoeff*convertcoeff;
	      
      // Determine asymmetry
      amplitude = 2 * asym_z  / unpol;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Transversity amplitudes b_i and a_i (normalized)
  // -----------------------------------------------------
  else if((datapoint->observable[0] == 'b' || datapoint->observable[0] == 'a')
	  && string(datapoint->observable).length() == 4)
    {
      int index = ((int)datapoint->observable[1]) - 48;
      
      if(index >= 1 && index <= 4)
	{
	  int option;

	  if(datapoint->observable[2] == '^' && datapoint->observable[3] == '2')
	    option = 0;
	  else if(datapoint->observable[2] == '_' && datapoint->observable[3] == 'R')
	    option = 1;
	  else if(datapoint->observable[2] == '_' && datapoint->observable[3] == 'I')
	    option = 2;
	  else
	    goto error;
	  
	  observ->photo.pol.nopol = 1; // no polarization
	  
	  // Determine matrixelement
	  if (!observ->reg.t_and_u_channel)
	    matrixelement = 
	      construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	  else {
	    if (costhk > 0.0 || datapoint->tch) {
	      observ->reg.t_channel = 1;
	      matrixelement = 
		construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	    }
	    else {
	      observ->reg.t_channel = 0;
	      matrixelement = 
		construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	    }
	  }
	  
	  double amp[2];

	  if(datapoint->observable[0] == 'b')
	    get_transversity_amplitude(matrixelement, amp, index);
	  else
	    {

	      double a[4][2], norm = 0.;
	
	      for(int i = 0; i < 4; i++)
		{
		  get_transversity_amplitude(matrixelement, a[i], i + 1);
		  norm += (pow(a[i][0], 2) + pow(a[i][1], 2));
		}

	      norm = sqrt(norm);

	      amp[0] = a[index - 1][0]/norm;
	      amp[1] = a[index - 1][1]/norm;
	    }
	  
	  // Determine amplitude
	  if(option == 0)
	    amplitude = amp[0]*amp[0] + amp[1]*amp[1];
	  else if(option == 1)
	    amplitude = amp[0];
	  else if(option == 2)
	    amplitude = amp[1];
	  
	  // Reset everything
	  observ->photo.pol.nopol = 0;
	  release_matrixelement(matrixelement);
	}
      else
	goto error;
    }

  // Helicity amplitudes H_i
  // -----------------------------------------------------
  else if((datapoint->observable[0] == 'H' || datapoint->observable[0] == 'h')
	  && string(datapoint->observable).length() == 4)
    {
      int index = ((int)datapoint->observable[1]) - 48;
      
      if(index >= 1 && index <= 4)
	{
	  int option;

	  if(datapoint->observable[2] == '^' && datapoint->observable[3] == '2')
	    option = 0;
	  else if(datapoint->observable[2] == '_' && datapoint->observable[3] == 'R')
	    option = 1;
	  else if(datapoint->observable[2] == '_' && datapoint->observable[3] == 'I')
	    option = 2;
	  else
	    goto error;
	  
	  observ->photo.pol.dpol = 1;
	  observ->photo.pol.doubpol.z_barvec = 1;
	  observ->quant_axis_thesis = 1;
	  observ->photo.pol.doubpol.circbeam = 1;
	  
	  // Determine matrixelement
	  if (!observ->reg.t_and_u_channel)
	    matrixelement = 
	      construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	  else {
	    if (costhk > 0.0 || datapoint->tch) {
	      observ->reg.t_channel = 1;
	      matrixelement = 
		construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	    }
	    else {
	      observ->reg.t_channel = 0;
	      matrixelement = 
		construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	    }
	  }
	  
	  double amp[2];

	  if(datapoint->observable[0] == 'H')
	    get_helicity_amplitude(matrixelement, amp, index);
	  else
	    {

	      double h[4][2], norm = 0.;
	
	      for(int i = 0; i < 4; i++)
		{
		  get_helicity_amplitude(matrixelement, h[i], i + 1);
		  norm += (pow(h[i][0], 2) + pow(h[i][1], 2));
		}

	      norm = sqrt(norm);

	      amp[0] = h[index - 1][0]/norm;
	      amp[1] = h[index - 1][1]/norm;
	    }
	  
	  // Determine amplitude
	  if(option == 0)
	    amplitude = amp[0]*amp[0] + amp[1]*amp[1];
	  else if(option == 1)
	    amplitude = amp[0];
	  else if(option == 2)
	    amplitude = amp[1];
	  
	  // Reset everything
	  observ->photo.pol.nopol = 0;
	  observ->photo.pol.dpol = 0;
	  observ->photo.pol.doubpol.z_barvec = 0;
	  observ->quant_axis_thesis = 0;
	  observ->photo.pol.doubpol.circbeam = 0;
	  release_matrixelement(matrixelement);
	}
      else
	goto error;
    }

  // Differential cross section
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "diffcs"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization
      kincoeff = kincoeff_photo(w, pk, mp);

      int i;
      double amp[4][2];

      amplitude = 0.;
	  
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  amplitude += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude *= kincoeff * convertcoeff / 4.;
	      
      // Conversion from dsigma / dOmega  --> dsigma / dt(u)
      if(datapoint->ds_dt || datapoint->ds_du) {
	// dOmega / dt(u) = 2*pi / (2*pk*k)
	// Factor 1e-6 since d sigma / dt(u) in (mub * GeV^-2).
	amplitude *= PI / ( pk * w * 1e-6 ); 
      }
	  
      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Total cross section
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "totcs"))
    {
      observ->photo.pol.nopol = 1;          // no polarization
      spinaver = spinaveraging(observ);     // spinaveraging
      kincoeff = kincoeff_photo(w, pk, mp); // kinematic coefficient
	      
      amplitude = 0; // reset amplitude
      
      // Set the stepsize for the integration
      observ->photo.kin.anglestep = 3;

      int i;
      double amp[4][2];
      amplitude = 0.;

      // Loop over angle
      for(iang=0; iang <= 180; iang += observ->photo.kin.anglestep)// #calculations = fl(180/anglestep)+1 = 61
	{
	  if(iang == 0 || iang >= 180) // fully fwd and bckwd bin have only half the width
	    a_delta = observ->photo.kin.anglestep / 2.0;
	  else
	    a_delta = observ->photo.kin.anglestep;
		  
	  if (!observ->reg.t_and_u_channel)
	    matrixelement = construct_matrixelement(w,w,cos(iang*PI/180.0),pk,particles,observ,datapoint->label);

	  else {
	    if (cos(iang*PI/180.0) > 0.0 || datapoint->tch) {
	      observ->reg.t_channel = 1;
	      matrixelement = construct_matrixelement(w,w,cos(iang*PI/180.0),pk,particles,observ,datapoint->label);
	    }
	    else {
	      observ->reg.t_channel = 0;
	      matrixelement = construct_matrixelement(w,w,cos(iang*PI/180.0),pk,particles_2,observ,datapoint->label);
	    }
	  }
	  
	  for(i = 0; i < 4; i++)
	    {
	      get_transversity_amplitude(matrixelement, amp[i], i + 1);
	      amplitude += (pow(amp[i][0],2) + pow(amp[i][1],2))
		*2*PI*sin(iang*PI/180.0)*a_delta*PI/180.0;
	    }


	  if (datapoint->label>=0) datapoint->label++;
	} // end loop over angle
	      	      
      amplitude *= kincoeff * convertcoeff * spinaver;
	      
      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Single asymmetries (S,T,P)
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "S") ||
	  !strcmp(datapoint->observable, "T") ||
	  !strcmp(datapoint->observable, "P"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization

      int 
	obs = ((int)datapoint->observable[0]) - 80,
	index = 5./12.*obs*obs - 23./12.*obs + 2.,
	posIndex[3][2] = {{0,1},{0,3},{0,2}}; 
	  
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	  
      int i;
      double amp[4][2], norm = 0.;

      amplitude = 0.;
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  amplitude += (i == posIndex[index][0] || i == posIndex[index][1] ? 1. : -1.)
	    *(pow(amp[i][0],2) + pow(amp[i][1],2));
	  norm += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude /= norm;
	  
      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Beam-recoil asymmetry C_x(')
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "C_x") ||
	  !strcmp(datapoint->observable, "C_xp"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization
      
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	  
      int i;
      double amp[4][2], norm = 0.;

      amplitude = 0.;
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  norm += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude = (datapoint->observable[3] != 'p' ? 
		   // C_x
		   2.*(amp[0][0]*amp[3][1] - amp[0][1]*amp[3][0] +
		       amp[1][0]*amp[2][1] - amp[1][1]*amp[2][0])
		   :
		   // C_x'
		   costhk*
		   2.*(amp[0][0]*amp[3][1] - amp[0][1]*amp[3][0] +
		       amp[1][0]*amp[2][1] - amp[1][1]*amp[2][0]) -
		   sqrt(1. - costhk*costhk)*
		   2.*(amp[0][0]*amp[3][0] + amp[0][1]*amp[3][1] -
		       amp[1][0]*amp[2][0] - amp[1][1]*amp[2][1]));

      amplitude /= norm;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Beam-recoil asymmetry C_z(')
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "C_z") ||
	  !strcmp(datapoint->observable, "C_zp"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization
      
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	  
      int i;
      double amp[4][2], norm = 0.;

      amplitude = 0.;
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  norm += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude = (datapoint->observable[3] != 'p' ? 
		   // C_z
		   2.*(amp[0][0]*amp[3][0] + amp[0][1]*amp[3][1] -
		      amp[1][0]*amp[2][0] - amp[1][1]*amp[2][1])
		   :
		   // C_z'
		   costhk*
		   2.*(amp[0][0]*amp[3][0] + amp[0][1]*amp[3][1] -
		       amp[1][0]*amp[2][0] - amp[1][1]*amp[2][1]) +
		   sqrt(1. - costhk*costhk)*
		   2.*(amp[0][0]*amp[3][1] - amp[0][1]*amp[3][0] +
		       amp[1][0]*amp[2][1] - amp[1][1]*amp[2][0]));

      amplitude /= norm;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Beam-recoil asymmetry O_x(')
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "O_x") ||
	  !strcmp(datapoint->observable, "O_xp"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization
      
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	  
      int i;
      double amp[4][2], norm = 0.;

      amplitude = 0.;
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  norm += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude = (datapoint->observable[3] != 'p' ? 
		   // O_x
		   2.*(amp[0][0]*amp[3][0] + amp[0][1]*amp[3][1] +
		       amp[1][0]*amp[2][0] + amp[1][1]*amp[2][1])
		   :
		   // O_x'
		   costhk*
		   2.*(amp[0][0]*amp[3][0] + amp[0][1]*amp[3][1] +
		       amp[1][0]*amp[2][0] + amp[1][1]*amp[2][1]) -
		   sqrt(1. - costhk*costhk)*
		   2.*(amp[0][1]*amp[3][0] - amp[0][0]*amp[3][1] +
		       amp[1][0]*amp[2][1] - amp[1][1]*amp[2][0]));

      amplitude /= norm;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Beam-recoil asymmetry O_z(')
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "O_z") ||
	  !strcmp(datapoint->observable, "O_zp"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization
      
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	  
      int i;
      double amp[4][2], norm = 0.;

      amplitude = 0.;
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  norm += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude = (datapoint->observable[3] != 'p' ? 
		   // O_z
		   2.*(amp[0][1]*amp[3][0] - amp[0][0]*amp[3][1] +
		       amp[1][0]*amp[2][1] - amp[1][1]*amp[2][0])
		   :
		   // O_z'
		   costhk*
		   2.*(amp[0][1]*amp[3][0] - amp[0][0]*amp[3][1] +
		       amp[1][0]*amp[2][1] - amp[1][1]*amp[2][0]) +
		   sqrt(1. - costhk*costhk)*
		   2.*(amp[0][0]*amp[3][0] + amp[0][1]*amp[3][1] +
		       amp[1][0]*amp[2][0] + amp[1][1]*amp[2][1]));

      amplitude /= norm;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Beam-target asymmetry E
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "E"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization
      
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	  
      int i;
      double amp[4][2], norm = 0.;

      amplitude = 0.;
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  norm += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude = 2.*(amp[0][0]*amp[2][0] + amp[0][1]*amp[2][1] -
		       amp[1][0]*amp[3][0] - amp[1][1]*amp[3][1]);

      amplitude /= norm;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Beam-target asymmetry F
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "F"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization
      
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	  
      int i;
      double amp[4][2], norm = 0.;

      amplitude = 0.;
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  norm += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude = 2.*(amp[0][0]*amp[2][1] - amp[0][1]*amp[2][0] +
		      amp[1][0]*amp[3][1] - amp[1][1]*amp[3][0]);

      amplitude /= norm;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Beam-target asymmetry G
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "G"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization
      
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	  
      int i;
      double amp[4][2], norm = 0.;

      amplitude = 0.;
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  norm += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude = -2.*(amp[0][1]*amp[2][0] - amp[0][0]*amp[2][1] +
		       amp[1][0]*amp[3][1] - amp[1][1]*amp[3][0]);

      amplitude /= norm;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Beam-target asymmetry H
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "H"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization
      
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	  
      int i;
      double amp[4][2], norm = 0.;

      amplitude = 0.;
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  norm += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude = 2.*(amp[0][0]*amp[2][0] + amp[0][1]*amp[2][1] +
		      amp[1][0]*amp[3][0] + amp[1][1]*amp[3][1]);

      amplitude /= norm;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Target-recoil asymmetry T_x(')
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "T_x") ||
	  !strcmp(datapoint->observable, "T_xp"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization
      
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	  
      int i;
      double amp[4][2], norm = 0.;

      amplitude = 0.;
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  norm += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude = (datapoint->observable[3] != 'p' ? 
		   // T_x
		   2.*(amp[0][0]*amp[1][0] + amp[0][1]*amp[1][1] +
		       amp[2][0]*amp[3][0] + amp[2][1]*amp[3][1])
		   :
		   // T_x'
		   costhk*
		   2.*(amp[0][0]*amp[1][0] + amp[0][1]*amp[1][1] +
		       amp[2][0]*amp[3][0] + amp[2][1]*amp[3][1]) - 
		   sqrt(1. - costhk*costhk)*
		   2.*(amp[0][1]*amp[1][0] - amp[0][0]*amp[1][1] +
		       amp[2][1]*amp[3][0] - amp[2][0]*amp[3][1]));


      amplitude /= norm;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Target-recoil asymmetry T_z(')
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "T_z") ||
	  !strcmp(datapoint->observable, "T_zp"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization
      
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	  
      int i;
      double amp[4][2], norm = 0.;

      amplitude = 0.;
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  norm += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude = (datapoint->observable[3] != 'p' ? 
		   // T_z
		   2.*(amp[0][1]*amp[1][0] - amp[0][0]*amp[1][1] +
		       amp[2][1]*amp[3][0] - amp[2][0]*amp[3][1])
		   :
		   // T_z'
		   costhk*
		   2.*(amp[0][1]*amp[1][0] - amp[0][0]*amp[1][1] +
		       amp[2][1]*amp[3][0] - amp[2][0]*amp[3][1]) +
		   sqrt(1. - costhk*costhk)*
		   2.*(amp[0][0]*amp[1][0] + amp[0][1]*amp[1][1] +
		       amp[2][0]*amp[3][0] + amp[2][1]*amp[3][1]));

      amplitude /= norm;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Target-recoil asymmetry L_x(')
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "L_x") ||
	  !strcmp(datapoint->observable, "L_xp"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization
      
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	  
      int i;
      double amp[4][2], norm = 0.;

      amplitude = 0.;
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  norm += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude = (datapoint->observable[3] != 'p' ? 
		   // L_x
		   2.*(amp[0][0]*amp[1][1] - amp[0][1]*amp[1][0] +
		       amp[2][1]*amp[3][0] - amp[2][0]*amp[3][1])
		   :
		   // L_x'
		   costhk*
		   2.*(amp[0][0]*amp[1][1] - amp[0][1]*amp[1][0] +
		       amp[2][1]*amp[3][0] - amp[2][0]*amp[3][1]) -
		   sqrt(1. - costhk*costhk)*
		   2.*(amp[0][0]*amp[1][0] + amp[0][1]*amp[1][1] -
		       amp[2][0]*amp[3][0] - amp[2][1]*amp[3][1]));

      amplitude /= norm;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Target-recoil asymmetry L_z(')
  // -----------------------------------------------------
  else if(!strcmp(datapoint->observable, "L_z") ||
	  !strcmp(datapoint->observable, "L_zp"))
    {	  
      observ->photo.pol.nopol = 1; // no polarization
      
      // Determine matrixelement
      if (!observ->reg.t_and_u_channel)
	matrixelement = 
	  construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
      else {
	if (costhk > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles,observ,datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  matrixelement = 
	    construct_matrixelement(w,w,costhk,pk,particles_2,observ,datapoint->label);
	}
      }
	  
      int i;
      double amp[4][2], norm = 0.;

      amplitude = 0.;
	
      for(i = 0; i < 4; i++)
	{
	  get_transversity_amplitude(matrixelement, amp[i], i + 1);
	  norm += (pow(amp[i][0],2) + pow(amp[i][1],2));
	}

      amplitude = (datapoint->observable[3] != 'p' ? 
		   // L_z
		   2.*(amp[0][0]*amp[1][0] + amp[0][1]*amp[1][1] -
		       amp[2][0]*amp[3][0] - amp[2][1]*amp[3][1])
		   :
		   // L_z'
		   costhk*
		   2.*(amp[0][0]*amp[1][0] + amp[0][1]*amp[1][1] -
		       amp[2][0]*amp[3][0] - amp[2][1]*amp[3][1]) +
		   sqrt(1. - costhk*costhk)*
		   2.*(amp[0][0]*amp[1][1] - amp[0][1]*amp[1][0] +
		       amp[2][1]*amp[3][0] - amp[2][0]*amp[3][1]));

      amplitude /= norm;

      // Reset everything
      observ->photo.pol.nopol = 0;
      release_matrixelement(matrixelement);
    }

  // Error, datapoint->observable has not been implemented yet!!
  else {
  error:
    fprintf(stderr,"Observable '%s' is not defined in chifunc()!\n",
	    datapoint->observable);
  }

  return amplitude;
}


double calc_elec_obs_cos(double theta_k, void *params)
{
  struct Electro_observable *elec_obs = (struct Electro_observable *) params;
  double 
    theta_f = elec_obs->datapoint->theta_upper,
    theta_i = elec_obs->datapoint->theta_lower,
    theta_av = acos(elec_obs->datapoint->cos),
    acceptance;

  if(elec_obs->datapoint->cos_binaverage == 1)
    acceptance = 1./(theta_f - theta_i);
  else if(elec_obs->datapoint->cos_binaverage == 2)
    acceptance = (6.*(2.*theta_av - theta_f - theta_i)*theta_k
		  + 4.*(theta_f*theta_f + theta_i*theta_i + theta_f*theta_i) -
		  6.*theta_av*(theta_f + theta_i))/pow(theta_f - theta_i,3);
  
  return calculate_electro_observable(elec_obs->datapoint, elec_obs->observ,
				      elec_obs->workparticles, elec_obs->workparticles_2,
				      elec_obs->w, elec_obs->k, cos(theta_k), elec_obs->pk,
				      elec_obs->s,elec_obs->datapoint->phi,
				      elec_obs->datapoint->phiMin) * acceptance;
}

void is_physical_electro(double s, double t, double qsquared, double costheta_k, double pk, double ampli, short cos_ang)
{
  // Check if pk is physical
  if(pk < 0)
    {
      if (cos_ang)
  	printf("s=%lf  cos=%lf  qq=%lf   amp=%lf\n", s, costheta_k, qsquared, ampli);  
      else 
	printf("s=%lf  t=%lf  qq=%lf   amp=%lf\n", s, t, qsquared, ampli);
      error_exit("Data point not in the physical plane! (pk < 0)");
    }

  // Check if costheta_k is physical
  if(costheta_k > 1. || costheta_k < -1.) 
    {
      if (cos_ang)
	printf("s=%lf  cos=%lf  qq=%lf   amp=%lf\n", s, costheta_k, qsquared, ampli);  
      else 
	printf("s=%lf  t=%lf  qq=%lf   amp=%lf\n", s, t, qsquared, ampli);
      error_exit("Data point not in the physical plane! (|cos| > 1");
    }
}

/*!
 * Calculates one electroproduction observable in one kinematic point
 * based on the the info in the Data-struct and the Observable-struct.
 *
 * We can calculate different observables:
 * \verbatim
 datapoint->observable = diff_l
                         diff_t
                         diff_r_lt      
                         diff_t+l
                         diff_tt_unpol
                         diff_tl_unpol
                         diff_tl_epol
                         diff_tt_epol
                         diff_phi
                         diff_int
                         a_lu
                         induced_pol_y 
                         induced_pol_yp 
                         induced_pol_n 
                         induced_pol_yh
                         transf_pol_x  
                         transf_pol_xp 
                         transf_pol_t  
                         transf_pol_xh
                         transf_pol_z  
                         transf_pol_zp 
                         transf_pol_l  
                         transf_pol_zh 
 \endverbatim
 *
 * In case of a polarized hadron, one can choose different 
 * reference frames. Here we follow the notation of D.Carman's
 * notes:
 * \verbatim
 (x,y,z):    z along photon
             y perpendicular to electron plane
 (xp,yp,zp): zp along kaon
             yp perpendicular to hadron plane
 (l,t,n):    l along hyperon
             n perpendicular to hadron plane
 (xh,yh,zh): zh along photon
             yh perpendicular to hadron plane
 \endverbatim
 *
 */
double calculate_electro_observable(Electro *datapoint, Observable *observ, Class *particles,
				    Class *particles_2, double w, double k, double costheta_k,
				    double pk, double s, double phi, double phiMin)
{
  double calcpoint, sigma0;
  double spinaver, e_el_conv_fac, eps;
  double mp, mk, my;
  short e_L, TL_2;
  Response_func resp = {0};
  Response_func_calc respcalc;

  // Allocate the Born masses
  allocate_born_masses(&mp,&mk,&my,observ->iso.isospin);

  // Set the observable specification for electroproduction !!
  observ->electroprod = 1;
  observ->photoprod = 0;
  observ->kaoncapture = 0;

  // Determine the spinaveraging factor
  spinaver = spinaveraging(observ);

  // Some kinematics
  double qsquared = k*k - w*w;
  double wlab = (s + qsquared - mp*mp) / (2 * mp);
  double klab = sqrt(qsquared + wlab*wlab);

  /* determine front-factor convention 
   * --------------------------------- 
   * 0 -> e ds_L, sqrt(e(e+1)) ds_TL('), e_L = e k_lab^2 / Q^2
   * 1 -> e ds_L, sqrt(2e(e+1)) ds_TL('), e_L = e k_lab^2 / Q^2
   * 2 -> e_L ds_L, sqrt(2e_L(e+1)) ds_TL('), e_L = e omega^2 / Q^2
   * 3 -> e_L ds_L, sqrt(2e_L(e+1)) ds_TL('), e_L = e omega_lab^2 / Q^2
   */
  switch(datapoint->cs_convention) {
  case 0: 
    e_L = 0;
    e_el_conv_fac = klab * klab / qsquared;
    TL_2 = 0;
    break;
  case 1: 
    e_L = 0;
    e_el_conv_fac = klab * klab / qsquared;
    TL_2 = 1;
    break;
  case 2: 
    e_L = 1;
    e_el_conv_fac = wlab * wlab / qsquared;
    TL_2 = 1;
    break;
  case 3: 
    e_L = 1;
    e_el_conv_fac = w * w / qsquared;
    TL_2 = 1;
    break;
  default:
    error_exit("cs_convention for some datapoint not implemented!");
    break;
  }
	  

  /* Calculate observable
   * -------------------- 
   * For each observable it suffices to determine
   * a selection of response functions.
   * This info is passed to calc_response_func()
   * through 'respcalc'.
   *
   * The response functions are stored in 'resp'. Inside
   * this function the response functions are combined
   * to form 'calcpoint', which is then used to determine
   * the chisquared of this datapoint
   */
  respcalc.L = 0;
  respcalc.T = 0;
  respcalc.c_TT = 0;
  respcalc.c_TL = 0;
  respcalc.s_TT = 0;
  respcalc.s_TL = 0;
  respcalc.TT_pol = 0;
  respcalc.s_TL_pol = 0;
  respcalc.c_TL_pol = 0;
	  
  if(!strcmp(datapoint->observable, "diff_l"))
    {
      // We only need longitudinal responce
      respcalc.L = 1;
	      
      // Calculate resp.L
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Determine the observable
      calcpoint = resp.L *spinaver;
      
      // Choose correct convention
      if(e_L)
	calcpoint *= e_el_conv_fac;
	    
    } // end "diff_l" observable

  else if(!strcmp(datapoint->observable, "diff_t"))
    {
      // We only need the transverse response
      respcalc.T = 1;

      // Calculate resp.T
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }
	      
      // Determine the observable
      calcpoint = resp.T *spinaver;

    } // end "diff_t" observable

  else if(!strcmp(datapoint->observable, "diff_t+l"))
    {
      // We need transverse and longitudinal response
      respcalc.L = 1;
      respcalc.T = 1;

      // Calculate resp.T and resp.L
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Determine epsilon
      if (datapoint->beam_ener_input)
	eps = calc_epsilon(wlab, klab,
			   qsquared, datapoint->e_beam_ener);
      else
	eps = datapoint->eps; 
	      
      // Determine the observable
      calcpoint = ( resp.T + eps*resp.L ) *spinaver;

    } // end "diff_t+l" observable

  else if(!strcmp(datapoint->observable, "diff_r_lt"))
    {
      // We need transverse and longitudinal response
      respcalc.L = 1;
      respcalc.T = 1;

      // Calculate resp.T and resp.L
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }
      
      // Determine the observable
      calcpoint = resp.L / resp.T;

    } // end "diff_r_lt" observable

  else if(!strcmp(datapoint->observable, "diff_tt_unpol"))
    {
      // We need c^R_TT response
      respcalc.c_TT = 1;

      // Calculate resp.c_TT
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Determine the observable
      calcpoint = resp.c_TT *spinaver;

    } // end "diff_tt_unpol" observable

  else if(!strcmp(datapoint->observable, "diff_tl_unpol"))
    {
      // We need c^R_TT response
      respcalc.c_TL = 1;

      // Calculate resp.c_TL
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Determine the observable
      calcpoint = resp.c_TL *spinaver;

      // Choose correct convention
      if(e_L)
	calcpoint *= sqrt(e_el_conv_fac);
      if(TL_2)
	calcpoint /= sqrt(2);

    } // end "diff_tl_unpol" observable

  else if(!strcmp(datapoint->observable, "diff_tt_epol"))
    {
      // We need R_TT' response
      respcalc.TT_pol = 1;

      observ->elec.elec_pol = 1;

      // Calculate resp.TT_pol
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Determine the observable
      calcpoint = resp.TT_pol *spinaver;

    } // end "diff_tt_epol" observable

  else if(!strcmp(datapoint->observable, "diff_tl_epol"))
    {
      // We need s^R_TL' response
      respcalc.s_TL_pol = 1;

      observ->elec.elec_pol = 1;

      // Calculate resp.s_TL_pol
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Determine the observable
      calcpoint = resp.s_TL_pol *spinaver;

      // Choose correct convention
      if(e_L)
	calcpoint *= sqrt(e_el_conv_fac);
      if(TL_2)
	calcpoint /= sqrt(2);

    } // end "diff_tl_epol" observable

  else if(!strcmp(datapoint->observable, "diff_phi"))
    {
      // We need transverse, longitudinal, and unpolarized TT and TL response
      respcalc.L = 1;
      respcalc.T = 1;
      respcalc.c_TT = 1;
      respcalc.c_TL = 1;

      // Calculate resp.T, resp.L, resp.c_TT and resp.c_TL, 
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Determine epsilon
      if (datapoint->beam_ener_input)
	eps = calc_epsilon(wlab, klab,
			   qsquared, datapoint->e_beam_ener);
      else
	eps = datapoint->eps; 
	      
      // Determine the observable
      calcpoint = spinaver*(resp.T + eps*resp.L + eps*resp.c_TT*cos(2.*phi)
			    + sqrt(eps*(1. + eps))*resp.c_TL*cos(phi));

    } // end "diff_phi" observable

  else if(!strcmp(datapoint->observable, "diff_int"))
    {
      // We need transverse, longitudinal, and unpolarized TT and TL response
      respcalc.L = 1;
      respcalc.T = 1;
      respcalc.c_TT = 1;
      respcalc.c_TL = 1;

      // Calculate resp.T, resp.L, resp.c_TT and resp.c_TL, 
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Determine epsilon
      if (datapoint->beam_ener_input)
	eps = calc_epsilon(wlab, klab,
			   qsquared, datapoint->e_beam_ener);
      else
	eps = datapoint->eps; 

      // Determine the observable
      calcpoint = spinaver*
	((resp.T + eps*resp.L)*(phi - phiMin) 
	 + eps*resp.c_TT*(sin(2.*phi) - sin(2.*phiMin))/2.
	 + sqrt(eps*(1. + eps))*resp.c_TL*(sin(phi) - sin(phiMin)));

    } // end "diff_int" observable

  else if(!strcmp(datapoint->observable, "a_lu"))
    {
      // We need transverse, longitudinal and polarized TL response
      respcalc.L = 1;
      respcalc.T = 1;
      respcalc.s_TL_pol = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 0;    

      // Calculate resp.T, resp.L, resp.c_TT and resp.c_TL, 
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Determine epsilon
      if (datapoint->beam_ener_input)
	eps = calc_epsilon(wlab, klab,
			   qsquared, datapoint->e_beam_ener);
      else
	eps = datapoint->eps; 
	      
      // Determine the observable
      calcpoint = sqrt(eps*(1. - eps))*resp.s_TL_pol/(resp.T + eps*resp.L);

    } // end "a_l" observable

  else if(!strcmp(datapoint->observable, "induced_pol_yp") ||
	  !strcmp(datapoint->observable, "induced_pol_yh") ||
	  !strcmp(datapoint->observable, "induced_pol_n")  )
    {
      // Formula taken from Table 1 from Carman's notes:
      //
      //          R^{y'0}_T + \epsilon R^{y'0}_L
      // P^0_y' = ------------------------------
      //          R^{00}_T  + \epsilon R^{00}_L    -> sigma0

      // Determine epsilon
      if (datapoint->beam_ener_input)
	eps = calc_epsilon(wlab, klab,
			   qsquared, datapoint->e_beam_ener);
      else
	eps = datapoint->eps; 

      
      // Calculate resp.T and resp.L (without baryon polarization)
      respcalc.L = 1;
      respcalc.T = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Calculate sigma0
      sigma0 = ( resp.T + eps*resp.L );
      
	
      // Calculate resp.T and resp.L (with baryon polarization along y')
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 1;
      observ->elec.bar_pol.recpol = 1;
      observ->elec.bar_pol.y_pol = 1;
      observ->quant_axis_thesis = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Reset observ
      observ->elec.elec_pol = 0;
      observ->elec.baryon_pol = 0;
      observ->elec.bar_pol.recpol = 0;
      observ->elec.bar_pol.y_pol = 0;

      // Calculate observable
      calcpoint = ( resp.T + eps*resp.L ) / sigma0;


    } // end "induced_pol_(yp/yh/n)" observable


  else if(!strcmp(datapoint->observable, "induced_pol_y"))
    {
      // Formula taken from Table 2 from Carman's notes:
      //
      // P^0_y  = 1/2 * sqrt( eps( 1 + eps ) ) * 
      //
      //          s^R^{x'0}_TL costhkcm + c^R^{y'0}_TL + s^R^{z'0}_TL sinthkcm
      //          ------------------------------------------------------------
      //                         R^{00}_T  + \epsilon R^{00}_L            -> sigma0

      // Determine epsilon
      if (datapoint->beam_ener_input)
	eps = calc_epsilon(wlab, klab,
			   qsquared, datapoint->e_beam_ener);
      else
	eps = datapoint->eps; 

      
      // Calculate resp.T and resp.L (without baryon polarization)
      respcalc.L = 1;
      respcalc.T = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Calculate sigma0
      sigma0 = ( resp.T + eps*resp.L );
      
	
      // Calculate resp.s_TL (with hyperon polarization along x')
      respcalc.L = 0;
      respcalc.T = 0;
      respcalc.s_TL = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 1;
      observ->elec.bar_pol.recpol = 1;
      observ->elec.bar_pol.x_pol = 1;
      observ->quant_axis_thesis = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Temporary observable
      calcpoint = resp.s_TL * costheta_k;

      // Calculate resp.s_TL (with hyperon polarization along z')
      observ->elec.bar_pol.x_pol = 0;
      observ->elec.bar_pol.z_pol = 1;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Temporary observable
      calcpoint += resp.s_TL * sqrt( 1 - costheta_k * costheta_k );

      // Calculate resp.c_TL (with hyperon polarization along y')
      respcalc.s_TL = 0;
      respcalc.c_TL = 1;
      observ->elec.bar_pol.z_pol = 0;
      observ->elec.bar_pol.y_pol = 1;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Calculate the observable
      calcpoint += resp.c_TL;
      calcpoint *= sqrt(eps*(1+eps)) / sigma0 / 2.0;

      // Reset observ
      observ->elec.elec_pol = 0;
      observ->elec.baryon_pol = 0;
      observ->elec.bar_pol.recpol = 0;
      observ->elec.bar_pol.y_pol = 0;


    } // end "induced_pol_y" observable

  
  else if(!strcmp(datapoint->observable, "transf_pol_z") ||
	  !strcmp(datapoint->observable, "transf_pol_zh") )
    {
      // Formula taken from Table 2 from Carman's notes:
      //
      // P'_z   = sqrt( 1 - eps^2 ) * 
      //
      //          - R^{x'0}_TT' sinthkcm + R^{z'0}_TT' costhkcm
      //          ---------------------------------------------
      //                   R^{00}_T  + \epsilon R^{00}_L         -> sigma0

      // Determine epsilon
      if (datapoint->beam_ener_input)
	eps = calc_epsilon(wlab, klab,
			   qsquared, datapoint->e_beam_ener);
      else
	eps = datapoint->eps; 


      // Calculate resp.T and resp.L (without baryon polarization)
      respcalc.L = 1;
      respcalc.T = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Calculate sigma0
      sigma0 = ( resp.T + eps*resp.L );
      
	
      // Calculate resp.TT_pol (with hyperon polarization along x')
      respcalc.L = 0;
      respcalc.T = 0;
      respcalc.TT_pol = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 1;
      observ->elec.bar_pol.recpol = 1;
      observ->elec.bar_pol.x_pol = 1;
      observ->quant_axis_thesis = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Temporary observable
      calcpoint = -1.0 * resp.TT_pol * sqrt(1 - costheta_k*costheta_k);

      // Calculate resp.TT_pol (with hyperon polarization along z')
      observ->elec.bar_pol.x_pol = 0;
      observ->elec.bar_pol.z_pol = 1;
      observ->quant_axis_thesis = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Calculate the observable
      calcpoint += resp.TT_pol * costheta_k;
      calcpoint *= sqrt(1-eps*eps) / sigma0;

      // Reset observ
      observ->elec.elec_pol = 0;
      observ->elec.baryon_pol = 0;
      observ->elec.bar_pol.recpol = 0;
      observ->elec.bar_pol.z_pol = 0;

    } // end observable "transf_pol_(z/zh)"


  else if(!strcmp(datapoint->observable, "transf_pol_zp") ||
	  !strcmp(datapoint->observable, "transf_pol_l")  )
    {
      // Formula taken from Table 1 from Carman's notes:
      //
      //          sqrt(1 - eps^2)   R^{z'0}_TT'
      // P'_z'  = -----------------------------
      //          R^{00}_T  + \epsilon R^{00}_L   -> sigma0

      // Determine epsilon
      if (datapoint->beam_ener_input)
	eps = calc_epsilon(wlab, klab,
			   qsquared, datapoint->e_beam_ener);
      else
	eps = datapoint->eps; 


      // Calculate resp.T and resp.L (without baryon polarization)
      respcalc.L = 1;
      respcalc.T = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Calculate sigma0
      sigma0 = ( resp.T + eps*resp.L );
      
	
      // Calculate resp.TT_pol (with hyperon polarization along z')
      respcalc.L = 0;
      respcalc.T = 0;
      respcalc.TT_pol = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 1;
      observ->elec.bar_pol.recpol = 1;
      observ->elec.bar_pol.z_pol = 1;
      observ->quant_axis_thesis = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Calculate the observable
      calcpoint = sqrt(1-eps*eps) * resp.TT_pol / sigma0;
      if(!strcmp(datapoint->observable, "transf_pol_l"))
	calcpoint *= -1.0;

      // Reset observ
      observ->elec.elec_pol = 0;
      observ->elec.baryon_pol = 0;
      observ->elec.bar_pol.recpol = 0;
      observ->elec.bar_pol.z_pol = 0;

    } // end observable "transf_pol_(zp/l)"


  else if(!strcmp(datapoint->observable, "transf_pol_xp") ||
	  !strcmp(datapoint->observable, "transf_pol_t")  )
    {
      // Formula taken from Table 1 from Carman's notes:
      //
      //          sqrt(1 - eps^2)   R^{x'0}_TT'
      // P'_x'  = -----------------------------
      //          R^{00}_T  + \epsilon R^{00}_L   -> sigma0

      // Determine epsilon
      if (datapoint->beam_ener_input)
	eps = calc_epsilon(wlab, klab,
			   qsquared, datapoint->e_beam_ener);
      else
	eps = datapoint->eps; 


      // Calculate resp.T and resp.L (without baryon polarization)
      respcalc.L = 1;
      respcalc.T = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Calculate sigma0
      sigma0 = ( resp.T + eps*resp.L );
      
	
      // Calculate resp.TT_pol (with hyperon polarization along x')
      respcalc.L = 0;
      respcalc.T = 0;
      respcalc.TT_pol = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 1;
      observ->elec.bar_pol.recpol = 1;
      observ->elec.bar_pol.x_pol = 1;
      observ->quant_axis_thesis = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Calculate the observable
      calcpoint = sqrt(1-eps*eps) * resp.TT_pol / sigma0;
      if(!strcmp(datapoint->observable, "transf_pol_t"))
	calcpoint *= -1.0;

      // Reset observ
      observ->elec.elec_pol = 0;
      observ->elec.baryon_pol = 0;
      observ->elec.bar_pol.recpol = 0;
      observ->elec.bar_pol.x_pol = 0;

    } // end observable "transf_pol_(xp/t)"


  else if(!strcmp(datapoint->observable, "transf_pol_x"))
    {
      // Formula taken from Table 2 from Carman's notes:
      //
      // P'_x   = 1/2 * sqrt( eps( 1 - eps ) ) * 
      //
      //          c^R^{x'0}_TL' costhkcm - s^R^{y'0}_TL' + c^R^{z'0}_TL' sinthkcm
      //          ---------------------------------------------------------------
      //                             R^{00}_T  + \epsilon R^{00}_L        -> sigma0

      // Determine epsilon
      if (datapoint->beam_ener_input)
	eps = calc_epsilon(wlab, klab,
			   qsquared, datapoint->e_beam_ener);
      else
	eps = datapoint->eps; 

      
      // Calculate resp.T and resp.L (without baryon polarization)
      respcalc.L = 1;
      respcalc.T = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Calculate sigma0
      sigma0 = ( resp.T + eps*resp.L );
      
	
      // Calculate resp.c_TL_pol (with hyperon polarization along x')
      respcalc.L = 0;
      respcalc.T = 0;
      respcalc.c_TL_pol = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 1;
      observ->elec.bar_pol.recpol = 1;
      observ->elec.bar_pol.x_pol = 1;
      observ->quant_axis_thesis = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Temporary observable
      calcpoint = resp.c_TL_pol * costheta_k;

      // Calculate resp.c_TL_pol (with hyperon polarization along z')
      observ->elec.bar_pol.x_pol = 0;
      observ->elec.bar_pol.z_pol = 1;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Temporary observable
      calcpoint += resp.c_TL_pol * sqrt( 1 - costheta_k * costheta_k );

      // Calculate resp.s_TL_pol (with hyperon polarization along y')
      respcalc.c_TL_pol = 0;
      respcalc.s_TL_pol = 1;
      observ->elec.bar_pol.z_pol = 0;
      observ->elec.bar_pol.y_pol = 1;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Calculate the observable
      calcpoint -= resp.s_TL_pol;
      calcpoint *= sqrt(eps*(1-eps)) / sigma0 / 2.0;

      // Reset observ
      observ->elec.elec_pol = 0;
      observ->elec.baryon_pol = 0;
      observ->elec.bar_pol.recpol = 0;
      observ->elec.bar_pol.y_pol = 0;


    } // end "transf_pol_x" observable


  else if(!strcmp(datapoint->observable, "transf_pol_xh"))
    {
      // Formula taken from Table 3 from Carman's notes:
      //
      // P'_xh  = sqrt( 1 - eps^2 ) * 
      //
      //          R^{x'0}_TT' costhkcm + R^{z'0}_TT' sinthkcm
      //          -------------------------------------------
      //                 R^{00}_T  + \epsilon R^{00}_L         -> sigma0

      // Determine epsilon
      if (datapoint->beam_ener_input)
	eps = calc_epsilon(wlab, klab,
			   qsquared, datapoint->e_beam_ener);
      else
	eps = datapoint->eps; 


      // Calculate resp.T and resp.L (without baryon polarization)
      respcalc.L = 1;
      respcalc.T = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ,datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Calculate sigma0
      sigma0 = ( resp.T + eps*resp.L );
      
	
      // Calculate resp.TT_pol (with hyperon polarization along x')
      respcalc.L = 0;
      respcalc.T = 0;
      respcalc.TT_pol = 1;
      observ->elec.elec_pol = 1;
      observ->elec.baryon_pol = 1;
      observ->elec.bar_pol.recpol = 1;
      observ->elec.bar_pol.x_pol = 1;
      observ->quant_axis_thesis = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Temporary observable
      calcpoint = resp.TT_pol * costheta_k;

      // Calculate resp.TT_pol (with hyperon polarization along z')
      observ->elec.bar_pol.x_pol = 0;
      observ->elec.bar_pol.z_pol = 1;
      observ->quant_axis_thesis = 0;
      if (!observ->reg.t_and_u_channel)
	calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			   s, mp, particles, observ, datapoint->label);
      else {
	if (costheta_k > 0.0 || datapoint->tch) {
	  observ->reg.t_channel = 1;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles, observ, datapoint->label);
	}
	else {
	  observ->reg.t_channel = 0;
	  calc_response_func(&resp, &respcalc, w, k, costheta_k, pk,
			     s, mp, particles_2, observ, datapoint->label);
	}
      }

      // Calculate the observable
      calcpoint += resp.TT_pol * sqrt(1 - costheta_k*costheta_k);
      calcpoint *= sqrt(1-eps*eps) / sigma0;

      // Reset observ
      observ->elec.elec_pol = 0;
      observ->elec.baryon_pol = 0;
      observ->elec.bar_pol.recpol = 0;
      observ->elec.bar_pol.z_pol = 0;

    } // end observable "transf_pol_xh"


  else
    {
      fprintf(stderr,"Error in calculate_electro_observable():\nObservable of type '%s' not implemented!\n\n",datapoint->observable);
      exit(1);
    }


  //  If needed, conversion from dsigma / dOmega --> dsigma / dt.
  if(datapoint->ds_dt && !string(datapoint->observable).substr(0, 4).compare("diff"))
    calcpoint *=  PI * 1e6 / ( pk * k); // dOmega / dt = 2*pi / (2*pk*k)


  return calcpoint;
}

/*!
 * Calculates one kaon capture observable in one kinematic point
 * based on the the info in the Data-struct and the Observable-struct.
 *
 * We can calculate different observables:
 * \verbatim
 datapoint->observable = bran        branching ratio for stopped kaons
                         dcs         differential cross section
                         tcs         total cross section
                         ptcs        partial total cross section
 \endverbatim
 */
double calculate_kaoncap_observable(Kaoncap *datapoint, Observable *observ, Class *particles,
				    Class *particles_2, double w, double k, double costhk, double pk)
{
  double amplitude = 0.0;  // stays 0 for unknown observables (was uninitialized)
  double pseudopot;
  double mp, mk, my;
  int iang, no_intervals;
  double kincoeff, spinaver;
  double a_delta, angb, ange, anglestep, ang;
  
  /* kaon capture calculations require isospin 11 or 12 */
  if(datapoint->iso != 11 && datapoint->iso != 12) {
    fprintf(stderr,"ERROR in calculate_kaoncap_observable(..): ");
    fprintf(stderr,"kaon capture calculations require isospin channel 11 or 12!\n");
    exit(1);
  }
  observ->iso.isospin = datapoint->iso;

  /* Allocate the Born masses */
  allocate_born_masses(&mp,&mk,&my,observ->iso.isospin);

  // Set the observable specification for kaon capture !!
  observ->photoprod = 0;
  observ->electroprod = 0;
  observ->kaoncapture = 1;

  // Coeff for conversion from MeV^-2 to mubarn
  double convertcoeff = 197.32 * 197.32 * 1e4;  

  
  /* Calculate observable
   * -------------------- */

  // Fit to branching ratio for stopped kaons
  // ----------------------------------------
  if(!strcmp(datapoint->observable, "bran")) 
    {
      observ->photo.pol.nopol = 1;          // no polarization (for the photon)
      observ->kaoncapture = 1;
      observ->kaoncap.stoppedkaon = 1;
      observ->photoprod = 0;
      observ->electroprod = 0;
      
      spinaver = spinaveraging(observ);

      /* stopped kaons ==> pk=0 */
      pk = 0.0;

      /* photon energy (lab frame is com. frame because pk = 0) */      
      w = 0.5 * ( mk+mp-my*my/(mk+mp) );

      /* (K^- p) pseudo-potential according to Burkhardt et al. */
      pseudopot = 560.0;

      /* Kinematical coefficient for ratio decay widths */
      kincoeff = PI * w / (2.0 * pseudopot * mp * mk * (mp + mk));
      amplitude = determine_M2_photo(w, w, 1, pk, particles, observ, datapoint->label);
      
      /* Calculate ratio of decay width in (MeV fm)^-3 */
      amplitude *= kincoeff * spinaver * pow(197.32,3);
    }

  // Fit to differential cross section data
  // --------------------------------------
  else if(!strcmp(datapoint->observable, "diffcs")) 
    {
      observ->photo.pol.nopol = 1;          // no polarization
      spinaver = spinaveraging(observ);     // spinaveraging
      kincoeff = kincoeff_kaoncap(w, pk, mp, mk); // kinematic coefficient
	      
      // Determine amplitude
      amplitude = determine_M2_photo(w, w, costhk, pk, particles, observ, datapoint->label);
      
      // For testing purposes, now OK (TVC20090205)
      //printf("%lf\t%lf\t%lf\t\n", datapoint->pk, datapoint->cos, amplitude);

      amplitude *= kincoeff * convertcoeff * spinaver;
      
      observ->photo.pol.nopol = 0;
    }

  // Fit to total cross section
  // --------------------------
  else if(!strcmp(datapoint->observable, "ptcs") ||
	  !strcmp(datapoint->observable, "totcs"))
    {
      observ->photo.pol.nopol = 1;          // no polarization
      spinaver = spinaveraging(observ);     // spinaveraging
      kincoeff = kincoeff_kaoncap(w, pk, mp, mk); // kinematic coefficient
	      
      amplitude = 0.; // reset amplitude
      
      /*
       * In the case of the 2001 analysis, the available data for the
       * kaon capture process is from Crystal Ball (dissertation from
       * Phaisangittisakul). In the analysis, only partial total
       * cross sections were presented where the summation was done
       * over: -0.8 < cos(theta) < 0.8 
       * The switch observ->kaoncap.partialtotcs tells us whether to 
       * integrate over the interval [-0.8,0.8] for costhk, or over the
       * full interval [-1,1].
       * The interval for costhk to be integrated over is specified in the
       * datapoint->cosmin and ->cosmax variables.
       */

      /* cosmax gives upper limit for costhk, but lower limit for theta-angle */
      if(!strcmp(datapoint->observable, "ptcs"))
	{
	  angb = acos(datapoint->cosmax)*180.0/PI; /* lower angle in degrees */
	  ange = acos(datapoint->cosmin)*180.0/PI; /* upper angle in degrees */
	}
      else /* for tcs */
	{
	  angb = 0.0;
	  ange = 180.0;
	}
      no_intervals = 100;
      anglestep = (ange-angb)/no_intervals;

      // Loop over angle
      for (iang = 0; iang <= no_intervals; iang++) // #calculations *= no_intervals+1  = 101
	{
	  /* simple trapezium rule */
	  if (iang == 0 || iang == no_intervals)
	    a_delta = anglestep / 2.0;
	  else
	    a_delta = anglestep;

	  ang = PI/180.0*(angb + (double) iang * (ange - angb)/no_intervals);
	  
	  amplitude += determine_M2_photo(w, w, cos(ang), pk,
					  particles, observ,datapoint->label)
	      * (2 * PI) * sin(ang) * a_delta * PI/180.0;
	  if (datapoint->label>=0) datapoint->label++;
	} // end loop over angle
	      	      

      amplitude *= kincoeff * convertcoeff * spinaver;
      
      observ->photo.pol.nopol = 0;
    }
  
  // Error, datapoint->observable has not been implemented yet!!
  else {
    fprintf(stderr,"Observable '%s' is not defined in chifunc()!\n",
	    datapoint->observable);
  }
  
  return amplitude;
}
