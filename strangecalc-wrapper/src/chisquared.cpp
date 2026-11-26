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

#include "checked_io.h"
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
// Chi-squared of a parameter set against the datasets, and the parameter bookkeeping (varinfo, particle tables).

#include "fitting_internal.h"



/*! 
 * Determine which variables are allowed to vary and which have 
 * to be static. If a variable is allowed to vary, it can be a free 
 * parameter or a bound one. For the latter, determine the limits.
 */
int get_variable_info(Varinfo varinfo[], Class particles[], 
		      Observable* observ)
{
  int i, j, k, match, nr_par;
  char dump[DUMP_SIZE], classlabel[7], tmpnickname[4], ans[4],
    varfile[MAX_LOCATION_STRING], iso[2];
  FILE* ifp;


  // Open varinfo.* file
  strcpy(varfile, observ->inFolder);
  strcat(varfile, "numinput/varinfo.");
  iso[0] = observ->iso.iso_base + 48;
  iso[1] = '\0';
  strcat(varfile, iso);
  
  ifp = fopen(varfile, "r");
  if(ifp == NULL)
    error_exit("Error in opening varinfo-file!!\n");
  
    
  // Dump the header of the varinfo-file.
  char line[BUFFER_SIZE];
  SC_FGETS(line, BUFFER_SIZE, ifp);
  SC_FGETS(line, BUFFER_SIZE, ifp);

  // Read the class label
  SC_FSCANF(ifp, "%6s", classlabel);

  /* Scroll the varinfo file until all info is stored */
  while(strcmp(classlabel, "cutoff"))
    {
      i = findclassindex(classlabel[0]);
      
      match = 0;
	
      // read nickname
      SC_FSCANF(ifp, "%3s", tmpnickname);
      
      // When particles of this class are present in coupl.iso.*, proceed
      if(particles[i].particount != 0)
	{
	  // Look for the corresponding particle(tmpnickname) in particles[]
	  for(j = 0; j < particles[i].particount && !match; j++)
	    if(!strcmp(particles[i].partic[j].nickname,tmpnickname)) 
	      {
		match = 1;
		nr_par = get_nr_par(i);
		
		  
		for(k = 0; k < nr_par; k++)
		  {
		    SC_FSCANF(ifp, "%3s", ans);
		    // fixed parameter
		    if(!strcmp(ans, "x"))
		      varinfo[i].partic[j][k].var = 0;
		    // unbound parameter
		    else if(!strcmp(ans, "f,n"))
		      {
			varinfo[i].partic[j][k].var = 1;
			varinfo[i].partic[j][k].bound = 0;
			varinfo[i].partic[j][k].low = 0;
			varinfo[i].partic[j][k].up = 0;
		      }
		    // free parameter within limits
		    else if(!strcmp(ans, "f,l"))
		      {
			varinfo[i].partic[j][k].var = 1;
			varinfo[i].partic[j][k].bound = 1;

			SC_FSCANF(ifp, "%lf%lf", 
			       &varinfo[i].partic[j][k].low,
			       &varinfo[i].partic[j][k].up);
		      }
		    else
		      error_exit("Error in varinfo file.\n");		
		  }
	      } 
	  
	  // Could not find particle with tmpnickname in particles[i]
	  if(!match)
	    {
	      fprintf(stderr, "Problem with class %c:\n", findclasslabel(i));
	      fprintf(stderr, "match = %d, particount[%d] = %d\nnickname in varinfo: %s\n", match, 
		      i, particles[i].particount, tmpnickname);
	      fprintf(stderr, "nickname in coupl.iso: %s\n", particles[i].partic[0].nickname);
	      error_exit("No matching \"coupl.iso.#\" and \"varinfo\" files!!!\n");
	    }

	} // end "particles[i].particount != 0"


      // No particles of this class present in coupl.iso.*
      else
	error_exit("No matching \"coupl.iso.#\" and \"varinfo\" files!\n");

      SC_FSCANF(ifp, "%6s", classlabel);
    }

  /* 
   * After the particle information, the formfactor information is stored 
   * in the (CLASSMAX)th cel of the varinfo array.
   */

  i = CLASSMAX;

  for(k=0; k < 2; k++)
    {

      // dump "cutoff" (only second time)
      if(k != 0)
	SC_FSCANF(ifp, "%99s", dump);
      
      // dump "born:" or "res:"
      SC_FSCANF(ifp, "%99s%3s", dump, ans);
  	  

      // fixed parameter
      if(!strcmp(ans, "x"))
	varinfo[i].partic[0][k].var = 0;
      // unbound parameter
      else if(!strcmp(ans, "f,n"))
	{
	  varinfo[i].partic[0][k].var = 1;
	  varinfo[i].partic[0][k].bound = 0;
	}
      // free parameter within limits
      else if(!strcmp(ans, "f,l"))
	{
	  varinfo[i].partic[0][k].var = 1;
	  varinfo[i].partic[0][k].bound = 1;

	  SC_FSCANF(ifp, "%lf%lf", 
		 &varinfo[i].partic[0][k].low,
		 &varinfo[i].partic[0][k].up);
	  
	}
      else
	error_exit("Error in varinfo file.\n");		
    }

  fclose(ifp);

  return 0;
}



/*!
 * This function calculates the chi squared. 
 */
double chifunc(double* vertex,Class** particles, 
	       Varinfo varinfo[], Observable* observ, 
	       Data** datapoints, int datacount[])
{
  int i, j, iso, modifdatacount=0;
  double chisquared=0.0;
  
  Class* workparticles = NULL;
  Class* workparticles_2 = NULL;

  modifdatacount = 0;
  chisquared = 0;

  /*
   * If chi squared has to be calculated over different isospin 
   * channels, this is done first on the base set (represented
   * by the vertex[] array, this is isospin channel 1 or 2) and 
   * afterwards over the other channels.
   */ 
  
  for(j = 0; j < observ->iso.nr_iso_channels; j++)
    {      

      /* Determine the isospin channel under investigation */

      iso = observ->iso.iso_channel[j];
      observ->iso.isospin = iso;
 
      workparticles = (Class*) calloc(CLASSMAX, sizeof(Class));
      if(workparticles == NULL)
	error_exit("Error during allocation of workparticles\n");

      workparticles_2 = (Class*) calloc(CLASSMAX, sizeof(Class));
      if(workparticles_2 == NULL)
	error_exit("Error during allocation of workparticles\n");
      
      
      /* 
       * The vertex[] array is coupled in the workparticles[] structure.
       * In the case of a simple chi square calculation, vertex == NULL, 
       * particles[] is copied in workparticles[]. 
       */

      if(vertex != NULL)
	insertvertex(workparticles, particles[iso], varinfo, observ, vertex);
      else 
	copyparticles(workparticles, particles[iso],observ);

      /* for now, workparticles = workparticles_2 */
      copyparticles(workparticles_2, workparticles,observ);


      /*
       * Transform coupling constants to correct isospin channel
       */
      if (observ->regge && observ->reg.t_and_u_channel)
	{
	  observ->reg.t_channel = 1;
	  change_coupling_constants(workparticles, observ,observ->iso.isospin);
	  
	  observ->reg.t_channel = 0;
	  change_coupling_constants(workparticles_2, observ,observ->iso.isospin);
	}
      else
	change_coupling_constants(workparticles, observ,observ->iso.isospin);
      
      //fprintparticspec(stdout,workparticles, *observ);

              
      modifdatacount += datacount[iso]; /* this variable will include the 
					 * weight of the polarization 
					 * observables */
      
      for(i=0; i<datacount[iso]; i++)
	{
	  /*
	   * Here, the selection for a photoproduction or an electroproduction
	   * data point is made. 
	   */
	     
	  if(datapoints[iso][i].photo_prod)
	    {
	      chisquared += photo_chi(datapoints[iso][i].photo, workparticles, workparticles_2, 
				      observ,&modifdatacount);
	    }
	  else if(datapoints[iso][i].electro_prod)
	    {
	      chisquared += electro_chi(datapoints[iso][i].elec, workparticles,
					workparticles_2, 
					observ,&modifdatacount);
	    }
	  else if(datapoints[iso][i].kaoncapture)
	    {
	      /*
	      printf("Do not trust chi-squared calculations with rad.cap. data\n");
	      */
	      chisquared += kaoncap_chi(datapoints[iso][i].kaoncap,workparticles, 
					workparticles_2, observ,&modifdatacount);
	    }

	} // end loop over datapoints

      

      /* Clean up the "workparticles", if necessary. */

      free(workparticles);
      free(workparticles_2);
        
    } // end loop over isospin channels


  
  /* Return chi square per degree of freedom (= number of data points) */
  return chisquared / (modifdatacount*1.0);



}




int copyparticles(Class workparticles[], Class particles[], Observable* observ)
{
  

  int i,j;
  

  for(i=0; i< CLASSMAX; i++)
    {
      workparticles[i].particount = particles[i].particount;
      
      for(j=0; j< PARTICLEMAX; j++)
	{
	  // name of particle
	  strcpy(workparticles[i].partic[j].nickname, 
		 particles[i].partic[j].nickname);

	  // properties
	  workparticles[i].partic[j].mass = particles[i].partic[j].mass;      
	  workparticles[i].partic[j].width = particles[i].partic[j].width;
	  workparticles[i].partic[j].spin = particles[i].partic[j].spin;

	  // coupling constants
	  workparticles[i].partic[j].E = particles[i].partic[j].E;
	  workparticles[i].partic[j].G = particles[i].partic[j].G;
	  workparticles[i].partic[j].H = particles[i].partic[j].H;
	  workparticles[i].partic[j].I = particles[i].partic[j].I;
	  workparticles[i].partic[j].J = particles[i].partic[j].J;
	  workparticles[i].partic[j].X = particles[i].partic[j].X;
	  workparticles[i].partic[j].Y = particles[i].partic[j].Y;
	  workparticles[i].partic[j].Z = particles[i].partic[j].Z;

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
      
      /* 
       * Make sure that the masses of the three born terms are
       * copied!
       */
      
      if(i <= 2 &&  particles[i].particount == 0)
	workparticles[i].partic[0].mass = particles[i].partic[0].mass;      



      /* 
       * If duality corrections to the Regge propagator are included,
       * make sure that the s-channel trajectory properties are copied.
       */

      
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
	 
    }
  
  return 0;
}

/*!
 * This function returns the chi^2 if "datapoint" is a photoproduction point.
 */
double photo_chi(Photo datapoint, Class* workparticles, Class* workparticles_2, 
		 Observable* observ, int* modifdatacount)
{
  int weight;
  double energy, w, pk;
  double ampli=0.0, tmpampli=0.0, sumampli=0.0, chisquared=0.0;
  double gridnum, realgridnum=0.0, e_delta;
  double mp, mk, my;
  
  /* Allocate the Born masses */
  allocate_born_masses(&mp,&mk,&my,observ->iso.isospin);
  
  gridnum = get_gridnum(observ->fit.narrow_grid, datapoint.observable);
  
  /* If there is only one energy, emax was put = emin in the
   * getdatastructure() function. In which case we need
   * to omit the for-loop construction. */   
  if(datapoint.emax >  datapoint.emin)  // Determine the step size
    e_delta = (datapoint.emax - datapoint.emin) / gridnum; //#calculations = gridnum+1
  else {  // no averaging will be done!
    e_delta = 10.; 
  }

  
  // Loop over energy inside bin
  for(energy = datapoint.emin; 
      energy < datapoint.emax + 2.0; energy += e_delta)
    {
      // Conversion from lab to c.m. energy (necessary in calculations)
      lorentztrans_photo(energy, &w, mp);      
      
      // Calculation of the (three vector) momentum of the kaon.
      pk = construct_pk(w, w, mp, mk, my);
      

      // Test whether pk is physical
      if(pk <= 0.0) 
	{
	  fprintf(stderr,"A datapoint of type '%s' lies outside the physical region!\n\n",datapoint.observable);
	  exit(1);
	}

      // If pk is physical, proceed...
      else
	{
	  // Calculate the appropriate observable
	  tmpampli = calculate_photo_observable(&datapoint,observ,workparticles,
						workparticles_2,w,w,datapoint.cos,pk);
	  
	  // Add observable to bin-total
	  sumampli += tmpampli; 
	  
	  // Count gridpoints (realgridnum can be different from gridnum!)
	  realgridnum += 1;

	} // end pk = physical
	
	if (datapoint.label>=0)  datapoint.label++; // increment it either way, because we have already taken into consideration gridnum points
	
    } // end loop in energy-bin

  // Average observable 
  ampli = sumampli / realgridnum;
  
  
  // General check for unphysical behavior. !
  if(ampli < 0.0 && (!strcmp(datapoint.observable, "diffcs") || 
		     !strcmp(datapoint.observable, "totcs")))
    {      
      fprintf(stderr, "Error: neg. modulus !!\n");
      fprintf(stderr, "(energy = %f;  costheta = %f)\n", datapoint.emin, 
	      datapoint.cos);
      fprintparticspec(stderr, workparticles, *observ);
      exit(1);
    }

  weight = 1;
  
  /* weight procedure according to 
     H.Thom, Phys.Rev. 151, 1322 (1966). */ 
  
  // Polarization observables
  if( !strcmp ( datapoint.observable, "P" ) ||
  !strcmp ( datapoint.observable, "S" ) ||
  !strcmp ( datapoint.observable, "T" ) ||
  !strcmp ( datapoint.observable, "C_x" ) ||
      !strcmp ( datapoint.observable, "C_xp") ||
      !strcmp ( datapoint.observable, "C_z" ) ||
      !strcmp ( datapoint.observable, "C_zp") ||
      !strcmp ( datapoint.observable, "O_x" ) ||
      !strcmp ( datapoint.observable, "O_xp") ||
      !strcmp ( datapoint.observable, "O_z" ) ||
      !strcmp ( datapoint.observable, "O_zp") )
    {
      if(observ->fit.polweight != 0)
	weight *= observ->fit.polweight;
      else
	error_exit("error in polarization weight!!\n");
    }

  // Multiple isospin channels
  if(observ->iso.nr_iso_channels > 1)
    weight *= observ->fit.isoWeight[datapoint.iso];
  
  // Calculate the chi^2:
  chisquared = weight* pow(((ampli - datapoint.ampli) / datapoint.error), 2);
    
  /* According to the weight procedure, the total number of degrees of freedom
   * has to increase. */
  (*modifdatacount) += weight - 1;

  observ->photoprod = 0;
  
  return chisquared;
}

/*!
 * This function returns the chi^2 if "datapoint" is an electroproduction 
 * point.
 */
double electro_chi(Electro datapoint, Class* workparticles, Class* workparticles_2, Observable* observ, int* modifdatacount)
{
  int weight;
  double mp, mk, my;
  double w, wlab, k, klab, pk, costheta_k;
  double s, t, qsquared;
  double calcpoint, chisquared;
  
  // Allocate the Born masses
  allocate_born_masses(&mp,&mk,&my,observ->iso.isospin);

  // Define kinematic variables of the datapoint
  s = datapoint.s; // Energy
  qsquared = datapoint.qsquared; // Q^2
  if(datapoint.cos_ang) // Angle
    costheta_k = datapoint.cos;
  else
    t = datapoint.t;
   
  // The virtual photon energy and momentum are calculated in lab frame
  wlab = (s + qsquared - mp*mp) / (2 * mp);
  klab = sqrt(qsquared + wlab*wlab);
	
  // Transform virtual photon energy and momentum from lab to c.m. frame.
  lorentztrans_electro(wlab, &w, klab, &k, mp);
  
  // "pk" is constructed out of the mass relation in the c.m. frame
  pk = construct_pk(w, k, mp, mk, my);

  // Calculate "costheta_k" or "t"
  if (datapoint.cos_ang)
    t = mk*mk - qsquared - 2 * (sqrt(mk*mk + pk*pk) * w - pk * k * costheta_k);
  else
    costheta_k = (t + qsquared + 2 * sqrt(mk*mk + pk*pk) * w - mk*mk) / 
      ( 2 * pk * k);

  // Check if "pk" and "costheta_k" are physical
  is_physical_electro(s, t, qsquared, costheta_k, pk, datapoint.ampli, datapoint.cos_ang);

  // Calculate electro observable
  if(datapoint.cos_binaverage > 0)
    {
      double result, error;
      gsl_function F;
      gsl_integration_workspace *ws = gsl_integration_workspace_alloc(1000);
      struct Electro_observable elec_obs = {&datapoint, observ, workparticles,
					    workparticles_2, w, k, pk, s};
      F.function = &calc_elec_obs_cos;
      F.params = &elec_obs;

      gsl_integration_qag(&F, datapoint.theta_lower, datapoint.theta_upper, 0,
		      1e-3, 1000, 1, ws, &result, &error);
      gsl_integration_workspace_free(ws);
      
      calcpoint = result;
    }
  else
    calcpoint = calculate_electro_observable(&datapoint,observ,workparticles,
					     workparticles_2,w,k,costheta_k,
					     pk,s,datapoint.phi,datapoint.phiMin);
 
  /* weight procedure according to 
     H.Thom, Phys.Rev. 151, 1322 (1966). */ 
  weight = 1;
	  
  // Polarization observables
  if( !strcmp ( datapoint.observable, "P" ) ||
      !strcmp ( datapoint.observable, "S" ) ||
      !strcmp ( datapoint.observable, "T" ))
    {
      if(observ->fit.polweight != 0)
	weight *= observ->fit.polweight;
      else
	error_exit("error in polarization weight!!\n");
    }	  
	  
  // Multiple isospin channels
  if(observ->iso.nr_iso_channels > 1)
    weight *= observ->fit.isoWeight[datapoint.iso];
	  
  // Calculate the chi^2:
  chisquared = weight*pow(((calcpoint - datapoint.ampli) / 
			   datapoint.error), 2);
  
  // According to the weight procedure, the total number of degrees 
  // of freedom has to increase.
  (*modifdatacount) += weight - 1;


  // reset observ
  observ->electroprod = 0;
	  
  return chisquared;
}

/*! Returns the chi^2 if "datapoint" is a radiative kaon capture observable.
 */
double kaoncap_chi(Kaoncap datapoint, Class* workparticles, Class* workparticles_2, 
		   Observable* observ, int* modifdatacount)
{
  int weight, ipklab;
  double w, pk, pklab;
  double ampli=0.0, tmpampli=0.0, sumampli=0.0, chisquared=0.0;
  double gridnum, realgridnum=0.0;
  double mp, mk, my;
  
  /* Allocate the Born masses */
  allocate_born_masses(&mp,&mk,&my,observ->iso.isospin);
  
  gridnum = get_gridnum(observ->fit.narrow_grid, datapoint.observable);

  /* If there is only one kaon momentum, err_pk was put = 0.0 in the
   * getdatastructure() function. In which case
   * the for-loop construction is only run through once. */   

  // Loop over pklab inside bin
  for(ipklab = 0; ipklab < gridnum; ipklab++) // #calculations = gridnum
    {
      pklab = datapoint.pk + datapoint.err_pk*((2.0*ipklab+1.0)/gridnum-1.0);

      // Conversion from lab to c.m. kaon momentum (necessary in calculations)
      lorentztrans_kaon(pklab, &pk, mp, mk);      
      
      // Calculation of the photon energy in com. frame.
      w = construct_w(pklab, mp, mk, my);
      
      // Test whether pk and w are physical
      if(pk < 0.0 || w <= 0.0) 
	{
	  fprintf(stderr,"A datapoint of type '%s' lies outside the physical region!\n\n",datapoint.observable);
	  exit(1);
	}

      // If pk is physical, proceed...
      else
	{
	  // Calculate the appropriate observable
	  tmpampli = calculate_kaoncap_observable(&datapoint,observ,workparticles,
						  workparticles_2,w,w,datapoint.cos,pk);
	  
	  // Add observable to bin-total
	  sumampli += tmpampli; 
	  
	  // Count gridpoints (realgridnum can be different from gridnum!)
	  realgridnum += 1;

	} // end pk = physical
	
	if (datapoint.label>=0) datapoint.label++; // increment it either way, because we have already taken into consideration gridnum points

    } // end loop in energy-bin

  // Average observable 
  ampli = sumampli / realgridnum;
  
  
  // General check for unphysical behavior. !
  if(ampli < 0.0 && (!strcmp(datapoint.observable, "diffcs") || 
		     !strcmp(datapoint.observable, "totcs") || 
		     !strcmp(datapoint.observable, "ptcs")))
    {      
      fprintf(stderr, "Error: neg. modulus !!\n");
      fprintf(stderr, "(pklab = %f;  costheta = %f)\n", datapoint.pk, 
	      datapoint.cos);
      fprintparticspec(stderr, workparticles, *observ);
      exit(1);
    }

  weight = 1;
  
  /* weight procedure according to 
     H.Thom, Phys.Rev. 151, 1322 (1966). */ 
  
  // Multiple isospin channels
  if(observ->iso.nr_iso_channels > 1)
    weight *= observ->fit.isoWeight[datapoint.iso];
  
  // Calculate the chi^2:
  chisquared = weight* pow(((ampli - datapoint.ampli) / datapoint.error), 2);

  // For testing purposes, now OK (TVC20090205)
  //printf("%lf\t%lf\t%lf\t%lf\n", datapoint.pk, datapoint.cos, ampli, datapoint.ampli);
  //printf("%lf\t%lf\t%lf\n", datapoint.pk, datapoint.cos, ampli);
    
  /* According to the weight procedure, the total number of degrees of freedom
   * has to increase. */
  (*modifdatacount) += weight - 1;

  observ->kaoncapture = 0;
  
  return chisquared;
}

///! Determine how many parameters are free
int get_nr_par(int classindex)
{
  // Born+A channels
  if(classindex >= 0 && classindex <= 3)
    return 1;
  // B- and C-channel
  else if(classindex >= 4 && classindex <= 5)
    return 2;
  // D,E,F,G-channel
  else if(classindex >= 6 && classindex <= 9)
    return 1;
  // H,I,J,L-channel
  else if(classindex >= 10 && classindex <= 13)
    return 5;
  // M,N,O,Q-channel
  else if(classindex >= 14 && classindex <= 17)
    return 5; // no more off-shell couplings for spin 5/2 particles!
  // R-channel
  else if(classindex == 18)
    return 5;
  // V-channel
  else if(classindex == 19)
    return 2;
  // W-channel
  else if(classindex == 20)
    return 2;

  else 
    fprintf(stderr,"Error in get_nr_par(int class_index): %d has not been defined.",classindex);
    exit(1);
}

/*!
 * Sometimes there are large error bars for the energy 
 * in the datafile. In those cases, we calculate an averaged 
 * value over the energy interval. "gridnum" determines how narrow
 * this averaging procedure is.
 * 
 * We allow two sizes of the grid. A narrow and a wide one. This option
 * has to be specified before the fitting procedure or a chi squared 
 * calculation is started.*/
double get_gridnum(int narrow_grid, char* observable)
{
  if(narrow_grid) // Narrow grid
  {
    if(!strcmp(observable, "diffcs"))
      return 9.0; /* diff. cross sec. */
    else if(!strcmp(observable, "totcs"))
      return 1.0; /* tot. cross sec. */
    else if(!strcmp(observable, "P"))
      return 9.0; /* rec. pol. */
    else if(!strcmp(observable, "S"))
      return 10.0; /* pho. pol. */

  }
  else // Wide grid
  { 
    if(!strcmp(observable, "diffcs"))
      return 2.0; /* diff. cross sec. */
    else if(!strcmp(observable, "totcs"))
      return 1.0; /* tot. cross sec. */
    else if(!strcmp(observable, "P"))
      return 2.0; /* rec. pol. */
    else if(!strcmp(observable, "S"))
      return 2.0; /* pho. pol. */
  }
  // non-grid-specific  
//   if(!strcmp(observable, "T"))
//     return 1.0; /* tar. pol. */
//   else if(!strcmp(observable, "C_x"))
//     return 1.0; /* beam-rec. pol. */
//   else if(!strcmp(observable, "C_z"))
//     return 1.0; /* beam-rec. pol. */
//   //kaoncapture-specific:
//   else if(!strcmp(observable, "ptcs"))
//     return 1.0; /* partial tot. cross sec. */
//   else if(!strcmp(observable, "bran"))
//     return 1.0; /* branching ratio for stopped kaon,
// 	    no grid necessary, but put here for completeness. */
  return 1.0; // default
    
}

int setlabels(Data** datapoints, int* datacount, Observable* observ)
{
  int ilabel= 0;
  int iso, d;
  for (iso=1; iso < ISOMAX; ++iso)
  {  
    for(d=0;d<datacount[iso-1];++d)
    {
      int increment =1;
      if (datapoints[iso-1][d].photo_prod)
      {
	datapoints[iso-1][d].photo.label = ilabel;
	if (datapoints[iso-1][d].photo.emax > datapoints[iso-1][d].photo.emin) // number of E-bins
	  increment *= (get_gridnum(observ->fit.narrow_grid, datapoints[iso-1][d].photo.observable)+1);
	if (!strcmp(datapoints[iso-1][d].photo.observable,"totcs"))
	  increment *= 61; // number of angular bins
	else if (!strcmp(datapoints[iso-1][d].photo.observable,"P") ||
		!strcmp(datapoints[iso-1][d].photo.observable,"S") ||
		!strcmp(datapoints[iso-1][d].photo.observable,"T") ||
		!strcmp(datapoints[iso-1][d].photo.observable,"C_xp") ||
		!strcmp(datapoints[iso-1][d].photo.observable,"C_zp") ||
		!strcmp(datapoints[iso-1][d].photo.observable,"O_xp") ||
		!strcmp(datapoints[iso-1][d].photo.observable,"O_zp") )
	  increment *= 2; // number of angular bins
	else if (!strcmp(datapoints[iso-1][d].photo.observable,"C_x") ||
		!strcmp(datapoints[iso-1][d].photo.observable,"C_z") ||
		!strcmp(datapoints[iso-1][d].photo.observable,"O_x") ||
		!strcmp(datapoints[iso-1][d].photo.observable,"O_z") )
	  increment *= 3;
      }
      else if (datapoints[iso-1][d].electro_prod)
      {
	datapoints[iso-1][d].elec.label = ilabel;
/*	if (!strcmp(datapoints[iso-1][d].photo.observable,"P") ||
	  !strcmp(datapoints[iso-1][d].photo.observable,"S") ||
	  !strcmp(datapoints[iso-1][d].photo.observable,"T"))
	  increment *= 2; // number of angular bins*/
      }
      else if (datapoints[iso-1][d].kaoncapture)
      {
	datapoints[iso-1][d].kaoncap.label = ilabel;
	increment *= get_gridnum(observ->fit.narrow_grid, datapoints[iso-1][d].kaoncap.observable); // number of pk bins
	if (!strcmp( datapoints[iso-1][d].photo.observable,"totcs") ||
	  !strcmp(datapoints[iso-1][d].photo.observable,"ptcs"))
	  increment *= 101; // number of angular bins
      }
      ilabel += increment;
    }
  }
  set_datasize(ilabel);
  return ilabel;
}
