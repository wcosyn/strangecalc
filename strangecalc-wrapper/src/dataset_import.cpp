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

// Every write into the datapoints array goes through this check. A truncated or oversized file used to be able to append points
// without limit and overrun the array of DATAMAX entries.
static inline int checked_data_index(long i)
{
  if(i < 0 || i >= DATAMAX)
    error_exit("The data file contains more data points than the program can hold (a truncated or malformed file?).\n");
  return (int) i;
}
#define SC_DP(i) checked_data_index(i)

using std::cerr;
using std::string;
using std::ifstream;
using std::stringstream;
using std::vector;
// This file is part of the former fitting.cpp, which was split by function without any code change:
//   observables.cpp, dataset_import.cpp, chisquared.cpp, fit_driver.cpp (declarations stay in fitting.h).
// Reading the legacy experimental datasets (one importer per file format) into the Data structure.



/*!
 * In this function, the data files in the directory  "./data/iso.#/"
 * are read in and stored in the datapoints[] structure according to 
 * the files specified in observ.fit.database_info[][].
 *
 * Remark that for every different isospin channel this function 
 * is invoked again. So, all the datapoints are for a specific isospin 
 * channel.
 */
int getdatastructure(Data datapoints[], int* datacount, Observable* observ, 
		     Class particles[])
{
  int i, iso;
  double mp, mk, my;
  char filename[EXPNAME];

  // Set isospin channel
  iso = observ->iso.isospin;
  
  // Allocate Born masses
  allocate_born_masses(&mp,&mk,&my,iso);

  *datacount = 0;


  for(i=0; i < observ->fit.nr_experiments[iso]; i++)
    {
      strcpy(filename, observ->fit.database_info[iso][i]);
      
      if(iso == 1)
	{
	  if(!strcmp(filename, "diff.saphir.98"))
	    import_exp_diff_saphir_98_1_2(datapoints, datacount, filename, 
					  iso,observ);
	  else if(!strcmp(filename, "tot.saphir.98"))
	    import_exp_tot_saphir_98_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "rec.saphir.98"))
	    import_exp_rec_saphir_98_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "diff.saphir.03"))
	    import_exp_diff_saphir_03_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "diff.saphir.fwang.03"))
	    import_exp_diff_saphir_03_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "rec.saphir.03"))
	    import_exp_rec_saphir_03_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "rec.saphir.fwang.03"))
	    import_exp_rec_saphir_03_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "diff.clas-cmu.03"))
	    import_exp_diff_clas_cmu_03_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "rec.clas-cmu.03"))
	    import_exp_rec_clas_cmu_03_1_2(datapoints, datacount, filename,
					   iso, mp,observ);
	  else if(!strcmp(filename, "diff.clas-cmu.fwang.03"))
	    import_exp_diff_clas_cmu_03_1_2(datapoints, datacount, filename, iso,observ);	  
	  else if(!strcmp(filename, "rec.clas-cmu.fwang.03"))
	    import_exp_rec_clas_cmu_03_1_2(datapoints, datacount, filename, iso, mp,observ);	
	  else if(!strcmp(filename, "rec.clas-cmu.exfwang.03"))
	    import_exp_rec_clas_cmu_03_1_2(datapoints, datacount, filename, iso, mp,observ);	
	  else if(!strcmp(filename, "rec.clas-cmu.poscos.03"))
	    import_exp_rec_clas_cmu_03_1_2(datapoints, datacount, filename, iso, mp,observ);	
	  else if(!strcmp(filename, "diff.clas.05") ||
		 !strcmp(filename, "diff.clas.fwang.05") ||
		 !strcmp(filename, "diff.clas.exfwang.05") ||
		 !strcmp(filename, "diff.clas.poscos.05"))
	    import_exp_diff_clas_05_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "cxz_clas"))
	    import_exp_cxz_clas_07_1_2(datapoints, datacount, filename,iso,observ);  
	  else if(!strcmp(filename, "cxz_clas.poscos"))
	    import_exp_cxz_clas_07_1_2(datapoints, datacount, filename,iso,observ);  
	  else if(!strcmp(filename, "pho.spring8.03"))
	    import_exp_pho_spring8_03_1_2(datapoints, datacount, filename,iso,observ);
	  else if(!strcmp(filename, "diff.spring8.04"))
	    import_exp_diff_spring8_04_1_2(datapoints, datacount, filename,iso,observ);
	  else if(!strcmp(filename, "pho.graal.05"))
	    import_exp_pho_graal_06_1_2(datapoints, datacount, filename,iso,observ);
	  else if(!strcmp(filename, "pho.fwang.graal.05"))
	    import_exp_pho_graal_06_1_2(datapoints, datacount, filename,iso,observ);
	  else if(!strcmp(filename, "rec.graal.05"))
	    import_exp_rec_graal_06_1_2(datapoints, datacount, filename,iso,observ);
	  else if(!strcmp(filename, "rec.fwang.graal.05"))
	    import_exp_rec_graal_06_1_2(datapoints, datacount, filename,iso,observ);
	  else if(!strcmp(filename, "tar.bonn.78"))
	    import_exp_tar_bonn_78_1(datapoints, datacount, filename,observ);
	  else if(!strcmp(filename, "diff.leps.07"))
	    import_exp_u_leps_07_1(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "diff.leps.07_cos"))
	    import_exp_cos_leps_07_1(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "pho.leps.07"))
	    import_exp_cos_leps_07_1(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "tar.graal.08"))
	    import_exp_tar_graal_08_1(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "tar.graal.poscos.08"))
	    import_exp_tar_graal_08_1(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "olt.graal.08"))
	    import_exp_olt_graal_08_1(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "olt.graal.poscos.08"))
	    import_exp_olt_graal_08_1(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "diff.clas.09") ||
		  !strcmp(filename, "rec.clas.09") ||
		  !strcmp(filename, "diff.clas.poscos.09") ||
		  !strcmp(filename, "rec.clas.poscos.09") ||
		  !strcmp(filename, "diff.clas.exfwang.09") ||
		  !strcmp(filename, "rec.clas.exfwang.09") ||
		  !strcmp(filename, "diff.clas.exfwang.HE.09") ||
		  !strcmp(filename, "rec.clas.exfwang.HE.09") ||
		  !strcmp(filename, "diff.clas.09.cos_ge_0.35-W_ge_2.5") ||
		  !strcmp(filename, "rec.clas.09.cos_ge_0.35-W_ge_2.5"))
	    import_exp_mccracken_09(datapoints, datacount, filename, iso, observ);	  
	  else if(!strcmp(filename, "harvard_cornell_77") || 
		  !strcmp(filename, "harvard_cornell_74") || 
		  !strcmp(filename, "cea_72"))
	    import_exp_harv_cornell_cea_1_2(datapoints, datacount, filename,
					    iso,observ);
	  else if(!strcmp(filename, "jlab_e93_018"))
	    import_exp_jlab_e93_018_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "lambda-3str-2.567.dat") ||
		  !strcmp(filename, "lambda-3str-2.567-lt.dat") ||
		  !strcmp(filename, "lambda-3str-4.056.dat")) 
	    import_exp_jlab_06_3str_unpol_el_1_2(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "lambda-4str-epsphi.dat"))
	    import_exp_jlab_06_4str_unpol_el_1_2(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "clas_E-00-112_iso-1_sigma-ltprime"))
	    import_exp_jlab_07_sigma_ltprime_1(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "diff.slac.t.69"))
	    import_exp_diff_slac_t_69_1_2(datapoints, datacount, filename, iso,
					  mp, mk, my,observ);
	  else if(!strcmp(filename, "diff.slac.u.69"))
	    import_exp_diff_slac_u_69_1_2(datapoints, datacount, filename, iso,
					  mp, mk, my,observ);
	  else if(!strcmp(filename, "pho.slac.t.79"))
	    import_exp_pho_slac_t_79_1_2(datapoints, datacount, filename, iso,
					 mp, mk, my,observ);
	  else if(!strcmp(filename, "rec.desy.t.72"))
	    import_exp_rec_desy_t_72_1(datapoints, datacount, filename, iso,
					 mp, mk, my,observ);
	  else if(!strcmp(filename, "coman_2009_arxiv0911-3943_sigma_t.dat") ||
		  !strcmp(filename, "coman_2009_arxiv0911-3943_sigma_l.dat") ||
		  !strcmp(filename, "coman_2009_arxiv0911-3943_sigma_l+t.dat") ) 
	    import_exp_coman_09(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "carman_2009_PRC79-065205_transPol_unprimed_ebeam4gev.dat") ||
		  !strcmp(filename, "carman_2009_PRC79-065205_transPol_unprimed_ebeam6gev.dat") )
	    import_exp_carman_09(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "carman_2009_PRC79-065205_lt_ratio.dat") )
	    import_exp_carman_09_ratio(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "cha_2000_phd_exp-E91-016_sigma_l+t.dat") )
	    import_exp_cha_00(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "CLAS_U-LT-TT_E=5.499") ||
		  !strcmp(filename, "CLAS_LT'_E=5.499") ||
		  !strcmp(filename, "CLAS_U-LT-TT_E=5.499-kaonHighE") ||
		  !strcmp(filename, "CLAS_LT'_E=5.499-kaonHighE"))
	    import_exp_jlab_clas_separated(datapoints, datacount, filename);
	  else if(!strcmp(filename, "Cornell_unseparated_1974-kaonHighE") ||
		  !strcmp(filename, "Cornell_unseparated_1977-kaonHighE"))
	     import_exp_cornell_unseparated(datapoints, datacount, filename);
	  else if(!strcmp(filename, "CLAS_induced_Lambda_pol") ||
		  !strcmp(filename, "CLAS_induced_Lambda_pol-kaonHighE"))
	    import_exp_jlab_clas_induced_pol(datapoints, datacount, filename);
	  else
	    error_exit("Data file not found!!");

	}
      else if(iso == 2)
	{
	  if(!strcmp(filename, "diff.saphir.98"))
	    import_exp_diff_saphir_98_1_2(datapoints, datacount, filename, 
					  iso,observ);
	  else if(!strcmp(filename, "tot.saphir.98"))
	    import_exp_tot_saphir_98_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "rec.saphir.98"))
	    import_exp_rec_saphir_98_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "diff.saphir.03"))
	    import_exp_diff_saphir_03_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "diff.saphir.fwang.03"))
	    import_exp_diff_saphir_03_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "rec.saphir.03"))
	    import_exp_rec_saphir_03_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "rec.saphir.fwang.03"))
	    import_exp_rec_saphir_03_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "diff.clas-cmu.03"))
	    import_exp_diff_clas_cmu_03_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "rec.clas-cmu.03"))
	    import_exp_rec_clas_cmu_03_1_2(datapoints, datacount, filename, 
					   iso, mp,observ);
	  else if(!strcmp(filename, "diff.clas-cmu.fwang.03"))
	    import_exp_diff_clas_cmu_03_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "rec.clas-cmu.fwang.03"))
	    import_exp_rec_clas_cmu_03_1_2(datapoints, datacount, filename, iso, mp,observ);
	  else if(!strcmp(filename, "rec.clas-cmu.exfwang.03"))
	    import_exp_rec_clas_cmu_03_1_2(datapoints, datacount, filename, iso, mp,observ);
	  else if(!strcmp(filename, "rec.clas-cmu.poscos.03"))
	    import_exp_rec_clas_cmu_03_1_2(datapoints, datacount, filename, iso, mp,observ);	
	  else if(!strcmp(filename, "diff.clas.05") ||
		  !strcmp(filename, "diff.clas.fwang.05") ||
		  !strcmp(filename, "diff.clas.exfwang.05") ||
		  !strcmp(filename, "diff.clas.poscos.05"))
	    import_exp_diff_clas_05_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "cxz_clas") ||
		  !strcmp(filename, "cxz_clas.poscos"))
	    import_exp_cxz_clas_07_1_2(datapoints, datacount, filename,iso,observ);  
	  else if(!strcmp(filename, "pho.spring8.03"))
	    import_exp_pho_spring8_03_1_2(datapoints, datacount, filename,iso,observ);
	  else if(!strcmp(filename, "diff.spring8.04"))
	    import_exp_diff_spring8_04_1_2(datapoints, datacount, filename,iso,observ);
	  else if(!strcmp(filename, "pho.graal.05"))
	    import_exp_pho_graal_06_1_2(datapoints, datacount, filename,iso,observ);
	  else if(!strcmp(filename, "pho.fwang.graal.05"))
	    import_exp_pho_graal_06_1_2(datapoints, datacount, filename,iso,observ);
	  else if(!strcmp(filename, "rec.graal.05"))
	    import_exp_rec_graal_06_1_2(datapoints, datacount, filename,iso,observ);
	  else if(!strcmp(filename, "rec.fwang.graal.05"))
	    import_exp_rec_graal_06_1_2(datapoints, datacount, filename,iso,observ);
	  else if(!strcmp(filename, "harvard_cornell_77") || 
		  !strcmp(filename, "harvard_cornell_74") || 
		  !strcmp(filename, "cea_72"))
	    import_exp_harv_cornell_cea_1_2(datapoints, datacount, filename,
					    iso,observ);
	  else if(!strcmp(filename, "jlab_e93_018"))
	    import_exp_jlab_e93_018_1_2(datapoints, datacount, filename, iso,observ);
	  else if(!strcmp(filename, "sigma0-3str-2.567.dat") ||
		  !strcmp(filename, "sigma0-3str-2.567-lt.dat") ||
		  !strcmp(filename, "sigma0-3str-4.056.dat"))
	    import_exp_jlab_06_3str_unpol_el_1_2(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "sigma0-4str-epsphi.dat"))
	    import_exp_jlab_06_4str_unpol_el_1_2(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "carman_2009_PRC79-065205_transPol_unprimed.dat") )
	    import_exp_carman_09(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "diff.slac.t.69"))
	    import_exp_diff_slac_t_69_1_2(datapoints, datacount, filename, iso,
					  mp, mk, my,observ);
	  else if(!strcmp(filename, "diff.slac.u.69"))
	    import_exp_diff_slac_u_69_1_2(datapoints, datacount, filename, iso,
					  mp, mk, my,observ);
	  else if(!strcmp(filename, "pho.slac.t.79"))
	    import_exp_pho_slac_t_79_1_2(datapoints, datacount, filename, iso,
					 mp, mk, my,observ);
	  else if(!strcmp(filename, "diff.leps.06"))
	    import_exp_kohri_prl_06(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "pho.leps.06"))
	    import_exp_kohri_prl_06(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "cha_2000_phd_exp-E91-016_sigma_l+t.dat") )
	    import_exp_cha_00(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "diff.clas.10") ||
		  !strcmp(filename, "rec.clas.10") ||
		  !strcmp(filename, "diff.clas.poscos.10") ||
		  !strcmp(filename, "rec.clas.poscos.10") ||
		  !strcmp(filename, "diff.clas.exfwang.HE.10") ||
		  !strcmp(filename, "rec.clas.exfwang.HE.10"))
	    import_exp_dey_10(datapoints, datacount, filename, iso, observ);
	  else
	    error_exit("Data file not found!!");

	}
      else if(iso == 3)
	{
	  if(!strcmp(filename, "diff.saphir.99"))
	    import_exp_diff_saphir_99_3(datapoints, datacount, filename,observ);
	  else if(!strcmp(filename, "tot.saphir.99"))
	    import_exp_tot_saphir_99_3(datapoints, datacount, filename,observ);
	  else if(!strcmp(filename, "rec.saphir.99"))
	    import_exp_rec_saphir_99_3(datapoints, datacount, filename,observ);
	  else if(!strcmp(filename, "diff.saphir.05"))
	    import_exp_diff_saphir_05_3(datapoints, datacount, filename,observ);
	  else if(!strcmp(filename, "rec.saphir.05"))
	    import_exp_rec_saphir_05_3(datapoints, datacount, filename,observ);
	  else if(!strcmp(filename, "diff.fwangles.saphir.05"))
	    import_exp_diff_saphir_05_3(datapoints, datacount, filename,observ);
	  else if(!strcmp(filename, "rec.fwangles.saphir.05"))
	    import_exp_rec_saphir_05_3(datapoints, datacount, filename,observ);
	  else if(!strcmp(filename, "tot.saphir.05"))
	    import_exp_tot_saphir_99_3(datapoints, datacount, filename,observ);
	  else if(!strcmp(filename, "tot.cbelsa-taps.07") ||
		  !strcmp(filename, "rec.cbelsa-taps.07") )
	    import_exp_generic_5columns(datapoints, datacount, filename,iso,observ);
	  else if(!strcmp(filename, "diff.cbelsa-taps.07") ||
		  !strcmp(filename, "diff.clas.03") ||
		  !strcmp(filename, "diff.mami-c.2012") ||
		  !strcmp(filename, "rec.mami-c.2012") )
	    import_exp_generic_6columns(datapoints, datacount, filename,iso,observ);
	  else
	    error_exit("Data file not found!!");
	}
      else if(iso == 4)
	{
	  if(!strcmp(filename, "pho.clas.09") )
	    import_exp_generic_5columns(datapoints, datacount, filename,iso,observ);
	  else
	    error_exit("Data file not found!!");
	}
      else if(iso == 5)
	{
	  if(!strcmp(filename, "pho.clas.09") )
	    import_exp_generic_5columns(datapoints, datacount, filename,iso,observ);
	  else
	    error_exit("Data file not found!!");
	}
      else if(iso == 6)
	{
	  if(!strcmp(filename, "diff.leps.06"))
	    import_exp_kohri_prl_06(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "pho.leps.06"))
	    import_exp_kohri_prl_06(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "diff.clas.2010"))
	    import_exp_generic_5columns(datapoints, datacount, filename, iso, observ);
	  else
	    error_exit("Data file not found!!");
	}
      else if(iso == 8)
	{
	  if(!strcmp(filename, "JLab_Fpi-1"))
	    import_exp_jlab_fpi(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "JLab_Fpi-2"))
	    import_exp_jlab_fpi(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "JLab_pi-CT_unseparated"))
	    import_exp_jlab_piCT_unseparated(datapoints, datacount, filename, observ, 28);
	  else if(!strcmp(filename, "DESY_proton-U_TT_LT"))
	    import_exp_desy_U_TT_LT(datapoints, datacount, filename, iso, observ);
	  else if(!strcmp(filename, "JLab-a_lu"))
	    import_exp_jlab_a_lu(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "DESY_separated_Q2=0.35_W=2.10"))
	    import_exp_desy_separated(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "DESY_separated_Q2=0.70_W=2.19"))
	    import_exp_desy_separated(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "HERMES-diff_U"))
	    import_exp_hermes_unseparated(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "JLab_pi-CT_separated"))
	    import_exp_jlab_piCT_separated(datapoints, datacount, filename, observ);
	  else if(!strcmp(filename, "CLAS2013_unseparated"))
	    import_exp_jlab_piCT_unseparated(datapoints, datacount, filename, observ, 33);
	  else if(string(filename).find("SAID_electro") == 0)
	    import_SAID_data_electro(datapoints, datacount, filename, &iso);
	  else
	    error_exit("Data file not found!!");
	}
      else if(iso == 10)
	{
	  if(!strcmp(filename, "DESY_neutron-U_TT_LT"))
	    import_exp_desy_U_TT_LT(datapoints, datacount, filename, iso, observ);
	  else if(string(filename).find("SAID_electro") == 0)
	    import_SAID_data_electro(datapoints, datacount, filename, &iso);
	  else
	    error_exit("Data file not found!!");
	}
      else if(iso == 11)
	{
	  if(!strcmp(filename, "brookhaven_89"))
	    import_exp_brookhaven_stopped_kaoncap_11_12(datapoints, datacount, 
							filename, iso,observ);
	  else if(!strcmp(filename, "diff.crystalball_2001"))
	    import_exp_diff_crystalball_kaoncap_11(datapoints, datacount, 
						   filename,observ);
	  else if(!strcmp(filename, "tot.crystalball_2001"))
	    import_exp_tot_crystalball_kaoncap_11(datapoints, datacount, 
						  filename,observ);
	  else if(!strcmp(filename, "diff.cbc_ags_2009"))
	    import_exp_diff_cb2009_kaoncap_11(datapoints, datacount, 
					      filename,observ);
	  else if(!strcmp(filename, "tot.cbc_ags_2009"))
	    import_exp_tot_cb2009_kaoncap_11(datapoints, datacount, 
					     filename,observ);
	}
      else if(iso == 12)
	{
	  if(!strcmp(filename, "brookhaven_89"))
	    import_exp_brookhaven_stopped_kaoncap_11_12(datapoints, datacount, 
							filename, iso,observ);
	  else if(!strcmp(filename, "diff.cbc_ags_2009"))
	    import_exp_diff_cb2009_kaoncap_12(datapoints, datacount, 
					      filename,observ);
	  else if(!strcmp(filename, "tot.cbc_ags_2009"))
	    import_exp_tot_cb2009_kaoncap_12(datapoints, datacount, 
					     filename,observ);
	  else if(!strcmp(filename, "tot.cbc_ags_stanislaus_2009"))
	    import_exp_tot_cb2009_kaoncap_12(datapoints, datacount, 
					     filename,observ);
	}
    }
    

  return 0;
}




int import_exp_diff_saphir_98_1_2(Data datapoints[], int* datacount, 
				  char* file, int iso, Observable* observ)
{

  /* 
   * Import the diff. cs. data from the SAPHIR '98 experiment (iso 1 and 2)
   * M. Q. Tran et al. Phys. Lett. B 445 (1998) 20-26 
   */

  int i, lncount, startpoint;
  double emin, emax, staterror, syserror;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<25; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < lncount + startpoint; i++)
    {
      datapoints[SC_DP(i)].photo.iso = iso;

      strcpy(datapoints[SC_DP(i)].photo.observable, "diffcs");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;
      

      SC_FSCANF(ifp, "%lf%99s%lf", &emin, dump, &emax);
            
      datapoints[SC_DP(i)].photo.emin = 1000 * emin;
      datapoints[SC_DP(i)].photo.emax = 1000 * emax;
      
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.cos);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.ampli);
      SC_FSCANF(ifp, "%99s%lf%99s%lf", dump, &staterror, dump, &syserror);
      
      datapoints[SC_DP(i)].photo.error = sqrt(pow(staterror,2) + pow(syserror,2));
      
      (*datacount)++;
      
    }

  fclose(ifp);

  return 0;
}


/*! 
 * Import the diff. cs. data from the SAPHIR '99 experiment (iso 3)
 * S. Goers et al. Phys. Lett. B 464 (1999) 331-338 
 */
int import_exp_diff_saphir_99_3(Data datapoints[], int* datacount, char* file,Observable* observ)
{
  int i, lncount, startpoint;
  double emin, emax, cosmin, cosmax;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING];
  FILE* ifp;
  long pos;



  /* Datacount gives the index in the datapoints[] structure starting from
   * which the data read by this function have to be stored. Since *datacount 
   * has been initialized to 0 in function getdatastructure(), startpoint=0 
   * the first time this function is called. If more than 1 dataset is used, 
   * startpoint is the index of the last-filled datapoints[] component.*/
  startpoint = *datacount;


  /* Determine and open datafile */

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.3/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");


  /* dump header of the file 
   * (consisting of 25 strings separated by spaces or newlines) */

  for(i=0; i<25; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  
  getc(ifp); /* read newline */
  getc(ifp); /* read 1st character on 1st data line */

  /* find cursor position in file */
  pos = ftell(ifp);
  
  /* count nr of lines (ie nr of newline chars) from present position */
  lncount = line_count(ifp, pos);

  /* move cursor to "pos" bytes from the start of the file*/
  fseek(ifp, pos, SEEK_SET);
  
  /* loop over lines */
  for(i = startpoint; i < lncount + startpoint; i++)
    {
      datapoints[SC_DP(i)].photo.iso = 3;

      strcpy(datapoints[SC_DP(i)].photo.observable, "diffcs");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;

      /* read energies, angles, observable value and errors */

      SC_FSCANF(ifp, "%lf%99s%lf", &emin, dump, &emax);
      
      datapoints[SC_DP(i)].photo.emin = 1000 * emin;
      datapoints[SC_DP(i)].photo.emax = 1000 * emax;
      
      SC_FSCANF(ifp, "%lf%99s%lf", &cosmin, dump, &cosmax);
      
      /* Maybe, there can be an averaging procedure over the bin
	 in the cosines. It's not done here !! */
      
      datapoints[SC_DP(i)].photo.cos = (cosmax + cosmin) / 2.;
      
      SC_FSCANF(ifp, "%lf%lf", &datapoints[SC_DP(i)].photo.ampli, 
	     &datapoints[SC_DP(i)].photo.error);

      /* increase index of next-to-be-filled component by 1 */
      (*datacount)++;
      
    }	

  fclose(ifp);

  return 0;
}


/*! 
 * Import the diff. cs. data from the SAPHIR '05 experiment (iso 3)
 */
int import_exp_diff_saphir_05_3(Data datapoints[], int* datacount, char* file,Observable* observ)
{
  int i, lncount, startpoint;
  double emin, emax, cosmin, cosmax;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING];
  FILE* ifp;
  long pos;



  /* Datacount gives the index in the datapoints[] structure starting from
   * which the data read by this function have to be stored. Since *datacount 
   * has been initialized to 0 in function getdatastructure(), startpoint=0 
   * the first time this function is called. If more than 1 dataset is used, 
   * startpoint is the index of the last-filled datapoints[] component.*/
  startpoint = *datacount;


  /* Determine and open datafile */

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.3/");
  strcat(filename, file);
  ifp = fopen(filename, "r");

  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file 
   * (consisting of 25 strings separated by spaces or newlines) */

  for(i=0; i<25; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  
  getc(ifp); /* read newline */
  getc(ifp); /* read 1st character on 1st data line */

  /* find cursor position in file */
  pos = ftell(ifp);
  
  /* count nr of lines (ie nr of newline chars) from present position */
  lncount = line_count(ifp, pos);

  /* move cursor to "pos" bytes from the start of the file*/
  fseek(ifp, pos, SEEK_SET);
  
  /* loop over lines */
  for(i = startpoint; i < lncount + startpoint; i++)
    {
      datapoints[SC_DP(i)].photo.iso = 3;

      strcpy(datapoints[SC_DP(i)].photo.observable, "diffcs");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;

      /* read energies, angles, observable value and errors */

      SC_FSCANF(ifp, "%lf%99s%lf", &emin, dump, &emax);
      
      datapoints[SC_DP(i)].photo.emin = 1000 * emin;
      datapoints[SC_DP(i)].photo.emax = 1000 * emax;
      
      SC_FSCANF(ifp, "%lf%99s%lf", &cosmin, dump, &cosmax);
      
      /* Maybe, there can be an averaging procedure over the bin
	 in the cosines. It's not done here !! */
      
      datapoints[SC_DP(i)].photo.cos = (cosmax + cosmin) / 2.;
      
      SC_FSCANF(ifp, "%lf%lf", &datapoints[SC_DP(i)].photo.ampli, 
	     &datapoints[SC_DP(i)].photo.error);

      /* increase index of next-to-be-filled component by 1 */
      (*datacount)++;  
    }	

  fclose(ifp);

  return 0;
}



/*!
 * Import the tot. cs. data from the SAPHIR '98 experiment (iso 1 and 2)
 * M. Q. Tran et al. Phys. Lett. B 445 (1998) 20-26 
 */
int import_exp_tot_saphir_98_1_2(Data datapoints[], int*  datacount, 
				 char* file, int iso,Observable* observ)
{
  int i, lncount, startpoint;
  double emin, emax, staterror, syserror;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<23; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < lncount + startpoint; i++)
    {
      datapoints[SC_DP(i)].photo.iso = iso;

      strcpy(datapoints[SC_DP(i)].photo.observable, "totcs");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;
     

      SC_FSCANF(ifp, "%lf%99s%lf", &emin, dump, &emax);
	    
      datapoints[SC_DP(i)].photo.emin = 1000 * emin;
      datapoints[SC_DP(i)].photo.emax = 1000 * emax;
		
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.ampli);
      SC_FSCANF(ifp, "%99s%lf%99s%lf", dump, &staterror, dump, &syserror);
		
      datapoints[SC_DP(i)].photo.error = sqrt(pow(staterror,2) + pow(syserror,2));
	
		
      (*datacount)++;
    }
	
  fclose(ifp);

  return 0;
}

/*! 
 * Import the tot. cs. data from the SAPHIR '99 experiment (iso 3)
 * S. Goers et al. Phys. Lett. B 464 (1999) 331-338 
 */
int import_exp_tot_saphir_99_3(Data datapoints[], int* datacount, 
			       char* file,Observable* observ)
{
  int i, lncount, startpoint;
  double emin, emax;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.3/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<23; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);


  for(i = startpoint; i < lncount + startpoint; i++)
    {
      datapoints[SC_DP(i)].photo.iso = 3;

      strcpy(datapoints[SC_DP(i)].photo.observable, "totcs");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;
     
      SC_FSCANF(ifp, "%lf%99s%lf", &emin, dump, &emax);
	    
      datapoints[SC_DP(i)].photo.emin = 1000 * emin;
      datapoints[SC_DP(i)].photo.emax = 1000 * emax;
	    
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.ampli);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.error);
      
      (*datacount)++;
	    
    }
      
  fclose(ifp);

  return 0;
}

/*!
 * Import the rec. pol. data from the SAPHIR '98 experiment (iso 1 and 2)
 * M. Q. Tran et al. Phys. Lett. B 445 (1998) 20-26 
 */
int import_exp_rec_saphir_98_1_2(Data datapoints[], int* datacount, 
				 char* file, int iso,Observable* observ)
{
  int i, lncount, startpoint;
  double emin, emax;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;
  
  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<25; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);


  for(i = startpoint; i < lncount + startpoint; i++)
    {      
      datapoints[SC_DP(i)].photo.iso = iso;

      strcpy(datapoints[SC_DP(i)].photo.observable, "P");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;

      SC_FSCANF(ifp, "%lf%99s%lf", &emin, dump, &emax);

      datapoints[SC_DP(i)].photo.emin = 1000 * emin;
      datapoints[SC_DP(i)].photo.emax = 1000 * emax;
      
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.cos);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.ampli);
      SC_FSCANF(ifp, "%99s%lf", dump, &datapoints[SC_DP(i)].photo.error);

      (*datacount)++;      
    }


  fclose(ifp);
  
  return 0;
}


/*!
 * Import the rec. pol. data from the SAPHIR '99 experiment (iso 3)
 * S. Goers et al. Phys. Lett. B 464 (1999) 331-338 
 */
int import_exp_rec_saphir_99_3(Data datapoints[], int* datacount, 
			       char* file,Observable* observ)
{
  int i, lncount, startpoint;
  double emin, emax, cosmin, cosmax;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.3/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<25; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);


  for(i = startpoint; i < lncount + startpoint; i++)
    {
      datapoints[SC_DP(i)].photo.iso = 3;

      strcpy(datapoints[SC_DP(i)].photo.observable, "P");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;
      
      SC_FSCANF(ifp, "%lf%99s%lf", &emin, dump, &emax);
	      
      datapoints[SC_DP(i)].photo.emin = 1000 * emin;
      datapoints[SC_DP(i)].photo.emax = 1000 * emax;
      
      SC_FSCANF(ifp, "%lf%99s%lf", &cosmin, dump, &cosmax);
      
      /* Maybe, there can be an averaging procedure over the bin
	 in the cosines. It's not done here !! */
      
      datapoints[SC_DP(i)].photo.cos = (cosmax + cosmin) / 2.;
      
      SC_FSCANF(ifp, "%lf%lf", &datapoints[SC_DP(i)].photo.ampli, 
	     &datapoints[SC_DP(i)].photo.error);
      
      (*datacount)++;
      
    }
  
  fclose(ifp);
	  
  return 0;
}


/*!
 * Import the rec. pol. data from the SAPHIR '05 experiment (iso 3)
 * S. Goers et al. Phys. Lett. B 464 (1999) 331-338 
 */
int import_exp_rec_saphir_05_3(Data datapoints[], int* datacount, 
				char* file,Observable* observ)
{
  int i, lncount, startpoint;
  double emin, emax, cosmin, cosmax;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING];
  FILE* ifp;
  FILE* ofp;
  long pos;

  startpoint = *datacount;

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.3/");
  strcat(filename, file);
  ifp = fopen(filename, "r");

  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */
  for(i=0; i<25; i++)
    SC_FSCANF(ifp, "%99s", dump);  
  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < lncount + startpoint; i++)
    {
      datapoints[SC_DP(i)].photo.iso = 3;

      strcpy(datapoints[SC_DP(i)].photo.observable, "P");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;
      
      SC_FSCANF(ifp, "%lf%99s%lf", &emin, dump, &emax);
	      
      datapoints[SC_DP(i)].photo.emin = 1000 * emin;
      datapoints[SC_DP(i)].photo.emax = 1000 * emax;
      
      SC_FSCANF(ifp, "%lf%99s%lf", &cosmin, dump, &cosmax);
      
      /* Maybe, there can be an averaging procedure over the bin
	 in the cosines. It's not done here !! */
      
      datapoints[SC_DP(i)].photo.cos = (cosmax + cosmin) / 2.;
      
      SC_FSCANF(ifp, "%lf%lf", &datapoints[SC_DP(i)].photo.ampli, 
	     &datapoints[SC_DP(i)].photo.error);
      
      (*datacount)++;
    }

  fclose(ifp);
	  
  return 0;
}


/*!
 * Import the diff. cs. data from the CLAS-CMU '03 experiment (iso 1 and 2)
 * John W.C. McNabb, Reinhard Schumacher et al. PhD-thesis and 
 * Phys. Rev. Lett. PhysRevC.69.042201 (2003)
 */
int import_exp_diff_clas_cmu_03_1_2(Data datapoints[], int* datacount, 
				    char* file, int iso,Observable* observ)
{
  int i, lncount, startpoint;
  double emin, emax;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;



  /* Datacount gives the index in the datapoints[] structure starting from
   * which the data read by this function have to be stored. Since *datacount 
   * has been initialized to 0 in function getdatastructure(), startpoint=0 
   * the first time this function is called. If more than 1 dataset is used, 
   * startpoint is the index of the last-filled datapoints[] component.*/
  startpoint = *datacount;


  /* Determine and open datafile */

  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");


  /* dump header of the file */

  SC_FSCANF(ifp, "%99s", dump);  

  while(strcmp(dump, "egmin"))
    SC_FSCANF(ifp, "%99s", dump);  
	
  for(i=0; i<10; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  /* read character (1st char on 1st data line) */
  getc(ifp);

  /* find cursor position in file */
  pos = ftell(ifp);

  /* count nr of lines (ie nr of newline chars) from present position */  
  lncount = line_count(ifp, pos);

  /* move cursor to "pos" bytes from the start of the file*/
  fseek(ifp, pos, SEEK_SET);

  /* loop over lines */
  for(i = startpoint; i < lncount + startpoint; i++)
    {
      datapoints[SC_DP(i)].photo.iso = iso;

      strcpy(datapoints[SC_DP(i)].photo.observable, "diffcs");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;
     

      /* read energies, angles, observable value and errors */

      if(SC_FSCANF(ifp, "%lf%99s%lf", &emin, dump, &emax) == EOF)
	break;   // the loop is sized by counting newlines; a trailing blank line is not a record
            
      datapoints[SC_DP(i)].photo.emin = 1000 * emin;
      datapoints[SC_DP(i)].photo.emax = 1000 * emax;
      
      SC_FSCANF(ifp, "%99s%99s%99s", dump, dump, dump);
      
      SC_FSCANF(ifp, "%99s%lf%99s", dump, &datapoints[SC_DP(i)].photo.cos, dump);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.ampli);
      // The error combines both statistical and systematic errors.
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.error);

      datapoints[SC_DP(i)].photo.ampli /= 2*PI;
      datapoints[SC_DP(i)].photo.error /= 2*PI;


      /* a cross-section equal to zero is not a real datapoint and should 
       * not be stored */ 
      if(datapoints[SC_DP(i)].photo.ampli > 0.0)
	/* increase index of next-to-be-filled component by 1 */
	(*datacount)++;
      else
	{
	  /* go back to previous component of datapoints[] (i--) and overwrite 
	   * it */
	  i--;
	  lncount--;
	}
      
    }

  fclose(ifp);




  return 0;
}



/*! 
 * Import the rec. pol. data from the CLAS-CMU '03 experiment (iso 1 and 2)
 * John W.C. McNabb, Reinhard Schumacher et al. PhD-thesis and 
 * Phys. Rev. Lett. ?? (2003)
 */
int import_exp_rec_clas_cmu_03_1_2(Data datapoints[], int* datacount, 
				   char* file, int iso, double mp,Observable* observ)

{
  int i, lncount, startpoint;
  double W, cost;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;
  short cos_bins, W_bins;


  /* Datacount gives the index in the datapoints[] structure starting from
   * which the data read by this function have to be stored. Since *datacount 
   * has been initialized to 0 in function getdatastructure(), startpoint=0 
   * the first time this function is called. If more than 1 dataset is used, 
   * startpoint is the index of the last-filled datapoints[] component.*/
  startpoint = *datacount;


  /* Determine and open datafile */

  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);
  
  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");


  cos_bins = 1;
  W_bins = 0;

  /* Dump header of the file */

  SC_FSCANF(ifp, "%99s", dump);  

  while(strcmp(dump, "E_gamma"))
    SC_FSCANF(ifp, "%99s", dump);  
	
  while(strcmp(dump, "Sigma"))
    SC_FSCANF(ifp, "%99s", dump);  
	
  
  /* Choose how the experimental data is binned */

  if (cos_bins){

    /* read character (1st char on 1st data line) */
    getc(ifp);
    
    /* find cursor position in file */
    pos = ftell(ifp);
    
    /* count number of lines */
    for(i = -1; strcmp(dump, "10000"); i++)
      SC_FSCANF(ifp, "%99s", dump);
    lncount = i / 7;
    
    /* place cursor back at the start of the 1st line of data */
    fseek(ifp, pos, SEEK_SET);
    

    for(i = startpoint; i < lncount + startpoint; i++)
      {
	datapoints[SC_DP(i)].photo.iso = iso;

	strcpy(datapoints[SC_DP(i)].photo.observable, "P");
	datapoints[SC_DP(i)].photo.ds_dt = 0;
	datapoints[SC_DP(i)].photo.ds_du = 0;
	datapoints[SC_DP(i)].photo.tch = 0;
	datapoints[SC_DP(i)].photo_prod = 1;
	datapoints[SC_DP(i)].electro_prod = 0;
	datapoints[SC_DP(i)].kaoncapture = 0;


	/* Read datapoints */
	
	SC_FSCANF(ifp, "%99s%lf", dump, &W);
	
	datapoints[SC_DP(i)].photo.emin = (W*W*1e6 - mp*mp)/(2.0*mp);
	datapoints[SC_DP(i)].photo.emax = datapoints[SC_DP(i)].photo.emin;
	
	SC_FSCANF(ifp, "%lf%99s%99s", &cost, dump, dump);
	
	/* Maybe, there can be an averaging procedure over the bin
	   in the cosines. It's not done here !! */
	
	datapoints[SC_DP(i)].photo.cos = cost;
	
	SC_FSCANF(ifp, "%lf%lf", &datapoints[SC_DP(i)].photo.ampli, 
	       &datapoints[SC_DP(i)].photo.error);
	/* error is statistical + systematical (sctually, 
	 * it should only be statistical...) */
	
	(*datacount)++;
	
      }
    
  }
  else if (W_bins){

    while(strcmp(dump, "E_gamma"))
      SC_FSCANF(ifp, "%99s", dump);  
    
    while(strcmp(dump, "Sigma"))
      SC_FSCANF(ifp, "%99s", dump);  
	
    getc(ifp);
    
    pos = ftell(ifp);
    
    lncount = line_count(ifp, pos);
        
    fseek(ifp, pos, SEEK_SET);
    
    for(i = startpoint; i < lncount + startpoint; i++)
      {
	datapoints[SC_DP(i)].photo.iso = iso;

	strcpy(datapoints[SC_DP(i)].photo.observable, "P");
	datapoints[SC_DP(i)].photo.ds_dt = 0;
	datapoints[SC_DP(i)].photo.ds_du = 0;
	datapoints[SC_DP(i)].photo.tch = 0;
	datapoints[SC_DP(i)].photo_prod = 1;
	datapoints[SC_DP(i)].electro_prod = 0;
	datapoints[SC_DP(i)].kaoncapture = 0;

	
	SC_FSCANF(ifp, "%99s%lf", dump, &W);
	
	datapoints[SC_DP(i)].photo.emin = (W*W*1e6 - mp*mp)/(2.0*mp);
	datapoints[SC_DP(i)].photo.emax = datapoints[SC_DP(i)].photo.emin;
	
	SC_FSCANF(ifp, "%99s%99s%lf", dump, dump, &cost);
	
	/* Maybe, there can be an averaging procedure over the bin
	   in the W's. It's not done here !! */
	
	datapoints[SC_DP(i)].photo.cos = cost;
	
	SC_FSCANF(ifp, "%lf%lf", &datapoints[SC_DP(i)].photo.ampli, 
	       &datapoints[SC_DP(i)].photo.error);
	
	(*datacount)++;
	
      }
  }

  fclose(ifp);
  
  return 0;
}

/*!
 * Import the diff. cs. data from the CLAS '03 paper (iso 1 and 2)
 * Bradford et al., nucl-ex/0509033  (2005)
 * MODIFICATIONS 07/2011: add systematic error bars
 */
int import_exp_diff_clas_05_1_2(Data datapoints[], int* datacount, 
				char* file, int iso,Observable* observ)
{
  int i, l, startpoint;
  double costheta, E_lab, W, diff, err;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  FILE* ofp;

  startpoint = *datacount;

  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");

  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* there are 9 groups of numbers */

  i = startpoint;

  SC_FSCANF(ifp, "%99s", dump);
  while(strcmp(dump, "Err_S0"))
	SC_FSCANF(ifp, "%99s", dump);  

  for(l = 0; l < 1458; l++) /* no of lines */
    {
      SC_FSCANF(ifp, "%99s%lf%lf%lf", dump, &E_lab, &W,
	     &costheta);
      if (iso == 1)
	SC_FSCANF(ifp, "%lf%lf%99s%99s", 
	       &diff, &err, dump, dump);
      else if (iso == 2)
	SC_FSCANF(ifp, "%99s%99s%lf%lf", 
	       dump, dump, &diff, &err);

      if (diff > 0.0)
	{
	  datapoints[SC_DP(i)].photo.iso = iso;
	  
	  /* in file: dsigma/dcostheta instead of dsigma/domega */
	  datapoints[SC_DP(i)].photo.ampli = diff/(2.*PI);
	  /* error is statistical !!! (as it should be - see mail 
	   * R. Schumacher) */
	   
	   // MODIFICATION 07/2011:
	   // Should this only be statistical? We are using many
	   // data sets and if systematic errors are not included
	   // our chi^2 will be too high, resulting in an overly
	   // steep decline of the evidence as a function of model
	   // fitness.
	   // As we are using many data sets, we consider
	   // the systematic errors of the different sets to 
	   // ultimately be statistical in nature.
	   // This is a crude approximation but it is inevitable.
	   
	   /*
	    * From ref. PhysRevC.73.035202
	    * These estimated systematic uncertainties were combined
	    * with contributions from particle yield extraction (3.6%),
	    * photon attenuation in the beam line (0.2%), target density
	    * uncertainty (0.2%), and target length uncertainty (0.3%). This
		* led to an estimate of the global scale uncertainty of ±8%.	
	    * Because additional systematic uncertainty about extrapolation
	    * of the data to zero degrees, the forward-most angle bin above
	    * Eγ = 1.75 GeV has an overall uncertainty of ±11%.
	    */
	  double err_sys  = diff/(2.*PI)*0.08;
	  if(E_lab > 1.75 && costheta >=0.9)
		err_sys  = diff/(2.*PI)*0.11;		
	  double err_stat =  err/(2.*PI);
	  datapoints[SC_DP(i)].photo.error = sqrt(err_stat*err_stat+err_sys*err_sys);

	  strcpy(datapoints[SC_DP(i)].photo.observable, "diffcs");
	  datapoints[SC_DP(i)].photo.ds_dt = 0;
	  datapoints[SC_DP(i)].photo.ds_du = 0;
	  datapoints[SC_DP(i)].photo.tch = 0;
	  datapoints[SC_DP(i)].photo_prod = 1;
	  datapoints[SC_DP(i)].electro_prod = 0;
	  datapoints[SC_DP(i)].kaoncapture = 0;
	  
	  datapoints[SC_DP(i)].photo.emin = 1000 * E_lab;
	  datapoints[SC_DP(i)].photo.emax = datapoints[SC_DP(i)].photo.emin; /* no range in energy */
	  datapoints[SC_DP(i)].photo.cos = costheta;

	  if (!strcmp(file, "diff.clas.05"))
	    {    
	      (*datacount)++;
	      i++;
	    }
	  else if (!strcmp(file, "diff.clas.fwang.05"))
	    /* skip data points with cos < -0.15 */
	    {
	      if (costheta > -0.15)
		{
		  (*datacount)++;
		  i++;		
		}
	    }
	  else if (!strcmp(file, "diff.clas.exfwang.05"))
	    /* skip data points with cos < 0.35 */
	    {	      
	      if (costheta > 0.35)
		{
		  (*datacount)++;
		  i++;		
		}
	    }
	  else if (!strcmp(file, "diff.clas.poscos.05"))
	    /* skip data points with cos <0 */
	    {
	      if (costheta >=0.0 )
		{
		  (*datacount)++;
		  i++;		
		}
	    }
	}
    }

  fclose(ifp);

  return 0;
  
}

/*!
 * Import the double polarization (Cx and Cz) data published by JLAB in 2007
 *
 * The data are in the (x,z) reference frame!
 */
int import_exp_cxz_clas_07_1_2(Data datapoints[], int* datacount, char* file, int iso, Observable* observ)
{
  int i, lncount, startpoint;
  double costheta=0.0, E_lab=0.0, W=0.0,
    c_x=0.0, c_z=0.0, err_x=0.0, err_z=0.0;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  // Isospin channel?
  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  // Open datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");

  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // dump header of the file
  for(i=0; i<9; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  // Determine file length
  getc(ifp);
  pos = ftell(ifp);
  lncount = line_count(ifp, pos);

  // Reposition filestream at first datapoint
  fseek(ifp, pos, SEEK_SET);

  // Loop over all relevant lines
  for(i = 0; i < lncount; i++)
    {
      // Read datapoint
      if(SC_FSCANF(ifp, "%99s%lf%lf%lf", dump, &E_lab, &W, &costheta) == EOF)
	break;   // the loop is sized by counting newlines; a trailing blank line is not a record
      SC_FSCANF(ifp, "%lf%lf", &c_x, &err_x);
      SC_FSCANF(ifp, "%lf%lf", &c_z, &err_z);

      // If non-trivial datapoint, proceed...
      if (c_x != 0.0 || c_z != 0.0)
	{
	  // Determine systematic error
	  // As described in the ref.: 
	/* When summed in quadrature, we estimate a total
	* global systematic uncertainty for the K + Λ results as
	* 0.03 for cos θK + < 0.55 and ±0.09 for cos θK + > 0.55.
	* We estimate a total global systematic uncertainty for the
	* K + Σ0 results as ±0.03 for cos θK + < 0.35 and ±0.17 for
	* cos θK + > 0.35. The systematic uncertainty in W was
	* ±2 MeV at the bin centers.
	*/ 
	double sys_err=0.0;
	if (iso==1)
	{
		sys_err=0.09;
		if (costheta < .55) sys_err=0.03; 
	}
	else
	{
		sys_err=0.17;
		if (costheta < .35) sys_err=0.03; 
	}
				
	  // Store C_x
	  datapoints[SC_DP(*datacount)].photo.iso = iso;
	  datapoints[SC_DP(*datacount)].photo.ampli = c_x;
	  datapoints[SC_DP(*datacount)].photo.error = sqrt(err_x*err_x + sys_err*sys_err);
	  strcpy(datapoints[SC_DP(*datacount)].photo.observable, "C_x");
	  datapoints[SC_DP(*datacount)].photo.ds_dt = 0;
	  datapoints[SC_DP(*datacount)].photo.ds_du = 0;
	  datapoints[SC_DP(*datacount)].photo.tch = 0;
	  datapoints[SC_DP(*datacount)].photo_prod = 1;
	  datapoints[SC_DP(*datacount)].electro_prod = 0;
	  datapoints[SC_DP(*datacount)].kaoncapture = 0;
	  datapoints[SC_DP(*datacount)].photo.emin = 1000 * E_lab;
	  datapoints[SC_DP(*datacount)].photo.emax = datapoints[SC_DP(*datacount)].photo.emin; /* no range in energy */
	  datapoints[SC_DP(*datacount)].photo.cos = costheta;

	  // Increase datacount
	  if (!strcmp(file, "cxz_clas"))
	  {    
	    (*datacount)++;
	  }
	  else if (!strcmp(file, "cxz_clas.poscos"))
	    /* skip data points with cos < 0.0 */
	  {
	    if (costheta >= 0.0)
	      (*datacount)++;
	  }

	  // Store C_z
	  datapoints[SC_DP(*datacount)].photo.iso = iso;
	  datapoints[SC_DP(*datacount)].photo.ampli = c_z; 
	  datapoints[SC_DP(*datacount)].photo.error = sqrt(err_z*err_z + sys_err*sys_err);
	  strcpy(datapoints[SC_DP(*datacount)].photo.observable, "C_z");
	  datapoints[SC_DP(*datacount)].photo.ds_dt = 0;
	  datapoints[SC_DP(*datacount)].photo.ds_du = 0;
	  datapoints[SC_DP(*datacount)].photo.tch = 0;
	  datapoints[SC_DP(*datacount)].photo_prod = 1;
	  datapoints[SC_DP(*datacount)].electro_prod = 0;
	  datapoints[SC_DP(*datacount)].kaoncapture = 0;
	  datapoints[SC_DP(*datacount)].photo.emin = 1000 * E_lab;
	  datapoints[SC_DP(*datacount)].photo.emax = datapoints[SC_DP(*datacount)].photo.emin; /* no range in energy */
	  datapoints[SC_DP(*datacount)].photo.cos = costheta;

	  // Increase datacount
	  if (!strcmp(file, "cxz_clas"))
	  {    
	    (*datacount)++;
	  }
	  else if (!strcmp(file, "cxz_clas.poscos"))
	    /* skip data points with cos < 0.0 */
	  {
	    if (costheta >= 0.0)
	        (*datacount)++;
	  }
	}
    }
  
  fclose(ifp);

  return 0;
}

/*!
 * Import the photon pol. data from the SPring-8 '03 experiment (iso 1 and 2)
 * R. Zegers et al. Phys. Rev. Lett. (2003) -- nucl-exp/0302005
 */
int import_exp_pho_spring8_03_1_2(Data datapoints[], int* datacount, 
				  char* file, int iso,Observable* observ)
{
  int i, lncount, startpoint;
  double emin, emax;
  double stat, syst;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;
  
  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<24; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);


  for(i = startpoint; i < lncount + startpoint; i++)
    {      
      datapoints[SC_DP(i)].photo.iso = iso;

      strcpy(datapoints[SC_DP(i)].photo.observable, "S");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;

      SC_FSCANF(ifp, "%lf%lf%99s", &emin, &emax, dump);

      datapoints[SC_DP(i)].photo.emin = 1000 * emin;
      datapoints[SC_DP(i)].photo.emax = 1000 * emax;
      
      SC_FSCANF(ifp, "%99s%99s%lf", dump, dump, &datapoints[SC_DP(i)].photo.cos);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.ampli);
      SC_FSCANF(ifp, "%lf%lf%lf", &syst, &stat, &datapoints[SC_DP(i)].photo.error);
      /* statistical + systematical error is taken... (should normally
      * only be statistical one) (but the difference is small, stat
      * error is only 0.01 (0.015) for L/S production */

      (*datacount)++;      
    }

  /* testing */
  /* printf("\n No of datapoints for database %s = %d\n", file, *datacount); */

  fclose(ifp);
  
  return 0;
}

/*!
 * Import the diff.cross sec. data from the SPring-8 '04 experiment-analysis
 * (iso 1 and 2)
 * Correspondence of Sumihama in e-mail.
 */
int import_exp_diff_spring8_04_1_2(Data datapoints[], int* datacount, 
				  char* file, int iso, Observable* observ)
{
  int i, lncount, startpoint;
  double emean;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;
  double cos1, err1, cs1;
  double cos2, err2, cs2;
  double cos3, err3, cs3;

  startpoint = *datacount;
  
  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  do {
    SC_FSCANF(ifp, "%99s", dump);  
  } while(strcmp(dump,"(GeV)"));

  pos = ftell(ifp);

  /*count number of datasets (energy, cos, cs, err) */
  
  lncount = 0;
  do{
    SC_FSCANF(ifp,"%99s", dump);
    lncount++;
  } while(strcmp(dump,"x"));
  lncount--;
  lncount /= 10;
  lncount *= 3; 

  fseek(ifp, pos, SEEK_SET);


  for(i = startpoint; i < lncount + startpoint; i = i+3)
    {      
      datapoints[SC_DP(i)].photo.iso = iso;

      strcpy(datapoints[SC_DP(i)].photo.observable, "diffcs");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;

      strcpy(datapoints[SC_DP(i+1)].photo.observable, "diffcs");
      datapoints[SC_DP(i+1)].photo.ds_dt = 0;
      datapoints[SC_DP(i+1)].photo.ds_du = 0;
      datapoints[SC_DP(i+1)].photo.tch = 0;
      datapoints[SC_DP(i+1)].photo_prod = 1;
      datapoints[SC_DP(i+1)].electro_prod = 0;
      datapoints[SC_DP(i+1)].kaoncapture = 0;

      strcpy(datapoints[SC_DP(i+2)].photo.observable, "diffcs");
      datapoints[SC_DP(i+2)].photo.ds_dt = 0;
      datapoints[SC_DP(i+2)].photo.ds_du = 0;
      datapoints[SC_DP(i+2)].photo.tch = 0;
      datapoints[SC_DP(i+2)].photo_prod = 1;
      datapoints[SC_DP(i+2)].electro_prod = 0;
      datapoints[SC_DP(i+2)].kaoncapture = 0;

      SC_FSCANF(ifp, "%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf", &emean,
	     &cos1, &cs1, &err1,
	     &cos2, &cs2, &err2,
	     &cos3, &cs3, &err3);
      /* errors are statistical only (as they should be) */

      datapoints[SC_DP(i)].photo.emin = 1000 * (emean - 0.025);
      datapoints[SC_DP(i)].photo.emax = 1000 * (emean + 0.025);
      datapoints[SC_DP(i)].photo.ampli = cs1/(2.*PI);
      double sys_err=cs1/(2.*PI)*0.07;
      double err=err1/(2.*PI);
      datapoints[SC_DP(i)].photo.error = sqrt(err*err+sys_err*sys_err);
      datapoints[SC_DP(i)].photo.cos = cos1;
      
      datapoints[SC_DP(i+1)].photo.emin = 1000 * (emean - 0.025);
      datapoints[SC_DP(i+1)].photo.emax = 1000 * (emean + 0.025);
      datapoints[SC_DP(i+1)].photo.ampli = cs2/(2.*PI);
      sys_err=cs2/(2.*PI)*0.07;
      err=err2/(2.*PI);
      datapoints[SC_DP(i+1)].photo.error = sqrt(err*err+sys_err*sys_err);
      datapoints[SC_DP(i+1)].photo.cos = cos2;
      
      datapoints[SC_DP(i+2)].photo.emin = 1000 * (emean - 0.025);
      datapoints[SC_DP(i+2)].photo.emax = 1000 * (emean + 0.025);
      datapoints[SC_DP(i+2)].photo.ampli = cs3/(2.*PI);
      sys_err=cs3/(2.*PI)*0.07;
      err=err3/(2.*PI);
      datapoints[SC_DP(i+2)].photo.error = sqrt(err*err+sys_err*sys_err);
      datapoints[SC_DP(i+2)].photo.cos = cos3;
      
      (*datacount) += 3;      
    }

  /* testing */
  /* printf("\n No of datapoints for database %s = %d\n", file, *datacount); */

  fclose(ifp);
  
  return 0;
}


int import_exp_pho_graal_06_1_2(Data datapoints[], int* datacount, 
				    char* file, int iso,Observable* observ)
{
  int i, lncount, startpoint;
  double wlab_gev; 
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;

  startpoint = *datacount;
  
  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  if(iso == 1)
    {
      if (!strcmp(file,"pho.graal.05"))
	lncount = 66;
      else if (!strcmp(file,"pho.fwang.graal.05"))
	lncount = 33;
    }
  else if(iso == 2)
    {
      if (!strcmp(file,"pho.graal.05"))
	lncount = 42;
      else if (!strcmp(file,"pho.fwang.graal.05"))
	lncount = 21;
    }


  for(i = startpoint; i < lncount + startpoint; i++)
    {      
      datapoints[SC_DP(i)].photo.iso = iso;

      strcpy(datapoints[SC_DP(i)].photo.observable, "S");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;

      SC_FSCANF(ifp, "%lf%99s", &wlab_gev, dump);

      datapoints[SC_DP(i)].photo.emin = 1000 * wlab_gev;
      datapoints[SC_DP(i)].photo.emax = datapoints[SC_DP(i)].photo.emin; /* because no energy-bin */
      
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.cos);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.ampli);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.error);
      /* statistical + systematical error is taken...*/

      (*datacount)++;      
    }

  fclose(ifp);
  
  return 0;

}

int import_exp_rec_graal_06_1_2(Data datapoints[], int* datacount, 
				    char* file, int iso,Observable* observ)
{
  int i, lncount, startpoint;
  double wlab_gev; 
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;

  startpoint = *datacount;
  
  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  if(iso == 1)
    {
      if (!strcmp(file,"rec.graal.05"))
	lncount = 66;
      else if (!strcmp(file,"rec.fwang.graal.05"))
	lncount = 33;
    }
  else if(iso == 2)
    {
      if (!strcmp(file,"rec.graal.05"))
	lncount = 8;
      else if (!strcmp(file,"rec.fwang.graal.05"))
	lncount = 4;
    }


  for(i = startpoint; i < lncount + startpoint; i++)
    {      
      datapoints[SC_DP(i)].photo.iso = iso;

      strcpy(datapoints[SC_DP(i)].photo.observable, "P");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;

      SC_FSCANF(ifp, "%lf%99s", &wlab_gev, dump);

      datapoints[SC_DP(i)].photo.emin = 1000 * wlab_gev;
      datapoints[SC_DP(i)].photo.emax = datapoints[SC_DP(i)].photo.emin; /* because no energy-bin */
      
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.cos);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.ampli);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.error);
      /* statistical + systematical error is taken...*/

      (*datacount)++;      
    }

  fclose(ifp);
  
  return 0;
}

/*!
 * Import the rec. pol. data from the SAPHIR '03 experiment (iso 1 and 2)
 * K.-H. Glander et al., Eur. Phys. J. ??? (2003)
 */
int import_exp_rec_saphir_03_1_2(Data datapoints[], int* datacount, 
				    char* file, int iso,Observable* observ)
{
  int i, k, l, startpoint;
  double w_min, w_max;
  double cos_min, cos_max, nolines;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;


  startpoint = *datacount;

  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  i = startpoint;

  while(strcmp(dump, "error"))
    SC_FSCANF(ifp, "%99s", dump);  
  
  for(k = 0; k < 5; k++)
    SC_FSCANF(ifp, "%99s", dump);  
 
  if(iso == 1)
    {
      if(!strcmp(file,"rec.saphir.03"))
	nolines = 30;
      else if(!strcmp(file,"rec.saphir.fwang.03"))
	nolines = 15;  
    }
  else if(iso == 2) 
    {
      if(!strcmp(file,"rec.saphir.03"))
	nolines = 16;
      else if(!strcmp(file,"rec.saphir.fwang.03"))
	nolines = 8;
    }


  for(l = 0; l < nolines ; l++)
    {
      datapoints[SC_DP(i)].photo.iso = iso;

      SC_FSCANF(ifp, "%lf%99s%lf", &w_min, dump, &w_max);
      datapoints[SC_DP(i)].photo.emin = 1000*w_min;
      datapoints[SC_DP(i)].photo.emax = 1000*w_max;

      SC_FSCANF(ifp, "%lf%lf%lf%lf", &cos_min, &cos_max, 
	     &datapoints[SC_DP(i)].photo.ampli, 
	     &datapoints[SC_DP(i)].photo.error);
      datapoints[SC_DP(i)].photo.cos = (cos_max + cos_min) / 2.0;

      strcpy(datapoints[SC_DP(i)].photo.observable, "P");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;

      /* error is statistical (I think...) */
      
      (*datacount)++;
      i++;
    }
  
  fclose(ifp);

  return 0;
}

/*! 
 * Import the diff. cs. data from the SAPHIR '03 experiment (iso 1 and 2)
 * K.-H. Glander et al., Eur. Phys. J. ??? (2003)
 */
int import_exp_diff_saphir_03_1_2(Data datapoints[], int* datacount, 
				    char* file, int iso,Observable* observ)
{
  int i, j, k, l, nr_e_bins, startpoint;
  double e_range[5];
  double cos_min, cos_max;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;


  startpoint = *datacount;

  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* there are 9 groups of numbers */

  i = startpoint;

  for(j = 0; j < 9; j++)
    {
      while(strcmp(dump, "energybins"))
	SC_FSCANF(ifp, "%99s", dump);  
	
      SC_FSCANF(ifp, "%d", &nr_e_bins);

      for(k = 0; k <= nr_e_bins; k++)
	SC_FSCANF(ifp, "%lf", &e_range[k]);

      for(l = 0; l < 20; l++)
	{
	  SC_FSCANF(ifp, "%lf%lf", &cos_min, &cos_max);
	  for(k = 0; k < nr_e_bins; k++)
	    {
	      datapoints[SC_DP(i)].photo.iso = iso;

	      SC_FSCANF(ifp, "%lf%lf", &datapoints[SC_DP(i)].photo.ampli, 
		     &datapoints[SC_DP(i)].photo.error);
	      SC_FSCANF(ifp, "%99s", dump);
	      /* while( (c = getc(ifp)) != ')'); */

	      strcpy(datapoints[SC_DP(i)].photo.observable, "diffcs");
	      datapoints[SC_DP(i)].photo.ds_dt = 0;
	      datapoints[SC_DP(i)].photo.ds_du = 0;
	      datapoints[SC_DP(i)].photo.tch = 0;
	      datapoints[SC_DP(i)].photo_prod = 1;
	      datapoints[SC_DP(i)].electro_prod = 0;
	      datapoints[SC_DP(i)].kaoncapture = 0;

	      datapoints[SC_DP(i)].photo.emin = 1000 * e_range[k];
	      datapoints[SC_DP(i)].photo.emax = 1000 * e_range[k+1];
	      datapoints[SC_DP(i)].photo.cos = (cos_max + cos_min) / 2.0;

	      if (!strcmp(file, "diff.saphir.03"))
		{
		  /* error is statistical (as it should be) */
		  
		  (*datacount)++;
		  i++;
		}
	      else if (!strcmp(file, "diff.saphir.fwang.03"))
		{
		  if(datapoints[SC_DP(i)].photo.cos > 0.0)
		    {
		      (*datacount)++;
		      i++;
		    }
		}
	    }
	}
    }

  fclose(ifp);

  return 0;
}

/*!
 * Import the tar. pol. data from the BONN '78 experiment (iso 1)
 * K.H. Althoff et al. NP B137 (1978) 269 - 275
 */
int import_exp_tar_bonn_78_1(Data datapoints[], int*  datacount, char *file,Observable* observ)
{
  int i, lncount, startpoint;
  double emin, emax;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.1/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<25; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);


  for(i = startpoint; i < lncount + startpoint; i++)
    {
      datapoints[SC_DP(i)].photo.iso = 1;

      strcpy(datapoints[SC_DP(i)].photo.observable, "T");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;

      SC_FSCANF(ifp, "%lf%99s%lf", &emin, dump, &emax);
      
      datapoints[SC_DP(i)].photo.emin = 1000 * emin;
      datapoints[SC_DP(i)].photo.emax = 1000 * emax;

      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.cos);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.ampli);
      SC_FSCANF(ifp, "%99s%lf", dump, &datapoints[SC_DP(i)].photo.error);

      (*datacount)++;
      
    }
  
  fclose(ifp);

  return 0;
}

/*!
 * Import the diff. cs. data (t) from the SLAC '69 experiment (iso 1 & 2)
 * A.M. Boyarsky et al. PRL 22 (1969) 1131
 */
int import_exp_diff_slac_t_69_1_2(Data datapoints[], int* datacount,
				  char* file, int iso, double mp, 
				  double mk, double my,Observable* observ)
{
  int i, j, lncount, startpoint;
  double energy, w, pk, costheta_k, t;
  double ampli, error;
  char dump[DUMP_SIZE] = "", trychar[40], filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");
  
  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);
 
  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<23; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  /* i count the datapoints, j count the lines in the file */

  for(i = j = startpoint; j < lncount + startpoint; i++, j++)
    {      

      SC_FSCANF(ifp, "%39s", trychar);
      
      if(!strcmp(trychar, "E"))
	{
	  SC_FSCANF(ifp, "%99s%99s%lf", dump, dump, &energy);
	  i--;
	  continue;
	}
      else
	{
	  t = - atof(trychar) * 1e6;
	}

      lorentztrans_photo(energy * 1000, &w, mp);
      pk = construct_pk(w, w, mp, mk, my);
      costheta_k = (t - mk*mk + 2*sqrt(pk*pk + mk*mk)*w ) / (2 * pk * w);

      datapoints[SC_DP(i)].photo.iso = iso;
      
      datapoints[SC_DP(i)].photo.cos = costheta_k;
      datapoints[SC_DP(i)].photo.emin = energy * 1000;
      datapoints[SC_DP(i)].photo.emax = datapoints[SC_DP(i)].photo.emin; /* there is no e-bin */ 
      
      SC_FSCANF(ifp, "%lf%lf", &ampli, &error);
      
      datapoints[SC_DP(i)].photo.ampli = ampli * 1000;
      datapoints[SC_DP(i)].photo.error = error * 1000;
     
      strcpy(datapoints[SC_DP(i)].photo.observable, "diffcs");
      datapoints[SC_DP(i)].photo.ds_dt = 1;
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo.tch = 1;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;
 
      (*datacount)++;

      /* printf("Datapoint %d : datapoints[SC_DP(i)].photo.tch = %d\n" , i, datapoints[SC_DP(i)].photo.tch); */
    }

  fclose(ifp);

  return 0;
}

/*!
 * Import the diff. cs. data (u) from the SLAC '69 experiment (iso 1 & 2)
 * R.L. Anderson et al. PRL 23 (1969) 890
 */
int import_exp_diff_slac_u_69_1_2(Data datapoints[], int* datacount, 
				  char* file, int iso, double mp, 
				  double mk, double my,Observable* observ)
{
  int i, lncount, startpoint;
  double energy, w, pk, costheta_k, u;
  double ampli, error;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");
  
  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<27; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  /* Only one energy for this file!! */
  energy = 4300;

  for(i=0; i < lncount; i++)
    {      
      SC_FSCANF(ifp, "%lf", &u);
      u *= 1e6;
      
      lorentztrans_photo(energy, &w, mp);
      pk = construct_pk(w, w, mp, mk, my);
      costheta_k = (u - my*my + 2*sqrt(pk*pk + my*my)*w ) / (-2 * pk * w);

      datapoints[SC_DP(i)].photo.iso = iso;
      
      datapoints[SC_DP(i)].photo.cos = costheta_k;
      datapoints[SC_DP(i)].photo.emin = energy;
      datapoints[SC_DP(i)].photo.emax = datapoints[SC_DP(i)].photo.emin; /* there is no e-bin */ 
      
      SC_FSCANF(ifp, "%lf%lf", &ampli, &error);
      
      datapoints[SC_DP(i)].photo.ampli = ampli;
      datapoints[SC_DP(i)].photo.error = error;
     
      strcpy(datapoints[SC_DP(i)].photo.observable, "diffcs");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo.ds_du = 1;
      datapoints[SC_DP(i)].photo.tch = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;
 
      /* printf("Datapoint %d : datapoints[SC_DP(i)].photo.tch = %d\n" , i, datapoints[SC_DP(i)].photo.tch); */
      /* printf("Datapoint %d : datapoints[SC_DP(i)].photo.ds_dt = %d\n" , i, datapoints[SC_DP(i)].photo.ds_dt); */

      (*datacount)++;
    }


  fclose(ifp);

  return 0;
}

/*!
 * Import the diff. cs. data from the Jlab E93-018 electroproduction 
 * (iso 1) experiment.
 * R. Mohring et al. PRC ?? (2003) 
 */
int import_exp_jlab_e93_018_1_2(Data datapoints[], int* datacount, char* file, int iso,Observable* observ)
{
  int i, lncount, startpoint;
  double qq, W, costh, diff_t, err_t, diff_l, err_l;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");
  
  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<29; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < 2*lncount + startpoint; i+=2)
    {
      if(SC_FSCANF(ifp, "%lf%lf%lf", &qq, &W, &costh) == EOF)
	break;   // the loop is sized by counting newlines; a trailing blank line is not a record
      SC_FSCANF(ifp, "%lf%99s%lf", &diff_t, dump, &err_t);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff_l, dump, &err_l);

      datapoints[SC_DP(i)].elec.iso = iso;

      strcpy(datapoints[SC_DP(i)].elec.observable, "diff_t");
      datapoints[SC_DP(i)].elec.ds_dt = 0;
      datapoints[SC_DP(i)].photo_prod = 0;
      datapoints[SC_DP(i)].electro_prod = 1;
      datapoints[SC_DP(i)].kaoncapture = 0;

      datapoints[SC_DP(i)].elec.qsquared = qq * 1e6; 
      datapoints[SC_DP(i)].elec.s = W * W * 1e6;
      datapoints[SC_DP(i)].elec.cos = costh;
      datapoints[SC_DP(i)].elec.cos_ang = 1;

      datapoints[SC_DP(i)].elec.ampli = diff_t * 1e-3;
      datapoints[SC_DP(i)].elec.error = err_t * 1e-3;

      (*datacount)++;


      datapoints[SC_DP(i+1)].elec.iso = iso;

      strcpy(datapoints[SC_DP(i+1)].elec.observable, "diff_l");
      datapoints[SC_DP(i+1)].elec.ds_dt = 0;
      datapoints[SC_DP(i+1)].electro_prod = 1;
      
      datapoints[SC_DP(i+1)].elec.qsquared = qq * 1e6; 
      datapoints[SC_DP(i+1)].elec.s = W * W * 1e6;
      datapoints[SC_DP(i+1)].elec.cos = costh;
      datapoints[SC_DP(i+1)].elec.cos_ang = 1;
      
      datapoints[SC_DP(i+1)].elec.ampli = diff_l * 1e-3;
      datapoints[SC_DP(i+1)].elec.error = err_l * 1e-3;

      (*datacount)++;
    }
  
  fclose(ifp);

  return 0;
}


int import_exp_jlab_06_3str_unpol_el_1_2(Data datapoints[], int* datacount, char* file, int iso, Observable* observ){ 
  
  int i, lncount, startpoint;
  double qq, W, costh, beam_energy=0.0;
  double diff_t_l, diff_tt, diff_lt, err_t_l,err_tt, err_lt;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;
  
  startpoint = *datacount;

  // Select the correct isospin channel
  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  // Open the datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // Determine beam energy
  if (!strcmp(file,"lambda-3str-2.567.dat") || 
      !strcmp(file,"lambda-3str-2.567-lt.dat") || 
      !strcmp(file,"sigma0-3str-2.567.dat") ||
      !strcmp(file,"sigma0-3str-2.567-lt.dat"))
    beam_energy = 2567.0; /* in MeV */
  
  else if (!strcmp(file,"lambda-3str-4.056.dat") ||
	   !strcmp(file,"sigma0-3str-4.056.dat"))
    beam_energy = 4056.0; /* in MeV */
  
  else
    error_exit("Error in reading JLAB 2006 data-file!");
  

  // dump header of the file
  SC_FSCANF(ifp, "%99s", dump);  
  while (strcmp(dump,"dsigLT"))
    SC_FSCANF(ifp, "%99s", dump);  
  getc(ifp); // dump "-----" line
  
  // Remember position of
  getc(ifp);
  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);
/*   printf("Line count = %d\n", lncount); */

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < 3*lncount + startpoint; i+=3)
    {
      SC_FSCANF(ifp, "%lf%lf%lf", &qq, &W, &costh);
      SC_FSCANF(ifp, "%lf%lf", &diff_t_l, &err_t_l);
      SC_FSCANF(ifp, "%lf%lf", &diff_tt, &err_tt);
      SC_FSCANF(ifp, "%lf%lf", &diff_lt, &err_lt);

      if (!(fabs(diff_t_l) < STRANGEUFLOW) &&
	  !(fabs(err_t_l) < STRANGEUFLOW)) /* if diff = 0, then no data there */
	{
	  strcpy(datapoints[SC_DP(*datacount)].elec.observable, "diff_t+l");
	  datapoints[SC_DP(*datacount)].elec.cs_convention = 0;
	  datapoints[SC_DP(*datacount)].elec.iso = iso;
	  datapoints[SC_DP(*datacount)].elec.ds_dt = 0;
	  datapoints[SC_DP(*datacount)].photo_prod = 0;
	  datapoints[SC_DP(*datacount)].electro_prod = 1;
	  datapoints[SC_DP(*datacount)].kaoncapture = 0;
	  datapoints[SC_DP(*datacount)].elec.qsquared = qq * 1e6; 
	  datapoints[SC_DP(*datacount)].elec.s = W * W * 1e6;
	  datapoints[SC_DP(*datacount)].elec.cos = costh;
	  datapoints[SC_DP(*datacount)].elec.cos_ang = 1;
	  datapoints[SC_DP(*datacount)].elec.ampli = diff_t_l * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.error = err_t_l * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.beam_ener_input = 1;
	  datapoints[SC_DP(*datacount)].elec.e_beam_ener = beam_energy;

/* 	  printf("Datapt %s: s=%lf, Q2=%lf, cos=%lf, sigU=%lf, err=%lf, beamen=%lf\n" ,  */
/* 		 datapoints[SC_DP(*datacount)].elec.observable, */
/* 		 datapoints[SC_DP(*datacount)].elec.s, */
/* 		 datapoints[SC_DP(*datacount)].elec.qsquared, */
/* 		 datapoints[SC_DP(*datacount)].elec.cos, */
/* 		 datapoints[SC_DP(*datacount)].elec.ampli, */
/* 		 datapoints[SC_DP(*datacount)].elec.error, */
/* 		 datapoints[SC_DP(*datacount)].elec.e_beam_ener); */
	  
	  (*datacount)++;
	}

      if (!(fabs(diff_tt) < STRANGEUFLOW) &&
	  !(fabs(err_tt) < STRANGEUFLOW)) /* if diff = 0, then no data there */
	{
	  strcpy(datapoints[SC_DP(*datacount)].elec.observable, "diff_tt_unpol");
	  datapoints[SC_DP(*datacount)].elec.cs_convention = 0;
	  datapoints[SC_DP(*datacount)].elec.iso = iso;
	  datapoints[SC_DP(*datacount)].elec.ds_dt = 0;
	  datapoints[SC_DP(*datacount)].photo_prod = 0;
	  datapoints[SC_DP(*datacount)].electro_prod = 1;
	  datapoints[SC_DP(*datacount)].kaoncapture = 0;
	  datapoints[SC_DP(*datacount)].elec.qsquared = qq * 1e6; 
	  datapoints[SC_DP(*datacount)].elec.s = W * W * 1e6;
	  datapoints[SC_DP(*datacount)].elec.cos = costh;
	  datapoints[SC_DP(*datacount)].elec.cos_ang = 1;
	  datapoints[SC_DP(*datacount)].elec.ampli = diff_tt * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.error = err_tt * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.beam_ener_input = 1;
	  datapoints[SC_DP(*datacount)].elec.e_beam_ener = beam_energy;
	  
/* 	  printf("Datapt %s: s=%lf, Q2=%lf, cos=%lf, sigTT=%lf, err=%lf, beamen=%lf\n" ,  */
/* 		 datapoints[SC_DP(*datacount)].elec.observable, */
/* 		 datapoints[SC_DP(*datacount)].elec.s, */
/* 		 datapoints[SC_DP(*datacount)].elec.qsquared, */
/* 		 datapoints[SC_DP(*datacount)].elec.cos, */
/* 		 datapoints[SC_DP(*datacount)].elec.ampli, */
/* 		 datapoints[SC_DP(*datacount)].elec.error, */
/* 		 datapoints[SC_DP(*datacount)].elec.e_beam_ener); */

	  (*datacount)++;
	}

      if (!(fabs(diff_lt) < STRANGEUFLOW) &&
	  !(fabs(err_lt) < STRANGEUFLOW)) /* if diff = 0, then no data there */
	{
	  strcpy(datapoints[SC_DP(*datacount)].elec.observable, "diff_tl_unpol");
	  datapoints[SC_DP(*datacount)].elec.cs_convention = 0;
	  datapoints[SC_DP(*datacount)].elec.iso = iso;
	  datapoints[SC_DP(*datacount)].elec.ds_dt = 0;
	  datapoints[SC_DP(*datacount)].photo_prod = 0;
	  datapoints[SC_DP(*datacount)].electro_prod = 1;
	  datapoints[SC_DP(*datacount)].kaoncapture = 0;
	  datapoints[SC_DP(*datacount)].elec.qsquared = qq * 1e6; 
	  datapoints[SC_DP(*datacount)].elec.s = W * W * 1e6;
	  datapoints[SC_DP(*datacount)].elec.cos = costh;
	  datapoints[SC_DP(*datacount)].elec.cos_ang = 1;
	  datapoints[SC_DP(*datacount)].elec.ampli = diff_lt * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.error = err_lt * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.beam_ener_input = 1;
	  datapoints[SC_DP(*datacount)].elec.e_beam_ener = beam_energy;
	
/* 	  printf("Datapt %s: s=%lf, Q2=%lf, cos=%lf, sigLT=%lf, err=%lf, beamen=%lf\n\n" ,  */
/* 		 datapoints[SC_DP(*datacount)].elec.observable, */
/* 		 datapoints[SC_DP(*datacount)].elec.s, */
/* 		 datapoints[SC_DP(*datacount)].elec.qsquared, */
/* 		 datapoints[SC_DP(*datacount)].elec.cos, */
/* 		 datapoints[SC_DP(*datacount)].elec.ampli, */
/* 		 datapoints[SC_DP(*datacount)].elec.error, */
/* 		 datapoints[SC_DP(*datacount)].elec.e_beam_ener); */
  
	  (*datacount)++;
	}    
    }
  
  fclose(ifp);
  
  return 0;
}


int import_exp_jlab_06_4str_unpol_el_1_2(Data datapoints[], int* datacount, char* file, int iso, Observable* observ)
{
  int i, lncount, startpoint;
  double qq, W, costh;
  double diff_l, diff_t, diff_tt, diff_lt, err_l, err_t, err_tt, err_lt;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  // Select correct isospin channel
  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  // Open datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);
  
  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // dump header of the file
  SC_FSCANF(ifp, "%99s", dump);  
  while (strcmp(dump,"dsigLT"))
    SC_FSCANF(ifp, "%99s", dump);  
  getc(ifp);

  // Remember position of first datapoint and count lines
  getc(ifp);
  pos = ftell(ifp);
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  // Store datapoints...
  for(i = startpoint; i < 4*lncount + startpoint; i+=4)
    {
      SC_FSCANF(ifp, "%lf%lf%lf", &qq, &W, &costh);
      SC_FSCANF(ifp, "%lf%lf", &diff_l, &err_l);
      SC_FSCANF(ifp, "%lf%lf", &diff_t, &err_t);
      SC_FSCANF(ifp, "%lf%lf", &diff_tt, &err_tt);
      SC_FSCANF(ifp, "%lf%lf", &diff_lt, &err_lt);

      if (!(fabs(diff_l) < STRANGEUFLOW) &&
	  !(fabs(err_l) < STRANGEUFLOW)) /* if diff = 0, then no data there */
	{
	  strcpy(datapoints[SC_DP(*datacount)].elec.observable, "diff_l");
	  datapoints[SC_DP(*datacount)].elec.cs_convention = 0;
	  datapoints[SC_DP(*datacount)].elec.iso = iso;
	  datapoints[SC_DP(*datacount)].elec.ds_dt = 0;
	  datapoints[SC_DP(*datacount)].photo_prod = 0;
	  datapoints[SC_DP(*datacount)].electro_prod = 1;
	  datapoints[SC_DP(*datacount)].kaoncapture = 0;
	  datapoints[SC_DP(*datacount)].elec.qsquared = qq * 1e6; 
	  datapoints[SC_DP(*datacount)].elec.s = W * W * 1e6;
	  datapoints[SC_DP(*datacount)].elec.cos = costh;
	  datapoints[SC_DP(*datacount)].elec.cos_ang = 1;
	  datapoints[SC_DP(*datacount)].elec.ampli = diff_l * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.error = err_l * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.beam_ener_input = 0;
	  
	  /*printf("Datapt %d: s=%lf, Q2=%lf, cos=%lf, sigL=%lf, err=%lf, beamen=%lf\n" , 
		 i, datapoints[SC_DP(*datacount)].elec.s,
		 datapoints[SC_DP(*datacount)].elec.qsquared,
		 datapoints[SC_DP(*datacount)].elec.cos,
		 datapoints[SC_DP(*datacount)].elec.ampli,
		 datapoints[SC_DP(*datacount)].elec.error,
		 datapoints[SC_DP(*datacount)].elec.e_beam_ener);*/

	  (*datacount)++;
	}


      if (!(fabs(diff_t) < STRANGEUFLOW) &&
	  !(fabs(err_t) < STRANGEUFLOW)) /* if diff = 0, then no data there */
	{
	  strcpy(datapoints[SC_DP(*datacount)].elec.observable, "diff_t");
	  datapoints[SC_DP(*datacount)].elec.cs_convention = 0;
	  datapoints[SC_DP(*datacount)].elec.iso = iso;
	  datapoints[SC_DP(*datacount)].elec.ds_dt = 0;
	  datapoints[SC_DP(*datacount)].photo_prod = 0;
	  datapoints[SC_DP(*datacount)].electro_prod = 1;
	  datapoints[SC_DP(*datacount)].kaoncapture = 0;
	  datapoints[SC_DP(*datacount)].elec.qsquared = qq * 1e6; 
	  datapoints[SC_DP(*datacount)].elec.s = W * W * 1e6;
	  datapoints[SC_DP(*datacount)].elec.cos = costh;
	  datapoints[SC_DP(*datacount)].elec.cos_ang = 1;
	  datapoints[SC_DP(*datacount)].elec.ampli = diff_t * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.error = err_t * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.beam_ener_input = 0;
	  
	  /*printf("Datapt %d: s=%lf, Q2=%lf, cos=%lf, sigT=%lf, err=%lf, beamen=%lf\n" , 
		 i+1, datapoints[SC_DP(*datacount)].elec.s,
		 datapoints[SC_DP(*datacount)].elec.qsquared,
		 datapoints[SC_DP(*datacount)].elec.cos,
		 datapoints[SC_DP(*datacount)].elec.ampli,
		 datapoints[SC_DP(*datacount)].elec.error,
		 datapoints[SC_DP(*datacount)].elec.e_beam_ener);*/
	  
	  (*datacount)++;
	}
      

      if (!(fabs(diff_tt) < STRANGEUFLOW) &&
	  !(fabs(err_tt) < STRANGEUFLOW)) /* if diff = 0, then no data there */
	{
	  strcpy(datapoints[SC_DP(*datacount)].elec.observable, "diff_tt_unpol");
	  datapoints[SC_DP(*datacount)].elec.cs_convention = 0;
	  datapoints[SC_DP(*datacount)].elec.iso = iso;
	  datapoints[SC_DP(*datacount)].elec.ds_dt = 0;
	  datapoints[SC_DP(*datacount)].photo_prod = 0;
	  datapoints[SC_DP(*datacount)].electro_prod = 1;
	  datapoints[SC_DP(*datacount)].kaoncapture = 0;
	  datapoints[SC_DP(*datacount)].elec.qsquared = qq * 1e6; 
	  datapoints[SC_DP(*datacount)].elec.s = W * W * 1e6;
	  datapoints[SC_DP(*datacount)].elec.cos = costh;
	  datapoints[SC_DP(*datacount)].elec.cos_ang = 1;
	  datapoints[SC_DP(*datacount)].elec.ampli = diff_tt * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.error = err_tt * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.beam_ener_input = 0;
	  
	  /*printf("Datapt %d: s=%lf, Q2=%lf, cos=%lf, sigTT=%lf, err=%lf, beamen=%lf\n" , 
		 i+2, datapoints[SC_DP(*datacount)].elec.s,
		 datapoints[SC_DP(*datacount)].elec.qsquared,
		 datapoints[SC_DP(*datacount)].elec.cos,
		 datapoints[SC_DP(*datacount)].elec.ampli,
		 datapoints[SC_DP(*datacount)].elec.error,
		 datapoints[SC_DP(*datacount)].elec.e_beam_ener);*/
	  
	  (*datacount)++;
	}


      if (!(fabs(diff_lt) < STRANGEUFLOW) &&
	  !(fabs(err_lt) < STRANGEUFLOW)) /* if diff = 0, then no data there */
	{
	  strcpy(datapoints[SC_DP(*datacount)].elec.observable, "diff_tl_unpol");
	  datapoints[SC_DP(*datacount)].elec.cs_convention = 0;
	  datapoints[SC_DP(*datacount)].elec.iso = iso;
	  datapoints[SC_DP(*datacount)].elec.ds_dt = 0;
	  datapoints[SC_DP(*datacount)].photo_prod = 0;
	  datapoints[SC_DP(*datacount)].electro_prod = 1;
	  datapoints[SC_DP(*datacount)].kaoncapture = 0;
	  datapoints[SC_DP(*datacount)].elec.qsquared = qq * 1e6;
	  datapoints[SC_DP(*datacount)].elec.s = W * W * 1e6;
	  datapoints[SC_DP(*datacount)].elec.cos = costh;
	  datapoints[SC_DP(*datacount)].elec.cos_ang = 1;
	  datapoints[SC_DP(*datacount)].elec.ampli = diff_lt * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.error = err_lt * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.beam_ener_input = 0;
	  
	  /*printf("Datapt %d: s=%lf, Q2=%lf, cos=%lf, sigLT=%lf, err=%lf, beamen=%lf\n\n" , 
		 i+3, datapoints[SC_DP(*datacount)].elec.s,
		 datapoints[SC_DP(*datacount)].elec.qsquared,
		 datapoints[SC_DP(*datacount)].elec.cos,
		 datapoints[SC_DP(*datacount)].elec.ampli,
		 datapoints[SC_DP(*datacount)].elec.error,
		 datapoints[SC_DP(*datacount)].elec.e_beam_ener);*/
	  
	  (*datacount)++;


	}

      if (!strcmp(file,"lambda-4str-epsphi.dat") ||
	  !strcmp(file,"sigma0-4str-epsphi.dat"))
	{
	/* no epsilon or beam energy is needed here */
	}
      else
	error_exit("Error in reading JLAB 2006 data-file!");
    }
  
  fclose(ifp);
  
  return 0;
}

/*!
 * Import a CLAS dataset with the sigma_lt' data
 * N. Nasseripour et al. (CLAS Collaboration), arXiv:0801.4711 [nucl-ex]
 */
int import_exp_jlab_07_sigma_ltprime_1( Data datapoints[], int* datacount,
					char* file, int iso, Observable* observ)
{
  int i, lncount, startpoint;
  double qq, W, costh, beam_energy=0.0;
  double diff_ltprime, error_ltprime;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  if( iso != 1 ) 
    error_exit("CLAS dataset for sigma_lt' only available for KL-production.\n");

  // Open the datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.1/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // Determine the beam energy
  beam_energy = 2567.0;

  // dump header of the file
  SC_FSCANF(ifp, "%99s", dump);  
  while (strcmp(dump,"dsys"))
    SC_FSCANF(ifp, "%99s", dump);  
  getc(ifp); // dump "-----" line

  // Remember position of
  getc(ifp);
  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);
/*   printf("Line count = %d\n", lncount); */

  
  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < lncount + startpoint; ++i)
    {
      SC_FSCANF(ifp, "%lf%lf%lf", &qq, &W, &costh);
      SC_FSCANF(ifp, "%lf%lf%99s", &diff_ltprime, &error_ltprime, dump);

      if (!(fabs(diff_ltprime) < STRANGEUFLOW) &&
	  !(fabs(error_ltprime) < STRANGEUFLOW)) /* if diff = 0, then no data there */
	{
	  strcpy(datapoints[SC_DP(*datacount)].elec.observable, "diff_tl_epol");
	  datapoints[SC_DP(*datacount)].elec.cs_convention = 0;
	  datapoints[SC_DP(*datacount)].elec.iso = iso;
	  datapoints[SC_DP(*datacount)].elec.ds_dt = 0;
	  datapoints[SC_DP(*datacount)].photo_prod = 0;
	  datapoints[SC_DP(*datacount)].electro_prod = 1;
	  datapoints[SC_DP(*datacount)].kaoncapture = 0;
	  datapoints[SC_DP(*datacount)].elec.qsquared = qq * 1e6; 
	  datapoints[SC_DP(*datacount)].elec.s = W * W * 1e6;
	  datapoints[SC_DP(*datacount)].elec.cos = costh;
	  datapoints[SC_DP(*datacount)].elec.cos_ang = 1;
	  datapoints[SC_DP(*datacount)].elec.ampli = diff_ltprime * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.error = error_ltprime * 1e-3;
	  datapoints[SC_DP(*datacount)].elec.beam_ener_input = 1;
	  datapoints[SC_DP(*datacount)].elec.e_beam_ener = beam_energy;

/* 	  printf("Datapt %s: s=%lf, Q2=%lf, cos=%lf, sigU=%lf, err=%lf, beamen=%lf\n" , */
/* 		 datapoints[SC_DP(*datacount)].elec.observable, */
/* 		 datapoints[SC_DP(*datacount)].elec.s, */
/* 		 datapoints[SC_DP(*datacount)].elec.qsquared, */
/* 		 datapoints[SC_DP(*datacount)].elec.cos, */
/* 		 datapoints[SC_DP(*datacount)].elec.ampli, */
/* 		 datapoints[SC_DP(*datacount)].elec.error, */
/* 		 datapoints[SC_DP(*datacount)].elec.e_beam_ener); */
	  
	  (*datacount)++;
	}
    }

  fclose(ifp);

  return 0;
}

/*!
 * Import the diff. cs. data from three different electroproduction 
 * (iso 1 and 2) experiments:
 *
 * \verbatim
  --> CEA (72)
          C.N. Brown et al. Phys. Rev. Lett. 28, 1086 (1972)
  --> Harvard-Cornell (74)  
          C.J. Bebek et al. Phys. Rev. Lett. 32, 21 (1974)
  --> Harvard-Cornell (77)  
          C.J. Bebek et al. Phys. Rev. D 15, 594 (1977) 
          C.J. Bebek et al. Phys. Rev. D 15, 3082 (1977)
 \endverbatim
 */
int import_exp_harv_cornell_cea_1_2(Data datapoints[], int* datacount, 
				   char* file, int iso,Observable* observ)
{
  int i, lncount, startpoint, headerlength;
  double qq, W, t, diff_t_l, error, eps;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  if(!strcmp(file, "harvard_cornell_77"))
    headerlength = 47;
  else
    headerlength = 40;

  /* dump header of the file */

  for(i=0; i<headerlength; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < lncount + startpoint; i++)
    {
      datapoints[SC_DP(i)].elec.iso = iso;

      strcpy(datapoints[SC_DP(i)].elec.observable, "diff_t+l");
      datapoints[SC_DP(i)].elec.ds_dt = 0;
      datapoints[SC_DP(i)].photo_prod = 0;
      datapoints[SC_DP(i)].electro_prod = 1;
      datapoints[SC_DP(i)].kaoncapture = 0;
   
      SC_FSCANF(ifp, "%lf%lf%lf%99s%lf", &W, &qq, &eps, dump, &t);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff_t_l, dump, &error);
      SC_FSCANF(ifp, "%99s%99s%99s", dump, dump, dump);
      
      datapoints[SC_DP(i)].elec.qsquared = qq * 1e6; 
      datapoints[SC_DP(i)].elec.s = W * W * 1e6;
      datapoints[SC_DP(i)].elec.t = t * 1e6;
      datapoints[SC_DP(i)].elec.cos_ang = 0;

      datapoints[SC_DP(i)].elec.ampli = diff_t_l * 1e-3;
      datapoints[SC_DP(i)].elec.error = error * 1e-3;

      datapoints[SC_DP(i)].elec.eps = eps;
      datapoints[SC_DP(i)].elec.beam_ener_input = 0;
      datapoints[SC_DP(i)].elec.cs_convention = 0;

      (*datacount)++;

    }
  
  fclose(ifp);

  return 0;
}

/*!
 * Import the dummy tot. cs. data (iso 5 and 6)
 */
int import_exp_tot_dummy_5_6(Data datapoints[], int*  datacount, 
			     char* file, int iso,Observable* observ)
{
  int i, lncount, startpoint;
  double energy, error;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  if(iso == 5)
    strcpy(iso_char, "5");
  else if(iso == 6)
    strcpy(iso_char, "6");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<11; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < lncount + startpoint; i++)
    {
      datapoints[SC_DP(i)].photo.iso = iso;

      strcpy(datapoints[SC_DP(i)].photo.observable, "totcs");
      datapoints[SC_DP(i)].photo.ds_dt = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;

      SC_FSCANF(ifp, "%lf", &energy);
	    
      datapoints[SC_DP(i)].photo.emin = energy;
      datapoints[SC_DP(i)].photo.emax = energy;
		
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].photo.ampli);
      SC_FSCANF(ifp, "%99s%lf", dump, &error);
		
      datapoints[SC_DP(i)].photo.error = error;
		
      (*datacount)++;
    }
	
  fclose(ifp);

  return 0;
}

/*!
 * Import the photon pol. data from the SLAC '79 experiment (iso 1 and 2)
 * D.J. Quinn et al., Phys. Rev. D20, 1553 (1979)
 */
int import_exp_pho_slac_t_79_1_2(Data datapoints[], int* datacount, 
				 char* file, int iso, 
			     double mp, double mk, double my,Observable* observ)
{
  int i, lncount, startpoint;
  double emin, phopol, error, t, t_abs, cos_th;
  double w, pk;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;
  
  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");


  /* dump header of the file */

  SC_FSCANF(ifp, "%99s", dump); 
  while(strcmp(dump, "error"))
    SC_FSCANF(ifp, "%99s", dump);

  for(i=0; i<4; i++)
    SC_FSCANF(ifp, "%99s", dump); /* read "+++"'s */



  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);


  for(i = startpoint; i < lncount + startpoint; i++)
    {      
      datapoints[SC_DP(i)].photo.iso = iso; 

      strcpy(datapoints[SC_DP(i)].photo.observable, "S");

      datapoints[SC_DP(i)].photo.ds_dt = 1; /* this doesn't matter,
				      * conversion is only done in
				      * cross-section anyway */
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;
      datapoints[SC_DP(i)].photo.tch = 1;     


      SC_FSCANF(ifp, "%lf%lf%lf%lf", &emin, &t_abs, &phopol, &error);


      datapoints[SC_DP(i)].photo.emin = 1000 * emin;
      datapoints[SC_DP(i)].photo.emax = datapoints[SC_DP(i)].photo.emin; /* there is no e-bin */
      datapoints[SC_DP(i)].photo.ampli = phopol;
      datapoints[SC_DP(i)].photo.error = error;

      /* masses in MeV -> convert everything to MeV */
      t = -t_abs * 1.0e+06;
      lorentztrans_photo(emin * 1000, &w, mp); 
      pk = construct_pk(w, w, mp, mk, my);
      cos_th = (t - mk*mk + 2*sqrt(pk*pk + mk*mk)*w ) / (2 * pk * w);

      datapoints[SC_DP(i)].photo.cos = cos_th;

      (*datacount)++; 


    }


  fclose(ifp);
  
  return 0;
}

/*!
 * Import the recoil asymm data from the DESY '72 experiment 
 * (iso 1 only)
 * G. Vogel et al., Phys. Lett. B40, 513 (1972)
 */
int import_exp_rec_desy_t_72_1(Data datapoints[], int* datacount, 
			   char* file, int iso, 
			   double mp, double mk, double my,Observable* observ)
{
  int i, lncount, startpoint;
  double emin, recpol, error, t, t_abs, cos_th;
  double w, pk;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;
  
  if(iso == 1)
    strcpy(iso_char, "1");
  else if(iso == 2)
    strcpy(iso_char, "2");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");


  /* dump header of the file */

  SC_FSCANF(ifp, "%99s", dump); 
  while(strcmp(dump, "error"))
    SC_FSCANF(ifp, "%99s", dump);

  for(i=0; i<4; i++)
    SC_FSCANF(ifp, "%99s", dump); /* read "+++"'s */



  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);


  for(i = startpoint; i < lncount + startpoint; i++)
    {      
      datapoints[SC_DP(i)].photo.iso = iso; 

      strcpy(datapoints[SC_DP(i)].photo.observable, "P");

      datapoints[SC_DP(i)].photo.ds_dt = 1; /* this doesn't matter,
				      * conversion is only done in
				      * cross-section anyway */
      datapoints[SC_DP(i)].photo.ds_du = 0;
      datapoints[SC_DP(i)].photo_prod = 1;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;
      datapoints[SC_DP(i)].photo.tch = 1;     


      SC_FSCANF(ifp, "%lf%lf%lf%lf", &emin, &t_abs, &recpol, &error);


      datapoints[SC_DP(i)].photo.emin = 1000 * emin;
      datapoints[SC_DP(i)].photo.emax = datapoints[SC_DP(i)].photo.emin; /* this is done when there
							    * is only 1 energy */
      datapoints[SC_DP(i)].photo.ampli = recpol;
      datapoints[SC_DP(i)].photo.error = error;

      /* masses in MeV -> convert everything to MeV */
      t = -t_abs * 1.0e+06;
      lorentztrans_photo(emin * 1000, &w, mp); 
      pk = construct_pk(w, w, mp, mk, my);
      cos_th = (t - mk*mk + 2*sqrt(pk*pk + mk*mk)*w ) / (2 * pk * w);

      datapoints[SC_DP(i)].photo.cos = cos_th;

      (*datacount)++;      

      datapoints[SC_DP(i)].photo.tch = 1;
    }


  fclose(ifp);
  
  return 0;
}

/*!
 * Import the LEPS dataset from K.Hicks et al., PRC 76,042201 (2007)
 * --> diff. cross sections (function of u)
 */
int import_exp_u_leps_07_1( Data datapoints[], int* datacount,
			    char* file, Observable* observ)
{
  int i, lncount, startpoint;
  double costhLcm,w,emin,emax,u,u1,u2,umax, pk;
  double amplitude, error;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  // Open the datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.1/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // dump header of the file
  SC_FSCANF(ifp, "%99s", dump);  
  while (strcmp(dump,"dz"))
    SC_FSCANF(ifp, "%99s", dump);  

  // Remember position of
  getc(ifp);
  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);
/*   printf("Line count = %d\n", lncount); */

  
  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < lncount + startpoint - 1; ++i)
    {
      SC_FSCANF(ifp, "%lf%lf%lf%lf", &emin, &emax, &u1, &u2);
      SC_FSCANF(ifp, "%lf%lf", &amplitude, &error);

      // transform u-u_max to costhkcm
      lorentztrans_photo((emax+emin)*1e3/2.0,&w,M_P);
      pk = construct_pk(w,w,M_P, M_KP, M_L);
      umax = M_L*M_L - 2*w*( sqrt(pk*pk+M_L*M_L) - pk );
      u = (u2+u1)*1e6/2.0 + umax;
      costhLcm = ( u - M_L*M_L + 2*w*sqrt(pk*pk+M_L*M_L) ) / ( 2*w*pk );
	
      strcpy(datapoints[SC_DP(*datacount)].photo.observable, "diffcs");
      datapoints[SC_DP(*datacount)].iso = 1;
      datapoints[SC_DP(*datacount)].photo.iso = 1;
      datapoints[SC_DP(*datacount)].photo.ds_dt = 0;
      datapoints[SC_DP(*datacount)].photo.ds_du = 1;
      datapoints[SC_DP(*datacount)].photo_prod = 1;
      datapoints[SC_DP(*datacount)].electro_prod = 0;
      datapoints[SC_DP(*datacount)].kaoncapture = 0;
      datapoints[SC_DP(*datacount)].photo.emin = emin*1e3;
      datapoints[SC_DP(*datacount)].photo.emax = emax*1e3;
      datapoints[SC_DP(*datacount)].photo.cos = -1.0*costhLcm;
      datapoints[SC_DP(*datacount)].photo.ampli = amplitude;
      datapoints[SC_DP(*datacount)].photo.error = error;

      //printf("%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\n",emin,emax,w,pk,umax,u,costhLcm,amplitude);
	  
      (*datacount)++;
      
    }

  fclose(ifp);

  return 0;
}

/*
 * Import the LEPS dataset from K.Hicks et al., PRC 76,042201 (2007):
 * photon asymmetries and diff. cross sections (function of cos)
 */
int import_exp_cos_leps_07_1( Data datapoints[], int* datacount,
			      char* file, Observable* observ)
{
  int i, lncount, startpoint;
  double cos1,cos2,emin,emax;
  double amplitude, error;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  // Open the datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.1/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // dump header of the file
  SC_FSCANF(ifp, "%99s", dump);  
  while (strcmp(dump,"dz"))
    SC_FSCANF(ifp, "%99s", dump);  

  // Remember position of
  getc(ifp);
  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);
/*   printf("Line count = %d\n", lncount); */

  
  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < lncount + startpoint - 1; ++i)
    {
      SC_FSCANF(ifp, "%lf%lf%lf%lf", &cos1, &cos2, &emin, &emax);
      SC_FSCANF(ifp, "%lf%lf", &amplitude, &error);

      if(!strcmp(file,"pho.leps.07")) {
	strcpy(datapoints[SC_DP(*datacount)].photo.observable, "S");
	datapoints[SC_DP(*datacount)].photo.ampli = amplitude;
	double sys_err = amplitude*0.075;
	datapoints[SC_DP(*datacount)].photo.error = sqrt(error*error+sys_err*sys_err);
      }
      else {
	strcpy(datapoints[SC_DP(*datacount)].photo.observable, "diffcs");
	datapoints[SC_DP(*datacount)].photo.ampli = amplitude/2.0/PI;
	// Systematic	 error amounts to 7.5% of the measured dcs
	double sys_err = amplitude*0.075/2.0/PI;
	double err = error/2.0/PI;
	datapoints[SC_DP(*datacount)].photo.error = sqrt(err*err+sys_err*sys_err);
      }
      datapoints[SC_DP(*datacount)].iso = 1;
      datapoints[SC_DP(*datacount)].photo.iso = 1;
      datapoints[SC_DP(*datacount)].photo.ds_dt = 0;
      datapoints[SC_DP(*datacount)].photo.ds_du = 0;
      datapoints[SC_DP(*datacount)].photo_prod = 1;
      datapoints[SC_DP(*datacount)].electro_prod = 0;
      datapoints[SC_DP(*datacount)].kaoncapture = 0;
      datapoints[SC_DP(*datacount)].photo.emin = emin*1e3;
      datapoints[SC_DP(*datacount)].photo.emax = emax*1e3;
      datapoints[SC_DP(*datacount)].photo.cos = (cos1+cos2)/(-2.0);

      //printf("%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\n",emin,emax,w,pk,umax,u,costhLcm,amplitude);
	  
      (*datacount)++;
      
    }

  fclose(ifp);

  return 0;
}

/*!
 * Import the GRAAL dataset from A.Lleres et al., arXiv:0807.3839[nucl-ex] (2008)
 * --> target asymmetries
 */
int import_exp_tar_graal_08_1( Data datapoints[], int* datacount,
			       char* file, Observable* observ)
{
  int i, lncount, startpoint;
  double wlab,theta;
  double amplitude, error;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  // Open the datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.1/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // dump header of the file
  SC_FSCANF(ifp, "%99s", dump);  
  while (strcmp(dump,"err"))
    SC_FSCANF(ifp, "%99s", dump);  

  // dump 4 times -----
  for(i=0; i<4; ++i)
    SC_FSCANF(ifp, "%99s", dump); 

  // Remember position of
  getc(ifp);
  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);
/*   printf("Line count = %d\n", lncount); */

  
  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < lncount + startpoint ; ++i)
    {
      SC_FSCANF(ifp, "%lf%lf", &wlab, &theta);
      SC_FSCANF(ifp, "%lf%lf", &amplitude, &error);

      strcpy(datapoints[SC_DP(*datacount)].photo.observable, "T");
      datapoints[SC_DP(*datacount)].iso = 1;
      datapoints[SC_DP(*datacount)].photo.iso = 1;
      datapoints[SC_DP(*datacount)].photo.ds_dt = 0;
      datapoints[SC_DP(*datacount)].photo.ds_du = 0;
      datapoints[SC_DP(*datacount)].photo_prod = 1;
      datapoints[SC_DP(*datacount)].electro_prod = 0;
      datapoints[SC_DP(*datacount)].kaoncapture = 0;
      datapoints[SC_DP(*datacount)].photo.emin = wlab*1e3;
      datapoints[SC_DP(*datacount)].photo.emax = wlab*1e3;
      datapoints[SC_DP(*datacount)].photo.cos = cos(theta/180.*PI);
      datapoints[SC_DP(*datacount)].photo.ampli = amplitude;
      datapoints[SC_DP(*datacount)].photo.error = error;

      //printf("%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\t%lf\n",emin,emax,w,pk,umax,u,costhLcm,amplitude);
	  
      (*datacount)++;
      
    }

  fclose(ifp);

  return 0;
}

/*!
 * Import the GRAAL dataset from A.Lleres et al., arXiv:0807.3839[nucl-ex] (2008)
 * --> beam(l)-recoil asymmetries
 */
int import_exp_olt_graal_08_1( Data datapoints[], int* datacount,
			       char* file, Observable* observ)
{
  int i, lncount, startpoint;
  double wlab,theta;
  double ol,ot, ol_error, ot_error;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  // Open the datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.1/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // dump header of the file
  SC_FSCANF(ifp, "%99s", dump);  
  while (strcmp(dump,"err"))
    SC_FSCANF(ifp, "%99s", dump);  

  // dump O_t, err and 6 times -----
  for(i=0; i<8; ++i)
    SC_FSCANF(ifp, "%99s", dump); 

  // Remember position of
  getc(ifp);
  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);
/*   printf("Line count = %d\n", lncount); */

  
  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < lncount + startpoint; ++i)
    {
      SC_FSCANF(ifp, "%lf%lf", &wlab, &theta);
      SC_FSCANF(ifp, "%lf%lf%lf%lf", &ol, &ol_error,&ot, &ot_error);

      strcpy(datapoints[SC_DP(*datacount)].photo.observable, "O_zp");
      datapoints[SC_DP(*datacount)].iso = 1;
      datapoints[SC_DP(*datacount)].photo.iso = 1;
      datapoints[SC_DP(*datacount)].photo.ds_dt = 0;
      datapoints[SC_DP(*datacount)].photo.ds_du = 0;
      datapoints[SC_DP(*datacount)].photo_prod = 1;
      datapoints[SC_DP(*datacount)].electro_prod = 0;
      datapoints[SC_DP(*datacount)].kaoncapture = 0;
      datapoints[SC_DP(*datacount)].photo.emin = wlab*1e3;
      datapoints[SC_DP(*datacount)].photo.emax = wlab*1e3;
      datapoints[SC_DP(*datacount)].photo.cos = cos(theta/180.*PI);
      datapoints[SC_DP(*datacount)].photo.ampli = -1.0 * ol;
      datapoints[SC_DP(*datacount)].photo.error = ol_error;

      (*datacount)++;
      
      strcpy(datapoints[SC_DP(*datacount)].photo.observable, "O_xp");
      datapoints[SC_DP(*datacount)].iso = 1;
      datapoints[SC_DP(*datacount)].photo.iso = 1;
      datapoints[SC_DP(*datacount)].photo.ds_dt = 0;
      datapoints[SC_DP(*datacount)].photo.ds_du = 0;
      datapoints[SC_DP(*datacount)].photo_prod = 1;
      datapoints[SC_DP(*datacount)].electro_prod = 0;
      datapoints[SC_DP(*datacount)].kaoncapture = 0;
      datapoints[SC_DP(*datacount)].photo.emin = wlab*1e3;
      datapoints[SC_DP(*datacount)].photo.emax = wlab*1e3;
      datapoints[SC_DP(*datacount)].photo.cos = cos(theta/180.*PI);
      datapoints[SC_DP(*datacount)].photo.ampli = -1.0 * ot;
      datapoints[SC_DP(*datacount)].photo.error = ot_error;

      (*datacount)++;
    }

  fclose(ifp);

  return 0;
}

/* 
 * Import the radiative capture data from the brookhaven experiment
 * (iso 1 and 2):
 *
 * D.A. Whitehouse et al. Phys. Rev. Lett. 63, 1352 (1989)
 */
int import_exp_brookhaven_stopped_kaoncap_11_12(Data datapoints[], 
						int* datacount, char* file, 
						int iso,Observable* observ)
{
  int i, start, headerlength;
  double ratio, staterr, syserr;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;


  start = *datacount;

  if(iso == 11)
    strcpy(iso_char, "11");
  else if(iso == 12)
    strcpy(iso_char, "12");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "radcap/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

 
  headerlength = 23;
 
  /* dump header of the file */

  for(i=0; i<headerlength; i++)
    SC_FSCANF(ifp, "%99s", dump);  


  strcpy(datapoints[SC_DP(start)].kaoncap.observable,"bran");
  datapoints[SC_DP(start)].photo_prod = 0;
  datapoints[SC_DP(start)].electro_prod = 0;
  datapoints[SC_DP(start)].kaoncapture = 1;
  
  
  SC_FSCANF(ifp, "%lf%99s%lf%99s%lf", &ratio, dump, &staterr, dump, &syserr);

  datapoints[SC_DP(start)].kaoncap.pk = 0.0; 
  /* Used to be
     datapoints[SC_DP(start)].kaoncap.ratio = ratio * 1e-3; 
  */
  datapoints[SC_DP(start)].kaoncap.ampli = ratio * 1e-3; 
  datapoints[SC_DP(start)].kaoncap.error = 
    sqrt(staterr*staterr + syserr*syserr) * 1e-3;
  
  (*datacount)++;

  datapoints[SC_DP(start)].kaoncap.iso = iso;  
  
  fclose(ifp);

  return 0;
}

/*!
 * Import the diff. cs. data from the Crystal Ball experiment (iso 1)
 * for the kaon capture process.  
 *
 * Dissertation of Nakorn Phaisangittisakul
 */
int import_exp_diff_crystalball_kaoncap_11(Data datapoints[], int* datacount, 
					   char* file,Observable* observ)
{
  int i, lncount, startpoint, headerlength;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  strcpy(iso_char, "11");
  
  strcpy(filename, observ->dataFolder);
  strcat(filename, "radcap/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  headerlength = 20;

  /* dump header of the file */

  for(i=0; i < headerlength; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);  
  lncount = line_count(ifp, pos);
  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < lncount + startpoint; i++)
    {
      datapoints[SC_DP(i)].kaoncap.iso = 1;  

      strcpy(datapoints[SC_DP(i)].kaoncap.observable,"diffcs");
      
      datapoints[SC_DP(i)].photo_prod = 0;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 1;

      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.pk);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.cos);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.ampli);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.error);
      
      (*datacount)++;
      
    }

  fclose(ifp);

  return 0;
}

/*!
 * Import the tot. cs. data from the Crystal Ball experiment (iso 1)
 * for the kaon capture process.  
 *
 * Dissertation of Nakorn Phaisangittisakul
 */
int import_exp_tot_crystalball_kaoncap_11(Data datapoints[], int*  datacount, 
					  char* file,Observable* observ)
{
  int i, lncount, startpoint, headerlength;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  strcpy(iso_char, "11");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "radcap/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  headerlength = 18;

  for(i=0; i < headerlength; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  getc(ifp);
  getc(ifp);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos); 

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < lncount + startpoint; i++)
    {
      datapoints[SC_DP(i)].kaoncap.iso = 1; 

      strcpy(datapoints[SC_DP(i)].kaoncap.observable, "ptcs");
      
      datapoints[SC_DP(i)].photo_prod = 0;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 1;
      datapoints[SC_DP(i)].kaoncap.cosmax = 0.8;
      datapoints[SC_DP(i)].kaoncap.cosmin = -0.8;
     
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.pk);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.ampli);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.error);	
		
      (*datacount)++;
    }
	
  fclose(ifp);

  return 0;
}

/*!
 * Import the diff. cs. data from the Crystal Ball experiment (iso 11)
 * for the kaon capture process. Analysis from 2009.
 *
 * Contact/paper from Sergey Prakhov.
 */
int import_exp_diff_cb2009_kaoncap_11(Data datapoints[], int* datacount, 
				      char* file,Observable* observ)
{
  int i, j, k, lncount, startpoint;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  double pk[8], err_pk[8];

  startpoint = *datacount;

  strcpy(iso_char, "11");
  
  strcpy(filename, observ->dataFolder);
  strcat(filename, "radcap/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* headerlength = 66; */

  /* look for first row with the values of the kaon momenta */
  strcpy(dump,"start");
  do
    SC_FSCANF(ifp, "%99s", dump);
  while(strcmp(dump,"pK"));

  /* read the eight values of pK */
  for (i=0; i<8; i++)
    SC_FSCANF(ifp, "%lf", &(pk[i]));

  /* dump the err_pk string */
  SC_FSCANF(ifp, "%99s", dump);

  /* read the eight values of err_pK */
  for (i=0; i<8; i++)
    SC_FSCANF(ifp, "%lf", &(err_pk[i]));
  
  /* dump some more text */
  do
    SC_FSCANF(ifp, "%99s", dump);
  while(strcmp(dump,"bars."));

  /* number of datapoints in this file */
  lncount = 92;

  i = startpoint;
  for (k=0; k<11; k++)
    {
      SC_FSCANF(ifp, "%99s", dump);
      for (j=0; j<8; j++)
	{
	  datapoints[SC_DP(i)].kaoncap.iso = 11;  
	  
	  strcpy(datapoints[SC_DP(i)].kaoncap.observable,"diffcs");
	  
	  datapoints[SC_DP(i)].photo_prod = 0;
	  datapoints[SC_DP(i)].electro_prod = 0;
	  datapoints[SC_DP(i)].kaoncapture = 1;

	  datapoints[SC_DP(i)].kaoncap.pk = pk[j];
	  datapoints[SC_DP(i)].kaoncap.err_pk = err_pk[j];
	  datapoints[SC_DP(i)].kaoncap.cos = -11.0/12.0+((double)k)/6.0;
	  datapoints[SC_DP(i)].kaoncap.err_cos = 1.0/12.0;

	  SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.ampli);
	  i++;
	}
      i -= 8;
      SC_FSCANF(ifp, "%99s", dump);
      for (j=0; j<8; j++)
	{
	  SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.error);
	  i++;
	}
      (*datacount) += 8;
    }
  for (k=11; k<12; k++)
    {
      SC_FSCANF(ifp, "%99s", dump);
      for (j=0; j<4; j++)
	{
	  datapoints[SC_DP(i)].kaoncap.iso = 11;  
	  
	  strcpy(datapoints[SC_DP(i)].kaoncap.observable,"diffcs");
	  
	  datapoints[SC_DP(i)].photo_prod = 0;
	  datapoints[SC_DP(i)].electro_prod = 0;
	  datapoints[SC_DP(i)].kaoncapture = 1;

	  datapoints[SC_DP(i)].kaoncap.pk = pk[j];
	  datapoints[SC_DP(i)].kaoncap.err_pk = err_pk[j];
	  datapoints[SC_DP(i)].kaoncap.cos = -11.0/12.0+((double)k)/6.0;
	  datapoints[SC_DP(i)].kaoncap.err_cos = 1.0/12.0;

	  SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.ampli);
	  i++;
	}
      i -= 4;
      for (j=0; j<5; j++)
	SC_FSCANF(ifp, "%99s", dump);
      for (j=0; j<4; j++)
	{
	  SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.error);
	  i++;
	}
      (*datacount) += 4;
    }

  /*  Test  */
  if ( (startpoint+lncount) != (*datacount) )
    error_exit("Wrong counting of the data points in this file!\n");

  fclose(ifp);

  return 0;
}

/*!
 * Import the total cs. data from the Crystal Ball experiment (iso 11)
 * for the kaon capture process. Analysis from 2009.
 *
 * Contact/paper from Sergey Prakhov.
 */
int import_exp_tot_cb2009_kaoncap_11(Data datapoints[], int* datacount, 
				     char* file,Observable* observ)
{
  int i, lncount, startpoint;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;

  startpoint = *datacount;

  strcpy(iso_char, "11");
  
  strcpy(filename, observ->dataFolder);
  strcat(filename, "radcap/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* look for the ending of the text */
  strcpy(dump,"start");
  do
    SC_FSCANF(ifp, "%99s", dump);
  while(strcmp(dump,"err_cs"));

  /* number of datapoints in this file */
  lncount = 8;

  for (i=startpoint; i<startpoint+lncount; i++)
    {
      datapoints[SC_DP(i)].kaoncap.iso = 11;  
      
      strcpy(datapoints[SC_DP(i)].kaoncap.observable,"totcs");
      
      datapoints[SC_DP(i)].photo_prod = 0;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 1;
      /* For the moment, we're treating these data points as total cross sections
	 and not partial total cross sections, awaiting comments from Sergey.
      datapoints[SC_DP(i)].kaoncap.cosmax = 1.0;
      datapoints[SC_DP(i)].kaoncap.cosmin = -1.0;
      */

      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.pk);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.err_pk);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.ampli);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.error);

      (*datacount)++;
    }

  /*  Test  */
  if ( (startpoint+lncount) != (*datacount) )
    error_exit("Wrong counting of the data points in this file!\n");

  fclose(ifp);

  return 0;
}

/*!
 * Import the diff. cs. data from the Crystal Ball experiment (iso 12)
 * for the kaon capture process. Analysis from 2008-2009.
 *
 * Contact/paper from Sergey Prakhov.
 */
int import_exp_diff_cb2009_kaoncap_12(Data datapoints[], int* datacount, 
				      char* file,Observable* observ)
{
  int i, j, k, lncount, startpoint;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  double pk[8], err_pk[8];

  startpoint = *datacount;

  strcpy(iso_char, "12");
  
  strcpy(filename, observ->dataFolder);
  strcat(filename, "radcap/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* headerlength = 66; */

  /* look for first row with the values of the kaon momenta */
  strcpy(dump,"start");
  do
    SC_FSCANF(ifp, "%99s", dump);
  while(strcmp(dump,"pK"));

  /* read the eight values of pK */
  for (i=0; i<8; i++)
    SC_FSCANF(ifp, "%lf", &(pk[i]));

  /* dump the err_pk string */
  SC_FSCANF(ifp, "%99s", dump);

  /* read the eight values of err_pK */
  for (i=0; i<8; i++)
    SC_FSCANF(ifp, "%lf", &(err_pk[i]));
  
  /* dump some more text */
  do
    SC_FSCANF(ifp, "%99s", dump);
  while(strcmp(dump,"bars."));

  /* number of datapoints in this file */
  lncount = 96;

  i = startpoint;
  for (k=0; k<12; k++)
    {
      SC_FSCANF(ifp, "%99s", dump);
      for (j=0; j<8; j++)
	{
	  datapoints[SC_DP(i)].kaoncap.iso = 12;  
	  
	  strcpy(datapoints[SC_DP(i)].kaoncap.observable,"diffcs");
	  
	  datapoints[SC_DP(i)].photo_prod = 0;
	  datapoints[SC_DP(i)].electro_prod = 0;
	  datapoints[SC_DP(i)].kaoncapture = 1;

	  datapoints[SC_DP(i)].kaoncap.pk = pk[j];
	  datapoints[SC_DP(i)].kaoncap.err_pk = err_pk[j];
	  datapoints[SC_DP(i)].kaoncap.cos = -11.0/12.0+((double)k)/6.0;
	  datapoints[SC_DP(i)].kaoncap.err_cos = 1.0/12.0;

	  SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.ampli);
	  i++;
	}
      i -= 8;
      SC_FSCANF(ifp, "%99s", dump);
      for (j=0; j<8; j++)
	{
	  SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.error);
	  i++;
	}
      (*datacount) += 8;
    }
  
  /*  Test  */
  if ( (startpoint+lncount) != (*datacount) )
    error_exit("Wrong counting of the data points in this file!\n");
  
  fclose(ifp);
  
  return 0;
}

/*!
 * Import the total cs. data from the Crystal Ball experiment (iso 11)
 * for the kaon capture process. Analysis from 2009.
 *
 * Contact/paper from Sergey Prakhov.
 *
 * Publication: Stanislaus et. al., PRC79, 015203 (2009), 8 pages.
 *
 */
int import_exp_tot_cb2009_kaoncap_12(Data datapoints[], int* datacount, 
				     char* file,Observable* observ)
{
  int i, lncount, startpoint;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;

  startpoint = *datacount;

  strcpy(iso_char, "12");
  
  strcpy(filename, observ->dataFolder);
  strcat(filename, "radcap/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* look for the ending of the text */
  strcpy(dump,"start");
  do
    SC_FSCANF(ifp, "%99s", dump);
  while(strcmp(dump,"err_cs"));

  /* number of datapoints in this file */
  lncount = 8;

  for (i=startpoint; i<startpoint+lncount; i++)
    {
      datapoints[SC_DP(i)].kaoncap.iso = 12;  
      
      strcpy(datapoints[SC_DP(i)].kaoncap.observable,"totcs");
      
      datapoints[SC_DP(i)].photo_prod = 0;
      datapoints[SC_DP(i)].electro_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 1;
      
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.pk);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.err_pk);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.ampli);
      SC_FSCANF(ifp, "%lf", &datapoints[SC_DP(i)].kaoncap.error);

      (*datacount)++;
    }
  
  /*  Test  */
  if ( (startpoint+lncount) != (*datacount) )
    error_exit("Wrong counting of the data points in this file!\n");

  fclose(ifp);
  
  return 0;
}

/*!
 * Import data from the LEPS experiment: Kohri et al.,PRL 97, 082003 (2006).
 *
 * The paper has 4 datasets:
 * \verbatim
                           - g p -> K+ S0    diff. cross sections
                           - g p -> K+ S0    photon asymmetries
                           - g n -> K+ S-    diff. cross sections
                           - g n -> K+ S-    photon asymmetries
 \endverbatim
 *                           
 */
int import_exp_kohri_prl_06(Data datapoints[], int* datacount, char* file, 
			    int iso, Observable* observ)
{
  int i, lncount, startpoint;
  double cos, wlab, data, error;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING];
  FILE* ifp;
  long pos;
  
  startpoint = *datacount;

  // Open datafile
  if(snprintf(filename, sizeof(filename), "%sphoto/iso.%d/%s", observ->dataFolder, iso, file) >= (int)sizeof(filename))
    error_exit("The path of the data file is too long!\n");
  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // dump header
  SC_FSCANF(ifp, "%99s", dump); 
  while(strcmp(dump, "dz"))
    SC_FSCANF(ifp, "%99s", dump);

  // remember this position
  getc(ifp);
  pos = ftell(ifp);

  lncount = line_count(ifp, pos);
  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < lncount + startpoint; ++i)
    {
      if(SC_FSCANF(ifp, "%lf%lf%lf%lf", &cos,&wlab,&data,&error) == EOF)
	break;   // the loop is sized by counting newlines; a trailing blank line is not a record

      datapoints[SC_DP(*datacount)].iso = iso;
      datapoints[SC_DP(*datacount)].photo.iso = iso;
      datapoints[SC_DP(*datacount)].photo.ds_dt = 0;
      datapoints[SC_DP(*datacount)].photo.ds_du = 0;
      datapoints[SC_DP(*datacount)].photo_prod = 1;
      datapoints[SC_DP(*datacount)].electro_prod = 0;
      datapoints[SC_DP(*datacount)].kaoncapture = 0;
      datapoints[SC_DP(*datacount)].photo.emin = wlab*1e3;
      datapoints[SC_DP(*datacount)].photo.emax = wlab*1e3;
      datapoints[SC_DP(*datacount)].photo.cos = cos;

      if(!strcmp(file,"diff.leps.06")) {
	strcpy(datapoints[SC_DP(*datacount)].photo.observable, "diffcs");
	datapoints[SC_DP(*datacount)].photo.ampli = data/2.0/PI;
	datapoints[SC_DP(*datacount)].photo.error = error/2.0/PI;
      }
      else if(!strcmp(file,"pho.leps.06")) {
	strcpy(datapoints[SC_DP(*datacount)].photo.observable, "S");
	datapoints[SC_DP(*datacount)].photo.ampli = data;
	datapoints[SC_DP(*datacount)].photo.error = error;
      }
      else
	error_exit("Wrong data file!");

      (*datacount)++;
    }

  fclose(ifp);

  return 0;
}

/*!
 * Import a CLAS dataset for the separated unpolarized cross section
 * M.Coman et al. (CLAS Collaboration), arXiv:0911.3943 [nucl-ex]
 */
int import_exp_coman_09(Data datapoints[], int* datacount, char* file, 
			int iso, Observable* observ)
{
  double qq=.0, w=.0, costh=.0, epsilon=.0;
  double xsection=.0, error=.0;
  char filename[MAX_LOCATION_STRING], observable[15] = "";
  FILE* ifp;
  
  if( iso != 1 ) 
    error_exit("Data from arXiv:0911.3943 only available for KL-production.\n");

  // Open the datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.1/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // Read first observable...
  SC_FSCANF(ifp,"%14s",observable);

  // ...and continue until the end
  while( strcmp(observable,"X") )
    {
      SC_FSCANF(ifp, "%lf%lf%lf", &qq, &w, &costh);
      SC_FSCANF(ifp, "%lf%lf%lf", &epsilon, &xsection, &error);

      strcpy(datapoints[SC_DP(*datacount)].elec.observable, observable);
      datapoints[SC_DP(*datacount)].elec.cs_convention = 1;
      datapoints[SC_DP(*datacount)].elec.iso = iso;
      datapoints[SC_DP(*datacount)].elec.ds_dt = 0;
      datapoints[SC_DP(*datacount)].photo_prod = 0;
      datapoints[SC_DP(*datacount)].electro_prod = 1;
      datapoints[SC_DP(*datacount)].kaoncapture = 0;
      datapoints[SC_DP(*datacount)].elec.qsquared = qq * 1e6; 
      datapoints[SC_DP(*datacount)].elec.s = w * w * 1e6;
      datapoints[SC_DP(*datacount)].elec.cos = costh;
      datapoints[SC_DP(*datacount)].elec.cos_ang = 1;
      datapoints[SC_DP(*datacount)].elec.tch = 0;
      datapoints[SC_DP(*datacount)].elec.ampli = xsection * 1e-3;
      datapoints[SC_DP(*datacount)].elec.error = error * 1e-3;
      datapoints[SC_DP(*datacount)].elec.beam_ener_input = 0;
      datapoints[SC_DP(*datacount)].elec.e_beam_ener = 0.;
      datapoints[SC_DP(*datacount)].elec.eps = epsilon;
	  
      (*datacount)++;

      // Read next observable
      SC_FSCANF(ifp,"%14s",observable);
    }

  fclose(ifp);

  return 0;
}

/*!
 * Import a CLAS dataset for the transferred polarization
 * D.Carman et al. (CLAS Collaboration), Phys.Rev.C 79, 065205 (2009) 
 */
int import_exp_carman_09(Data datapoints[], int* datacount, char* file, 
			 int iso, Observable* observ)
{
  double qq=.0, w=.0, costh=.0, beamener=.0;
  double xsection=.0, error=.0;
  char filename[MAX_LOCATION_STRING], observable[15] = "", iso_char[3];
  FILE* ifp;
  
  if( iso == 1 ) strcpy(iso_char, "1");
  else if ( iso==2 ) strcpy(iso_char, "2");
  else
    error_exit("Data from Phys.Rev.C79(2009)065205 not available for this reaction.\n");

  // Open the datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // Read first observable...
  SC_FSCANF(ifp,"%14s",observable);

  // ...and continue until the end
  while( strcmp(observable,"X") )
    {
      SC_FSCANF(ifp, "%lf%lf%lf", &beamener, &qq, &w);
      SC_FSCANF(ifp, "%lf%lf%lf", &costh, &xsection, &error);

      strcpy(datapoints[SC_DP(*datacount)].elec.observable, observable);
      datapoints[SC_DP(*datacount)].elec.cs_convention = 0;
      datapoints[SC_DP(*datacount)].elec.iso = iso;
      datapoints[SC_DP(*datacount)].elec.ds_dt = 0;
      datapoints[SC_DP(*datacount)].photo_prod = 0;
      datapoints[SC_DP(*datacount)].electro_prod = 1;
      datapoints[SC_DP(*datacount)].kaoncapture = 0;
      datapoints[SC_DP(*datacount)].elec.qsquared = qq * 1e6; 
      datapoints[SC_DP(*datacount)].elec.s = w * w * 1e6;
      datapoints[SC_DP(*datacount)].elec.cos = costh;
      datapoints[SC_DP(*datacount)].elec.cos_ang = 1;
      datapoints[SC_DP(*datacount)].elec.tch = 0;
      datapoints[SC_DP(*datacount)].elec.ampli = xsection;
      if( iso==1 )
	datapoints[SC_DP(*datacount)].elec.error = sqrt( error*error + .051*.051 
						  + .045*.045*xsection*xsection );
      if( iso==2 )
	datapoints[SC_DP(*datacount)].elec.error = sqrt( error*error + .112*.112 
						  + .045*.045*xsection*xsection );
      datapoints[SC_DP(*datacount)].elec.beam_ener_input = 1;
      datapoints[SC_DP(*datacount)].elec.e_beam_ener = beamener * 1e3;
      datapoints[SC_DP(*datacount)].elec.eps = 0.;
	  
      (*datacount)++;

      // Read next observable
      SC_FSCANF(ifp,"%14s",observable);
    }

  fclose(ifp);

  return 0;
}

/*!
 * Import a CLAS dataset for the ratio of longitudinal to transverse
 * D.Carman et al. (CLAS Collaboration), Phys.Rev.C 79, 065205 (2009) 
 */
int import_exp_carman_09_ratio(Data datapoints[], int* datacount, char* file, 
			       int iso, Observable* observ)
{
  double qq=.0, w=.0, costh=.0, beamener=.0;
  double xsection=.0, stat=.0, sys=.0;
  char filename[MAX_LOCATION_STRING], observable[15] = "";
  FILE* ifp;
  
  if( iso!=1 )
    error_exit("Data from Phys.Rev.C79(2009)065205 not available for this reaction.\n");

  // Open the datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.1/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // Read first observable...
  SC_FSCANF(ifp,"%14s",observable);

  // ...and continue until the end
  while( strcmp(observable,"X") )
    {
      SC_FSCANF(ifp, "%lf%lf%lf", &beamener, &qq, &w);
      SC_FSCANF(ifp, "%lf%lf%lf%lf", &costh, &xsection, &stat, &sys);

      strcpy(datapoints[SC_DP(*datacount)].elec.observable, observable);
      datapoints[SC_DP(*datacount)].elec.cs_convention = 0;
      datapoints[SC_DP(*datacount)].elec.iso = iso;
      datapoints[SC_DP(*datacount)].elec.ds_dt = 0;
      datapoints[SC_DP(*datacount)].photo_prod = 0;
      datapoints[SC_DP(*datacount)].electro_prod = 1;
      datapoints[SC_DP(*datacount)].kaoncapture = 0;
      datapoints[SC_DP(*datacount)].elec.qsquared = qq * 1e6; 
      datapoints[SC_DP(*datacount)].elec.s = w * w * 1e6;
      datapoints[SC_DP(*datacount)].elec.cos = costh;
      datapoints[SC_DP(*datacount)].elec.cos_ang = 1;
      datapoints[SC_DP(*datacount)].elec.tch = 0;
      datapoints[SC_DP(*datacount)].elec.ampli = xsection;
      datapoints[SC_DP(*datacount)].elec.error = sqrt( stat*stat + sys*sys );
      datapoints[SC_DP(*datacount)].elec.beam_ener_input = 1;
      datapoints[SC_DP(*datacount)].elec.e_beam_ener = beamener * 1e3;
      datapoints[SC_DP(*datacount)].elec.eps = 0.;
	  
      (*datacount)++;

      // Read next observable
      SC_FSCANF(ifp,"%14s",observable);
    }

  fclose(ifp);

  return 0;
}

/*!
 * Import a CLAS dataset for the unseparated unpolarized cross section.
 * Data from Phd.D thesis of J.Cha (2000)
 */
int import_exp_cha_00(Data datapoints[], int* datacount, char* file, 
		      int iso, Observable* observ)
{
  double qq=.0, w=.0, th=.0, epsilon=.0;
  double xsection=.0, error=.0;
  char filename[MAX_LOCATION_STRING], observable[15] = "";
  FILE* ifp;
  
  if( (iso != 1) && (iso != 2) ) 
    error_exit("Data from J.Cha's Ph.D. thesis only available for K+L- and K+S0-production.\n");

  // Open the datafile
  if(snprintf(filename, sizeof(filename), "%selectro/iso.%d/%s", observ->dataFolder, iso, file) >= (int)sizeof(filename))
    error_exit("The path of the data file is too long!\n");

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // Read first observable...
  SC_FSCANF(ifp,"%14s",observable);

  // ...and continue until the end
  while( strcmp(observable,"X") )
    {
      SC_FSCANF(ifp, "%lf%lf%lf", &qq, &w, &th);
      SC_FSCANF(ifp, "%lf%lf%lf", &epsilon, &xsection, &error);

      strcpy(datapoints[SC_DP(*datacount)].elec.observable, observable);
      datapoints[SC_DP(*datacount)].elec.cs_convention = 1;
      datapoints[SC_DP(*datacount)].elec.iso = iso;
      datapoints[SC_DP(*datacount)].elec.ds_dt = 0;
      datapoints[SC_DP(*datacount)].photo_prod = 0;
      datapoints[SC_DP(*datacount)].electro_prod = 1;
      datapoints[SC_DP(*datacount)].kaoncapture = 0;
      datapoints[SC_DP(*datacount)].elec.qsquared = qq * 1e6; 
      datapoints[SC_DP(*datacount)].elec.s = w * w * 1e6;
      datapoints[SC_DP(*datacount)].elec.cos = cos(th*PI/180.);
      datapoints[SC_DP(*datacount)].elec.cos_ang = 1;
      datapoints[SC_DP(*datacount)].elec.tch = 0;
      datapoints[SC_DP(*datacount)].elec.ampli = xsection * 1e-3;
      datapoints[SC_DP(*datacount)].elec.error = error * 1e-3;
      datapoints[SC_DP(*datacount)].elec.beam_ener_input = 0;
      datapoints[SC_DP(*datacount)].elec.e_beam_ener = 0.;
      datapoints[SC_DP(*datacount)].elec.eps = epsilon;
	  
      (*datacount)++;

      // Read next observable
      SC_FSCANF(ifp,"%14s",observable);
    }

  fclose(ifp);

  return 0;
}

/*!
 * Import a generic photoproduction dataset with 5 columns in the data file:
 * \verbatim
  (1) observable
  (2) costhkcm
  (3) photon lab energy (GeV)
  (4) amplitude
  (5) error
 \endverbatim
 */
int import_exp_generic_5columns(Data datapoints[], int* datacount, char* file, 
				int iso, Observable* observ)
{
  double wlab=.0, costh=.0;
  double xsection=.0, error=.0;
  char filename[MAX_LOCATION_STRING], observable[15] = "", iso_char[3];
  FILE* ifp;

  if( iso == 1 ) strcpy(iso_char, "1");
  else if ( iso==2 ) strcpy(iso_char, "2");
  else if ( iso==3 ) strcpy(iso_char, "3");
  else if ( iso==4 ) strcpy(iso_char, "4");
  else if ( iso==5 ) strcpy(iso_char, "5");
  else if ( iso==6 ) strcpy(iso_char, "6");
  else
    error_exit("Unknown isospin channel.\n");

  // Open the datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // Read first observable...
  SC_FSCANF(ifp,"%14s",observable);

  // ...and continue until the end
  while( strcmp(observable,"X") )
    {
      SC_FSCANF(ifp, "%lf%lf", &costh, &wlab);
      SC_FSCANF(ifp, "%lf%lf", &xsection, &error);

      strcpy(datapoints[SC_DP(*datacount)].photo.observable,observable);
      datapoints[SC_DP(*datacount)].iso = iso;
      datapoints[SC_DP(*datacount)].photo.iso = iso;
      datapoints[SC_DP(*datacount)].photo.ds_dt = 0;
      datapoints[SC_DP(*datacount)].photo.ds_du = 0;
      datapoints[SC_DP(*datacount)].photo_prod = 1;
      datapoints[SC_DP(*datacount)].electro_prod = 0;
      datapoints[SC_DP(*datacount)].kaoncapture = 0;
      datapoints[SC_DP(*datacount)].photo.emin = wlab*1e3;
      datapoints[SC_DP(*datacount)].photo.emax = wlab*1e3;
      datapoints[SC_DP(*datacount)].photo.cos = costh;
      datapoints[SC_DP(*datacount)].photo.ampli = xsection;
      datapoints[SC_DP(*datacount)].photo.error = error;
      	  
      (*datacount)++;

      // Read next observable
      SC_FSCANF(ifp,"%14s",observable);
    }

  fclose(ifp);

  return 0;
}

/*!
 * Import a generic photoproduction dataset with 6 columns in the data file:
 * \verbatim
  (1) observable
  (2) costhkcm
  (3) photon lab energy (GeV)
  (4) amplitude
  (5) error1
  (6) error2 (will be added in quadrature to error1)
 \endverbatim
 */
int import_exp_generic_6columns(Data datapoints[], int* datacount, char* file, 
				int iso, Observable* observ)
{
  double wlab=.0, costh=.0;
  double xsection=.0, error1=.0, error2=.0;
  char filename[MAX_LOCATION_STRING], observable[15] = "", iso_char[3];
  FILE* ifp;

  if( iso == 1 ) strcpy(iso_char, "1");
  else if ( iso==2 ) strcpy(iso_char, "2");
  else if ( iso==3 ) strcpy(iso_char, "3");
  else if ( iso==4 ) strcpy(iso_char, "4");
  else if ( iso==5 ) strcpy(iso_char, "5");
  else if ( iso==6 ) strcpy(iso_char, "6");
  else
    error_exit("Unknown isospin channel.\n");

  // Open the datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  // Read first observable...
  SC_FSCANF(ifp,"%14s",observable);

  // ...and continue until the end
  while( strcmp(observable,"X") )
    {
      SC_FSCANF(ifp, "%lf%lf", &costh, &wlab);
      SC_FSCANF(ifp, "%lf%lf%lf", &xsection, &error1, &error2);

      strcpy(datapoints[SC_DP(*datacount)].photo.observable,observable);
      datapoints[SC_DP(*datacount)].iso = iso;
      datapoints[SC_DP(*datacount)].photo.iso = iso;
      datapoints[SC_DP(*datacount)].photo.ds_dt = 0;
      datapoints[SC_DP(*datacount)].photo.ds_du = 0;
      datapoints[SC_DP(*datacount)].photo_prod = 1;
      datapoints[SC_DP(*datacount)].electro_prod = 0;
      datapoints[SC_DP(*datacount)].kaoncapture = 0;
      datapoints[SC_DP(*datacount)].photo.emin = wlab*1e3;
      datapoints[SC_DP(*datacount)].photo.emax = wlab*1e3;
      datapoints[SC_DP(*datacount)].photo.cos = costh;
      datapoints[SC_DP(*datacount)].photo.ampli = xsection;
      datapoints[SC_DP(*datacount)].photo.error = sqrt(error1*error1+error2*error2);
      	  
      (*datacount)++;

      // Read next observable
      SC_FSCANF(ifp,"%14s",observable);
    }

  fclose(ifp);

  return 0;
}

/*!
 * Import a generic photoproduction dataset 
 */
int import_exp_mccracken_09(Data datapoints[], int* datacount, char* file, 
			    int iso, Observable* observ)
{
  double W=.0, costh=.0, ampli=.0, error1=.0, error2=.0;
  double solidangle_factor = 1.0;
  char buffer[BUFFER_SIZE] = "", dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], observable[15] = "", iso_char[3];
  char opentag[] = "<data";
  char closetag[] = "</data>";
  FILE* ifp;
  
  if( iso == 1 ) strcpy(iso_char, "1");
  else if ( iso==2 ) strcpy(iso_char, "2");
  else if ( iso==3 ) strcpy(iso_char, "3");
  else if ( iso==4 ) strcpy(iso_char, "4");
  else if ( iso==5 ) strcpy(iso_char, "5");
  else if ( iso==6 ) strcpy(iso_char, "6");
  else
    error_exit("Unknown isospin channel.\n");

  // Open the datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  
  // Dump header
  
  do 
  {
    SC_FGETS(buffer,BUFFER_SIZE,ifp); // safer than fscanf, which leaves ifp in undetermined state in case of failure
    sscanf(buffer,"%99s",dump);    // read first word
  }  while( strcmp(dump,opentag) );
  // Read observable and dump (*) closing bracket
  sscanf(buffer,"%*s%14s%*s",observable);
  // if the observable is the differential cross section, we expect a difference of a factor 1/(2*pi) 
  // due to the different convention: data is given in d/dcostheta instead of d/domega!
  if (!strcmp(observable,"diffcs")) 
     solidangle_factor= 0.5/PI;
  
  // Read data 
  
  SC_FGETS(buffer,BUFFER_SIZE,ifp);
  
  while( strcmp(dump,closetag))
  {
    sscanf(buffer,"%lf%lf%*f%lf%lf%lf", &W, &costh, &ampli, &error1, &error2);
    // apply solidangle_factor
    ampli *= solidangle_factor;
    error1 *= solidangle_factor;
    error2 *= solidangle_factor;
    
    strcpy(datapoints[SC_DP(*datacount)].photo.observable,observable);
    datapoints[SC_DP(*datacount)].iso = iso;
    datapoints[SC_DP(*datacount)].photo.iso = iso;
    datapoints[SC_DP(*datacount)].photo.ds_dt = 0;
    datapoints[SC_DP(*datacount)].photo.ds_du = 0;
    datapoints[SC_DP(*datacount)].photo_prod = 1;
    datapoints[SC_DP(*datacount)].electro_prod = 0;
    datapoints[SC_DP(*datacount)].kaoncapture = 0;
    datapoints[SC_DP(*datacount)].photo.emin = (W*W*1e6 - M_P*M_P)/(2.0*M_P);
    datapoints[SC_DP(*datacount)].photo.emax = datapoints[SC_DP(*datacount)].photo.emin;
    datapoints[SC_DP(*datacount)].photo.cos = costh;
    datapoints[SC_DP(*datacount)].photo.ampli = ampli;
    datapoints[SC_DP(*datacount)].photo.error = sqrt(error1*error1+error2*error2);
      	  
    (*datacount)++;
    
    // read in next line and read first word into dump
    SC_FGETS(buffer,BUFFER_SIZE,ifp); 
    sscanf(buffer,"%99s",dump);
  }  

  fclose(ifp);

  return 0;
}

/*!
 * Import the photoproduction dataset from Dey et al., PRC82, 025202 (2010)
 */
int import_exp_dey_10(Data datapoints[], int* datacount, char* file, 
		      int iso, Observable* observ)
{
  double W=.0, costh=.0, ampli=.0, error1=.0, error2=.0;
  double solidangle_factor = 1.0;
  char buffer[BUFFER_SIZE] = "", dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], observable[15] = "", iso_char[3];
  char opentag[] = "<data";
  char closetag[] = "</data>";
  FILE* ifp;
  
  if( iso == 1 ) strcpy(iso_char, "1");
  else if ( iso==2 ) strcpy(iso_char, "2");
  else if ( iso==3 ) strcpy(iso_char, "3");
  else if ( iso==4 ) strcpy(iso_char, "4");
  else if ( iso==5 ) strcpy(iso_char, "5");
  else if ( iso==6 ) strcpy(iso_char, "6");
  else
    error_exit("Unknown isospin channel.\n");

  // Open the datafile
  strcpy(filename, observ->dataFolder);
  strcat(filename, "photo/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);

  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  
  // Dump header
  
  do 
  {
    SC_FGETS(buffer,BUFFER_SIZE,ifp); // safer than fscanf, which leaves ifp in undetermined state in case of failure
    sscanf(buffer,"%99s",dump);    // read first word
  }  while( strcmp(dump,opentag) );
  // Read observable and dump (*) closing bracket
  sscanf(buffer,"%*s%14s%*s",observable);
  // if the observable is the differential cross section, we expect a difference of a factor 1/(2*pi) 
  // due to the different convention: data is given in d/dcostheta instead of d/domega!
  if (!strcmp(observable,"diffcs")) 
     solidangle_factor= 0.5/PI;
  
  // Read data 
  
  SC_FGETS(buffer,BUFFER_SIZE,ifp);
  
  while( strcmp(dump,closetag))
  {
    sscanf(buffer,"%lf%lf%lf%lf%lf", &W, &costh, &ampli, &error1, &error2);
    // apply solidangle_factor
    ampli *= solidangle_factor;
    error1 *= solidangle_factor;
    error2 *= solidangle_factor;
    
    strcpy(datapoints[SC_DP(*datacount)].photo.observable,observable);
    datapoints[SC_DP(*datacount)].iso = iso;
    datapoints[SC_DP(*datacount)].photo.iso = iso;
    datapoints[SC_DP(*datacount)].photo.ds_dt = 0;
    datapoints[SC_DP(*datacount)].photo.ds_du = 0;
    datapoints[SC_DP(*datacount)].photo_prod = 1;
    datapoints[SC_DP(*datacount)].electro_prod = 0;
    datapoints[SC_DP(*datacount)].kaoncapture = 0;
    datapoints[SC_DP(*datacount)].photo.emin = (W*W*1e6 - M_P*M_P)/(2.0*M_P);
    datapoints[SC_DP(*datacount)].photo.emax = datapoints[SC_DP(*datacount)].photo.emin;
    datapoints[SC_DP(*datacount)].photo.cos = costh;
    datapoints[SC_DP(*datacount)].photo.ampli = ampli;
    datapoints[SC_DP(*datacount)].photo.error = sqrt(error1*error1+error2*error2);
      	  
    (*datacount)++;
    
    // read in next line and read first word into dump
    SC_FGETS(buffer,BUFFER_SIZE,ifp); 
    sscanf(buffer,"%99s",dump);
  }  

  fclose(ifp);

  return 0;
}

/*!
 * Import the separated cross section data from the JLab Fpi-1 or Fpi-2 experiment (iso 8)
 * H. P. Blok et al., Phys. Rev. C78 045202 (2008)
 */
int import_exp_jlab_fpi(Data datapoints[], int* datacount, char* file, Observable* observ)
{
  int i, j, lncount, startpoint;
  double qq, W, t;
  double diff[4], error[4];
  const char* observable[4] = {"diff_l","diff_t","diff_tl_unpol","diff_tt_unpol"};
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  strcpy(iso_char, "8");
  
  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<39; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < 4*(lncount - 1) + startpoint; i+=4)
    {
      SC_FSCANF(ifp, "%lf%lf%lf", &qq, &W, &t);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[0], dump, &error[0]);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[1], dump, &error[1]);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[2], dump, &error[2]);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[3], dump, &error[3]);
      
      for(j = 0; j < 4; j++)
	{
	  datapoints[SC_DP(i + j)].elec.iso = 8;

	  strcpy(datapoints[SC_DP(i + j)].elec.observable, observable[j]);
	  datapoints[SC_DP(i + j)].photo_prod = 0;
	  datapoints[SC_DP(i + j)].kaoncapture = 0;
	  datapoints[SC_DP(i + j)].electro_prod = 1;
	  
	  datapoints[SC_DP(i + j)].elec.ds_dt = 1;
	  datapoints[SC_DP(i + j)].elec.cs_convention = 1;
	  datapoints[SC_DP(i + j)].elec.tch = 1;
	  datapoints[SC_DP(i + j)].elec.cos_ang = 0;

	  datapoints[SC_DP(i + j)].elec.qsquared = qq * 1e6; 
	  datapoints[SC_DP(i + j)].elec.s = W * W * 1e6;
	  datapoints[SC_DP(i + j)].elec.t = -t * 1e6;  

	  datapoints[SC_DP(i + j)].elec.ampli = diff[j];
	  datapoints[SC_DP(i + j)].elec.error = error[j];

	  (*datacount)++;
	}
    }
  
  fclose(ifp);

  return 0;
}

/*!
 * Import the unseparated cross section data from the pi-CT experiment (iso 8)
 * X. Qian et al., arXiv:0908.1616 (2008)
 */
int import_exp_jlab_piCT_unseparated(Data datapoints[], int* datacount, char* file, Observable* observ, short n_dump)
{
  int i, lncount, startpoint;
  double qq, W, t, epsilon;
  double diff, error;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  strcpy(iso_char, "8");
  
  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<n_dump; i++)
    SC_FSCANF(ifp, "%99s", dump);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < (lncount - 1) + startpoint; i++)
    {
      SC_FSCANF(ifp, "%lf%lf%lf%lf", &qq, &W, &t, &epsilon);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff, dump, &error);

      datapoints[SC_DP(i)].elec.iso = 8;

      strcpy(datapoints[SC_DP(i)].elec.observable, "diff_t+l");
      datapoints[SC_DP(i)].photo_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;
      datapoints[SC_DP(i)].electro_prod = 1;
	  
      datapoints[SC_DP(i)].elec.ds_dt = 1;
      datapoints[SC_DP(i)].elec.cs_convention = 1;
      datapoints[SC_DP(i)].elec.tch = 1;
      datapoints[SC_DP(i)].elec.cos_ang = 0;

      datapoints[SC_DP(i)].elec.qsquared = qq * 1e6; 
      datapoints[SC_DP(i)].elec.s = W * W * 1e6;
      datapoints[SC_DP(i)].elec.t = -t * 1e6;
      datapoints[SC_DP(i)].elec.eps = epsilon;

      datapoints[SC_DP(i)].elec.ampli = diff;
      datapoints[SC_DP(i)].elec.error = error;

      (*datacount)++;
    }
  
  fclose(ifp);

  return 0;
}

/*!
 * Import the unseparated cross section data from the pi-CT experiment (iso 8)
 * X. Qian et al., arXiv:0908.1616 (2008)
 */
int import_exp_jlab_a_lu(Data datapoints[], int* datacount, char* file, Observable* observ)
{
  int i, lncount, startpoint;
  double qq, W, t, E;
  double a_lu, error;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  strcpy(iso_char, "8");
  
  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<37; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < (lncount - 1) + startpoint; i++)
    {
      SC_FSCANF(ifp, "%lf%lf%lf%lf", &qq, &W, &t, &E);
      SC_FSCANF(ifp, "%lf%99s%lf", &a_lu, dump, &error);

      datapoints[SC_DP(i)].elec.iso = 8;

      strcpy(datapoints[SC_DP(i)].elec.observable, "a_lu");
      datapoints[SC_DP(i)].photo_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;
      datapoints[SC_DP(i)].electro_prod = 1;

      datapoints[SC_DP(i)].elec.cs_convention = 1;
      datapoints[SC_DP(i)].elec.tch = 1;
      datapoints[SC_DP(i)].elec.cos_ang = 0;
      datapoints[SC_DP(i)].elec.beam_ener_input = 1;

      datapoints[SC_DP(i)].elec.qsquared = qq * 1e6; 
      datapoints[SC_DP(i)].elec.s = W * W * 1e6;
      datapoints[SC_DP(i)].elec.t = -t * 1e6;
      datapoints[SC_DP(i)].elec.e_beam_ener = E * 1e3;

      datapoints[SC_DP(i)].elec.ampli = a_lu;
      datapoints[SC_DP(i)].elec.error = error;

      (*datacount)++;
    }
  
  fclose(ifp);

  return 0;
}

/*!
 * Import the unseparated and TT, TL separated cross section data from the DESY-114 (DAS) experiment (iso 8 and iso 10)
 * P. Brauel et al., Z. Phys. C 3, 101 (1979)
 */
int import_exp_desy_U_TT_LT(Data datapoints[], int* datacount, char* file, int iso, Observable* observ)
{
  int i, j, lncount, startpoint;
  double qq, W, t, epsilon;
  double diff[3], error[3];
  const char* observable[3] = {"diff_t+l","diff_tt_unpol","diff_tl_unpol"};
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  if(iso == 8)
    strcpy(iso_char, "8");
  else if(iso == 10)
    strcpy(iso_char, "10");
  else
    error_exit("Unknown isospin channel.\n");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<37; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < 3*(lncount - 1) + startpoint; i+=3)
    {
      SC_FSCANF(ifp, "%lf%lf%lf%lf", &qq, &W, &t, &epsilon);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[0], dump, &error[0]);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[1], dump, &error[1]);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[2], dump, &error[2]);
      
      for(j = 0; j < 3; j++)
	{
	  datapoints[SC_DP(i + j)].elec.iso = iso;

	  strcpy(datapoints[SC_DP(i + j)].elec.observable, observable[j]);
	  datapoints[SC_DP(i + j)].photo_prod = 0;
	  datapoints[SC_DP(i + j)].kaoncapture = 0;
	  datapoints[SC_DP(i + j)].electro_prod = 1;
	  
	  datapoints[SC_DP(i + j)].elec.ds_dt = 1;
	  datapoints[SC_DP(i + j)].elec.cs_convention = 1;
	  datapoints[SC_DP(i + j)].elec.tch = 1;
	  datapoints[SC_DP(i + j)].elec.cos_ang = 0;

	  datapoints[SC_DP(i + j)].elec.qsquared = qq * 1e6; 
	  datapoints[SC_DP(i + j)].elec.s = W * W * 1e6;
	  datapoints[SC_DP(i + j)].elec.t = -t * 1e6;
	  datapoints[SC_DP(i + j)].elec.eps = epsilon;

	  datapoints[SC_DP(i + j)].elec.ampli = diff[j];
	  datapoints[SC_DP(i + j)].elec.error = error[j];

	  (*datacount)++;
	}
    }
  
  fclose(ifp);

  return 0;
}

/*!
 * Import the separated cross section data from the DESY-126 (Ackermann '78) or the DESY (Brauel '79) experiment (iso 8)
 * H. Ackermann et al., Nucl. Phys. B 137, 294 (1978)
 * P. Brauel et al., Z. Phys. C 3, 101 (1979)
 */
int import_exp_desy_separated(Data datapoints[], int* datacount, char* file, Observable* observ)
{
  int i, j, lncount, startpoint;
  double qq, W, t;
  double diff[4], error[4];
  const char* observable[4] = {"diff_l","diff_t","diff_tt_unpol","diff_tl_unpol"};
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  strcpy(iso_char, "8");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<38; i++)
    SC_FSCANF(ifp, "%99s", dump);  

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < 4*(lncount - 1) + startpoint; i+=4)
    {
      SC_FSCANF(ifp, "%lf%lf%lf", &qq, &W, &t);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[0], dump, &error[0]);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[1], dump, &error[1]);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[2], dump, &error[2]);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[3], dump, &error[3]);
      
      for(j = 0; j < 4; j++)
	{
	  datapoints[SC_DP(i + j)].elec.iso = 8;

	  strcpy(datapoints[SC_DP(i + j)].elec.observable, observable[j]);
	  datapoints[SC_DP(i + j)].photo_prod = 0;
	  datapoints[SC_DP(i + j)].kaoncapture = 0;
	  datapoints[SC_DP(i + j)].electro_prod = 1;
	  
	  datapoints[SC_DP(i + j)].elec.ds_dt = 1;
	  datapoints[SC_DP(i + j)].elec.cs_convention = 1;
	  datapoints[SC_DP(i + j)].elec.tch = 1;
	  datapoints[SC_DP(i + j)].elec.cos_ang = 0;

	  datapoints[SC_DP(i + j)].elec.qsquared = qq * 1e6; 
	  datapoints[SC_DP(i + j)].elec.s = W * W * 1e6;
	  datapoints[SC_DP(i + j)].elec.t = -t * 1e6;  

	  datapoints[SC_DP(i + j)].elec.ampli = diff[j];
	  datapoints[SC_DP(i + j)].elec.error = error[j];

	  (*datacount)++;
	}
    }
  
  fclose(ifp);

  return 0;
}

/*!
 * Import the HERMES unseparated cross section data (iso 8)
 * A. Airapetian et al., Phys. Lett. B 659, 486 (2008)
 */
int import_exp_hermes_unseparated(Data datapoints[], int* datacount, char* file, Observable* observ)
{
  int i, lncount, startpoint;
  double qq, W, t, epsilon;
  double diff, error;
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  strcpy(iso_char, "8");
  
  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<31; i++)
    SC_FSCANF(ifp, "%99s", dump);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < (lncount - 1) + startpoint; i++)
    {
      SC_FSCANF(ifp, "%lf%lf%lf%lf", &W, &qq, &t, &epsilon);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff, dump, &error);

      datapoints[SC_DP(i)].elec.iso = 8;

      strcpy(datapoints[SC_DP(i)].elec.observable, "diff_t+l");
      datapoints[SC_DP(i)].photo_prod = 0;
      datapoints[SC_DP(i)].kaoncapture = 0;
      datapoints[SC_DP(i)].electro_prod = 1;
	  
      datapoints[SC_DP(i)].elec.ds_dt = 1;
      datapoints[SC_DP(i)].elec.cs_convention = 1;
      datapoints[SC_DP(i)].elec.tch = 1;
      datapoints[SC_DP(i)].elec.cos_ang = 0;

      datapoints[SC_DP(i)].elec.qsquared = qq * 1e6; 
      datapoints[SC_DP(i)].elec.s = W * W * 1e6;
      datapoints[SC_DP(i)].elec.t = -t * 1e6;
      datapoints[SC_DP(i)].elec.eps = epsilon;

      datapoints[SC_DP(i)].elec.ampli = diff;
      datapoints[SC_DP(i)].elec.error = error;

      (*datacount)++;
    }
  
  fclose(ifp);

  return 0;
}

/*!
 * Import the separated cross section data from the pi-CT experiment (iso 8)
 * T. Horn et al., Phys. Rev. C 78, 058201 (2008)
 */
int import_exp_jlab_piCT_separated(Data datapoints[], int* datacount, char* file, Observable* observ)
{
  int i, j, lncount, startpoint;
  double qq, W, t;
  double diff[4], error[4];
  const char* observable[4] = {"diff_l","diff_t","diff_tl_unpol","diff_tt_unpol"};
  char dump[DUMP_SIZE] = "", filename[MAX_LOCATION_STRING], iso_char[3];
  FILE* ifp;
  long pos;

  startpoint = *datacount;

  strcpy(iso_char, "8");

  strcpy(filename, observ->dataFolder);
  strcat(filename, "electro/iso.");
  strcat(filename, iso_char);
  strcat(filename, "/");
  strcat(filename, file);


  ifp = fopen(filename, "r");
  if(ifp == NULL)
    error_exit("The data file does not exist!\n");

  /* dump header of the file */

  for(i=0; i<38; i++)
    SC_FSCANF(ifp, "%99s", dump);

  pos = ftell(ifp);
  
  lncount = line_count(ifp, pos);

  fseek(ifp, pos, SEEK_SET);

  for(i = startpoint; i < 4*(lncount - 1) + startpoint; i+=4)
    {
      SC_FSCANF(ifp, "%lf%lf%lf", &qq, &W, &t);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[0], dump, &error[0]);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[1], dump, &error[1]);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[2], dump, &error[2]);
      SC_FSCANF(ifp, "%lf%99s%lf", &diff[3], dump, &error[3]);
      
      for(j = 0; j < 4; j++)
	{
	  datapoints[SC_DP(i + j)].elec.iso = 8;

	  strcpy(datapoints[SC_DP(i + j)].elec.observable, observable[j]);
	  datapoints[SC_DP(i + j)].photo_prod = 0;
	  datapoints[SC_DP(i + j)].kaoncapture = 0;
	  datapoints[SC_DP(i + j)].electro_prod = 1;
	  
	  datapoints[SC_DP(i + j)].elec.ds_dt = 1;
	  datapoints[SC_DP(i + j)].elec.cs_convention = 1;
	  datapoints[SC_DP(i + j)].elec.tch = 1;
	  datapoints[SC_DP(i + j)].elec.cos_ang = 0;

	  datapoints[SC_DP(i + j)].elec.qsquared = qq * 1e6; 
	  datapoints[SC_DP(i + j)].elec.s = W * W * 1e6;
	  datapoints[SC_DP(i + j)].elec.t = -t * 1e6;  

	  datapoints[SC_DP(i + j)].elec.ampli = diff[j];
	  datapoints[SC_DP(i + j)].elec.error = error[j];

	  (*datacount)++;
	}
    }
  
  fclose(ifp);

  return 0;
}

/*!
 * Import electroproduction data from the SAID database
 */
int import_SAID_data_electro(Data datapoints[], int* datacount, string data_file, int* iso)
{
  int start_point = *datacount, i, j;
  double W, Q2, theta, epsilon, phi, value, pi = 4*atan(1);
  char c;
  vector<string> observables;
  ifstream input;
  stringstream ss; ss << *iso;
  string s = "";
  s += (string)TDataset::GetDataFolder() + "electro/iso." + ss.str() + "/" + data_file;

  input.open(s.c_str()); // open file

  if(!input.is_open()) // exit when file was not opened
    {
      cerr << "ERROR: The following data file does not exist:\n" << s << "\n";
      exit(1);
    }
  
  while(input.peek() == '#') // dump header of the file
    getline(input,s);

  for(i = 0; i < 9; i++) // dump names and units of kinematic variables
    input >> s;

  while(input.peek() != '\n') // construct list of observables
    {
      input >> s;
      observables.push_back(convert_observable_name(s));
      input >> s;
    }

  getline(input,s); getline(input,s); // move to the actual data

  i = start_point;

  while(input.good()) // read data
    {
      input >> W; input >> Q2; input >> theta; input >> epsilon; input >> phi;

      for(j = 0; j < observables.size(); j++)
	{
	  datapoints[SC_DP(i + j)].elec.iso = *iso;
	  datapoints[SC_DP(i + j)].electro_prod = 1;
	  datapoints[SC_DP(i + j)].elec.cs_convention = 1;
	  datapoints[SC_DP(i + j)].elec.cos_ang = 1;
	  strcpy(datapoints[SC_DP(i + j)].elec.observable,observables.at(j).c_str());

	  datapoints[SC_DP(i + j)].elec.s = W*W*1e6;
	  datapoints[SC_DP(i + j)].elec.qsquared = Q2*1e6;
	  datapoints[SC_DP(i + j)].elec.cos = cos(theta*pi/180);
	  datapoints[SC_DP(i + j)].elec.eps = epsilon;
	  datapoints[SC_DP(i + j)].elec.phi = phi*pi/180;

	  input >> value; datapoints[SC_DP(i + j)].elec.ampli = value;
	  input >> s;
	  input >> value; datapoints[SC_DP(i + j)].elec.error = value;
	  
	  (*datacount)++;
	}
      
      i += observables.size();
      getline(input,s); c = input.get();
    }

  return 0;
}


/*!
 * Import electroproduction data from CLAS (iso 1) (E_beam = 5.499 GeV)
 * D. S. Carman et al., Phys. Rev. C 87, 025204 (2013)
 */
int import_exp_jlab_clas_separated(Data datapoints[], int* datacount, string data_file)
{
  int start_point = *datacount, i, j, iso = 1;
  double W, Q2, costhkcm, value;
  char c;
  vector<string> observables;
  ifstream input;
  stringstream ss; ss << iso;
  string s = "";
  s += (string)TDataset::GetDataFolder() + "electro/iso." + ss.str() + "/" + data_file;

  input.open(s.c_str()); // open file

  if(!input.is_open()) // exit when file was not opened
    {
      cerr << "ERROR: The following data file does not exist:\n" << s << "\n";
      exit(1);
    }
  
  while(input.peek() == '#') // dump header of the file
    getline(input,s);

  for(i = 0; i < 3; i++) // dump names of kinematic variables
    input >> s;

  while(input.peek() != '\n') // construct list of observables
    {
      input >> s;
      observables.push_back(convert_observable_name(s));
      input >> s;
    }

  getline(input,s); getline(input,s); // move to the actual data

  i = start_point;

  while(input.good()) // read data
    {
      input >> s;
      input >> Q2; input >> W; input >> costhkcm;

      for(j = 0; j < observables.size(); j++)
	{
	  datapoints[SC_DP(i + j)].elec.iso = iso;
	  datapoints[SC_DP(i + j)].electro_prod = 1;
	  datapoints[SC_DP(i + j)].elec.cos_ang = 1;
	  strcpy(datapoints[SC_DP(i + j)].elec.observable, observables.at(j).c_str());

	  datapoints[SC_DP(i + j)].elec.s = W*W*1e6;
	  datapoints[SC_DP(i + j)].elec.qsquared = Q2*1e6;
	  datapoints[SC_DP(i + j)].elec.cos = costhkcm;
	  datapoints[SC_DP(i + j)].elec.beam_ener_input = 1;
	  datapoints[SC_DP(i + j)].elec.e_beam_ener = 5.499e3;  // beam energy

	  input >> value;
	  datapoints[SC_DP(i + j)].elec.ampli = value*1e-3;
	  input >> value;
	  datapoints[SC_DP(i + j)].elec.error = sqrt(pow(value*1e-3, 2) +
					      // 10% systematic error
					      pow(0.10*datapoints[SC_DP(i + j)].elec.ampli, 2));
	  
	  (*datacount)++;
	}
      
      i += observables.size();
      getline(input,s); c = input.get();
    }

  return 0;
}

/*!
 * Import unseparated electroproduction data from Cornell (iso 1)
 * C. J. Bebek et al, Phys. Rev. Lett. 32, 21 (1974)
 * C. J. Bebek et al, Phys. Rev. D 15, 594 (1977)
 * C. J. Bebek et al, Phys. Rev. D 15, 3082 (1977)
 */
int import_exp_cornell_unseparated(Data datapoints[], int* datacount, string data_file)
{
  int i, iso = 1;
  double W, Q2, thetacm, epsilon, value, sys_err, pi = 4*atan(1);
  char c;
  vector<string> observables;
  ifstream input;
  stringstream ss; ss << iso;
  string s = "";
  s += (string)TDataset::GetDataFolder() + "electro/iso." + ss.str() + "/" + data_file;

  input.open(s.c_str()); // open file

  if(!input.is_open()) // exit when file was not opened
    {
      cerr << "ERROR: The following data file does not exist:\n" << s << "\n";
      exit(1);
    }
  
  while(input.peek() == '#') // dump header of the file
    getline(input,s);

  getline(input,s); getline(input,s); // move to the actual data

  i = *datacount;

  while(input.good() &&
	input.peek() != std::char_traits<wchar_t>::eof()) // read data
    {
      input >> W; input >> Q2; input >> thetacm; input >> epsilon;

      datapoints[SC_DP(i)].elec.iso = iso;
      datapoints[SC_DP(i)].electro_prod = 1;
      datapoints[SC_DP(i)].elec.cos_ang = 1;
      strcpy(datapoints[SC_DP(i)].elec.observable, "diff_t+l");

      datapoints[SC_DP(i)].elec.s = W*W*1e6;
      datapoints[SC_DP(i)].elec.qsquared = Q2*1e6;
      datapoints[SC_DP(i)].elec.cos = cos(thetacm*pi/180);
      datapoints[SC_DP(i)].elec.eps = epsilon;

      input >> value;
      datapoints[SC_DP(i)].elec.ampli = value;
      input >> value;
      input >> sys_err;
      datapoints[SC_DP(i)].elec.error = sqrt(pow(value, 2) +
				      pow(sys_err*datapoints[SC_DP(i)].elec.ampli, 2));
	  
      (*datacount)++;
      i++;

      getline(input, s);
    }

  return 0;
}


/*!
 * Import induced Lambda polarization data from CLAS (iso 1)
 * Unpublished data (2014)
 */
int import_exp_jlab_clas_induced_pol(Data datapoints[], int* datacount, string data_file)
{
  int i, iso = 1;
  double W, Q2, costhkcm, value;
  char c;
  vector<string> observables;
  ifstream input;
  stringstream ss; ss << iso;
  string s = "";
  s += (string)TDataset::GetDataFolder() + "electro/iso." + ss.str() + "/" + data_file;

  input.open(s.c_str()); // open file

  if(!input.is_open()) // exit when file was not opened
    {
      cerr << "ERROR: The following data file does not exist:\n" << s << "\n";
      exit(1);
    }
  
  while(input.peek() == '#') // dump header of the file
    getline(input,s);

  getline(input,s); getline(input,s); // move to the actual data

  i = *datacount;

  while(input.good() &&
	input.peek() != std::char_traits<wchar_t>::eof()) // read data
    {
      input >> W; input >> costhkcm; input >> Q2;

      datapoints[SC_DP(i)].elec.iso = iso;
      datapoints[SC_DP(i)].electro_prod = 1;
      datapoints[SC_DP(i)].elec.cos_ang = 1;
      strcpy(datapoints[SC_DP(i)].elec.observable, "induced_pol_yp");

      datapoints[SC_DP(i)].elec.s = W*W*1e6;
      datapoints[SC_DP(i)].elec.qsquared = Q2*1e6;
      datapoints[SC_DP(i)].elec.cos = costhkcm;

      input >> value;
      datapoints[SC_DP(i)].elec.ampli = value;
      input >> s; input >> s; input >> value;
      datapoints[SC_DP(i)].elec.error = value;
	  
      (*datacount)++;
      i++;

      getline(input, s);
    }

  return 0;
}

string convert_observable_name(string name)
{
  if(name == "sigma_phi")
    name = "diff_phi";
  else if(name == "sigma_U")
    name = "diff_t+l";
  else if(name == "sigma_L")
    name = "diff_l";
  else if(name == "sigma_T")
    name = "diff_t";
  else if(name == "sigma_LT")
    name = "diff_tl_unpol";
  else if(name == "sigma_TT")
    name = "diff_tt_unpol";
  else if(name == "sigma_LT'")
    name = "diff_tl_epol";
  else
    {
      cerr << "ERROR: could not convert observable \"" << name << "\"\n";
      exit(1);
    }

  return name;
}

int line_count(FILE* ifp, long pos)
{

  /* This function counts the number of lines in a file 
   * starting from a certain position. */

  int lncount;
  int c;   /* int, not char: getc returns EOF (-1), which a char can never equal where char is unsigned (ARM) */

  /* set file position indicator to a value that
   * represents pos. bytes from the beginning
   * of the file (SEEK_SET). */
  fseek(ifp, pos, SEEK_SET);

  lncount = 0;
  
  while((c = getc(ifp)) != EOF)
    if(c == 10) /* 10 = value of newline character \n */
      lncount++;
  
  return lncount;
}
