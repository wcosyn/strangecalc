/*!
 * \file fitting.h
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

#ifndef FITTING_H
#define FITTING_H

#include <Structures.h>
#include <string>

#define DATAMAX 16384
#define MAXNDIM 40    //!< Max number of free parameters

#define COSGRID 1.0   /* Two values to  obtain an averaging over the cosin */
#define COSDELTA 0.5  /* bins in the recoil polarization. */


typedef struct
{
  short iso;
  char observable[15]; /* a string that specifies the observable */
  short ds_dt;         /* conversion form d_omega to d_t is needed. */
  short ds_du;         /* conversion form d_omega to d_u is needed. */
  double emin;
  double emax;
  double cos;
  double ampli;
  double error;
  int label;		/* unique label of this datapoint */
  short tch;           /* ampli as function of t (tch=1) or cos(theta) (tch=0) */
} Photo;  

typedef struct
{
  short iso;
  char observable[15]; /* a string that specifies the observable. */
  //short eps_l;         /* d_sigma_L with 'eps' or 'eps_l' in front */ 
  short ds_dt;         /* conversion form d_omega to d_t is needed. */
  double qsquared;
  double s;
  short cos_ang;       // 1 if cos as angular variable, 0 if t
  double t;
  double cos;
  //
  short cos_binaverage; // bin average (theta_k bins) with uniform acceptance (1) or
                        // linear acceptance (2), 0 if bin average is not required
  double theta_lower;   // lower theta bin limit
  double theta_upper;   // upper theta bin limit
  //
  double ampli;
  double error;
  int label;		/* unique label of this datapoint */
  short tch;           /* ampli as function of t (tch=1) or cos(theta) (tch=0) */
  short beam_ener_input; // 1 if beam energy is given
                         // 0 if epsilon is given
  double e_beam_ener;    // Beam energy (MeV)
  double eps;            // epsilon (if not given --> 0)
  double phi;
  double phiMin;
  short cs_convention;   // cross section convention (->output_format)
  
} Electro;


typedef struct
{
  double pk;
  double err_pk;
  double cos;
  double err_cos;
  double cosmin;    /* lower limit in case of partial total c.s. */
  double cosmax;    /* upper limit in case of partial total c.s. */
  double ampli;
  double ratio;
  double error;
  int label;	/* unique label of this datapoint */
  short iso;
  char observable[15]; /* a string that specifies the observable. */

} Kaoncap;

typedef struct
{
  short iso;
  short photo_prod;
  short electro_prod;
  short kaoncapture;
  Photo photo;
  Electro elec;
  Kaoncap kaoncap;
} Data;



typedef struct{
  double low;
  double up;
  short var;
  short bound;
} Celinfo; 



typedef struct{
  Celinfo partic[PARTICLEMAX][MAXNRFVAR];
} Varinfo;




typedef struct{
  double up;
  double low;
  short bound;
} Limits;

int getdatastructure(Data[], int*, Observable*, Class[]);
int get_variable_info(Varinfo[], Class[], Observable*);
int get_nr_par(int classindex);
int store_vertex_value(double[], Limits[], int*, double, Celinfo);
double get_gridnum(int narrow_grid, char* observable);
int setlabels(Data** datapoints, int* datacount, Observable*);
double chifunc(double*,Class**, Varinfo[], Observable*, 
	       Data**, int[]);
int insertvertex(Class[], Class[], Varinfo[], Observable*, double*);
int copyparticles(Class[], Class[], Observable*);
int simannealing(Class**, Observable*, Data**, 
		 int[]);
double photo_chi(Photo, Class*, Class*, Observable*,int*);
double electro_chi(Electro, Class*, Class*, Observable*,int*);
void is_physical_electro(double, double, double, double, double, double, short);
double calculate_photo_observable(Photo*,Observable*,Class*,Class*,
				  double,double,double,double);
double calculate_electro_observable(Electro*,Observable*,Class*,Class*,
				    double,double,double,double,double,double,double);
double kaoncap_chi(Kaoncap, Class*, Class*, Observable*,int*);
double calculate_kaoncap_observable(Kaoncap*,Observable*,Class*,Class*,
				    double,double,double,double);
int import_exp_diff_saphir_98_1_2(Data[], int*, char*, int,Observable*);
int import_exp_diff_saphir_99_3(Data[], int*, char*,Observable*);
int import_exp_diff_saphir_05_3(Data[], int*, char*,Observable*);
int import_exp_tot_saphir_98_1_2(Data[], int*, char*, int,Observable*);
int import_exp_tot_saphir_99_3(Data[], int*, char*,Observable*);
int import_exp_rec_saphir_98_1_2(Data[], int*, char*, int,Observable*);
int import_exp_rec_saphir_99_3(Data[], int*, char*,Observable*);
int import_exp_rec_saphir_03_1_2(Data[], int*, char*, int,Observable*);
int import_exp_rec_saphir_05_3(Data[], int*, char*,Observable*);
int import_exp_diff_clas_cmu_03_1_2(Data[], int*, char*, int,Observable*);
int import_exp_rec_clas_cmu_03_1_2(Data[], int*, char*, int, double,Observable*);
int import_exp_diff_clas_05_1_2(Data[], int*, char*, int,Observable*);
int import_exp_cxz_clas_07_1_2(Data[], int*, char*, int,Observable*);
int import_exp_pho_spring8_03_1_2(Data[], int*, char*, int,Observable*);
int import_exp_diff_spring8_04_1_2(Data[], int*, char*, int,Observable*);
int import_exp_pho_graal_06_1_2(Data[], int*, char*, int,Observable*);
int import_exp_rec_graal_06_1_2(Data[], int*, char*, int,Observable*);
int import_exp_diff_saphir_03_1_2(Data[], int*, char*, int,Observable*);
int import_exp_tar_bonn_78_1(Data[], int*, char*,Observable*);
int import_exp_diff_slac_t_69_1_2(Data[], int*, char*, int, double, double, 
				  double,Observable*);
int import_exp_diff_slac_u_69_1_2(Data[], int*, char*, int, double, double, 
				  double,Observable*);
int import_exp_jlab_e93_018_1_2(Data[], int*, char*, int,Observable*);
int import_exp_jlab_06_3str_unpol_el_1_2(Data[], int*, char*, int,Observable*);
int import_exp_jlab_06_4str_unpol_el_1_2(Data[], int*, char*, int,Observable*);
int import_exp_jlab_07_sigma_ltprime_1(Data[], int*, char*, int,Observable*);
int import_exp_harv_cornell_cea_1_2(Data[], int*, char*, int,Observable*);
int import_exp_pho_slac_t_79_1_2(Data[], int*, char*, int,  
			     double, double, double,Observable*);
int import_exp_rec_desy_t_72_1(Data[], int*, char*, int,  
			   double, double, double,Observable*);
int import_exp_u_leps_07_1(Data[], int*, char*, Observable*);
int import_exp_cos_leps_07_1(Data[], int*, char*, Observable*);
int import_exp_tar_graal_08_1(Data[], int*, char*, Observable*);
int import_exp_olt_graal_08_1(Data[], int*, char*, Observable*);
int import_exp_brookhaven_stopped_kaoncap_11_12(Data[], int*, char*, int,Observable*);
int import_exp_diff_crystalball_kaoncap_11(Data[], int*, char*,Observable*);
int import_exp_tot_crystalball_kaoncap_11(Data[], int*, char*,Observable*);
int import_exp_diff_cb2009_kaoncap_11(Data[], int*, char*, Observable*);
int import_exp_tot_cb2009_kaoncap_11(Data[], int*, char*, Observable*);
int import_exp_diff_cb2009_kaoncap_12(Data[], int*, char*, Observable*);
int import_exp_tot_cb2009_kaoncap_12(Data[], int*, char*, Observable*);
int import_exp_kohri_prl_06(Data[],int*,char*,int,Observable*);
int import_exp_coman_09(Data[],int*,char*,int,Observable*);
int import_exp_carman_09(Data[],int*,char*,int,Observable*);
int import_exp_carman_09_ratio(Data[],int*,char*,int,Observable*);
int import_exp_cha_00(Data[], int*, char* , int, Observable*);
int import_exp_generic_5columns(Data[],int*,char*,int,Observable*);
int import_exp_generic_6columns(Data[],int*,char*,int,Observable*);
int import_exp_mccracken_09(Data[], int* , char*,int, Observable*);
int import_exp_dey_10(Data[], int* , char*,int, Observable*);
int import_exp_jlab_fpi(Data[], int*, char*, Observable*);
int import_exp_jlab_piCT_unseparated(Data[], int*, char*, Observable*, short);
int import_exp_jlab_a_lu(Data[], int*, char*, Observable*);
int import_exp_desy_U_TT_LT(Data[], int* , char*, int, Observable*);
int import_exp_desy_separated(Data[], int*, char*, Observable*);
int import_exp_hermes_unseparated(Data[], int*, char*, Observable*);
int import_exp_jlab_piCT_separated(Data[], int*, char*, Observable*);
int import_SAID_data_electro(Data[], int*, std::string, int*);
int import_exp_jlab_clas_separated(Data[], int*, std::string);
int import_exp_cornell_unseparated(Data[], int*, std::string);
int import_exp_jlab_clas_induced_pol(Data[], int*, std::string);
int line_count(FILE*, long);

std::string convert_observable_name(std::string);
#endif

