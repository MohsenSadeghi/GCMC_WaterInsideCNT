/*
 * WaterConstants.hpp
 *
 *  Created on: Dec 23, 2011
 *      Author: Mohsen Sadeghi
 */

#ifndef WaterConstants_HPP_
#define WaterConstants_HPP_

#define wm_SPC_E 1
#define wm_TIP4P 2
#define wm_TIP4P_2005 3

extern int WaterModel;

extern const double qe, AvNum, kAvNum, Kb, ep0, hP, amu;
extern const double Mass_O, Mass_H, Mass_H2O, Ixx_H2O, Iyy_H2O, Izz_H2O;
extern const double De_H2O;
extern const double thVib1_H2O, thVib2_H2O, thVib3_H2O;

extern const double Wall_n, Wall_Sigma, Wall_Epsilon, Wall_Phi0, Wall_L;

extern double Bond_Length_O_H, Bond_Angle_H_O_H, Bond_Length_O_M;
extern double qO, qH, qM;
extern double OO_Sigma, OO_Epsilon, Pol_Corr;
extern double CutOff;

extern double Bond_Length_O_H_red, Bond_Length_O_M_red;
extern double qO_red, qH_red, qM_red;
extern double Pol_Corr_red;
extern double CutOff_red;

extern double Ixx_H2O_red, Iyy_H2O_red, Izz_H2O_red, I1_H2O_red, I2_H2O_red, I3_H2O_red;
extern double Mass_O_red, Mass_H_red;
extern double De_H2O_red;
extern double Wall_Sigma_red, Wall_Epsilon_red, Wall_n_red, Wall_C_red;
extern double Wall_Phi0_red, Wall_L_red;

void SetWaterParams(int Wt_Model);
void BuildReducedParams();

#endif
