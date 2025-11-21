/*
 * WaterConstants.cpp
 *
 *  Created on: Dec 23, 2011
 *      Author: Mohsen Sadeghi
 */
#include "WaterConstants.hpp"
#include "VecQuatMath.hpp"
#include "math.h"

int WaterModel = wm_SPC_E;

const double qe = 1.602176487e-19; 			// Elementary charge
const double AvNum = 6.02214179e23; 		// Avogadro's number
const double kAvNum = 6.02214179e20; 		// Avogadro's number
const double Kb = 1.3806504e-23; 			// Boltzman constant
const double ep0 = 8.854187817e-12; 		// Vacuum Permittivity
const double hP = 6.62606896e-34; 			// Planck constant
const double amu = 1.660538782e-27; 		// Unified atomic mass unit

const double Mass_O = 15.9994 * amu;
const double Mass_H = 1.00794 * amu;
const double Mass_H2O = 18.01528 * amu;
const double Ixx_H2O = 3.2226e-047;
const double Iyy_H2O = 9.9099e-048;
const double Izz_H2O = 2.2316e-047;

const double thVib1_H2O = 2290.0;			//Vibrational characteristic temperature (K)
const double thVib2_H2O = 5160.0;
const double thVib3_H2O = 5360.0;

const double De_H2O = 917.6 / kAvNum;		// Electronic dissociation energy

const double Wall_n = 40.0e18; 				// Water - Wall potential constants
const double Wall_Sigma = 0.3283e-9;
const double Wall_Epsilon = 0.3891 / kAvNum;

const double Wall_Phi0 = 200.0 / kAvNum;
const double Wall_L = 2.0e9;

double Bond_Length_O_H, Bond_Angle_H_O_H, Bond_Length_O_M;
double qO, qH, qM;
double OO_Sigma, OO_Epsilon, Pol_Corr;
double CutOff;

double Bond_Length_O_H_red, Bond_Length_O_M_red;
double qO_red, qH_red, qM_red;
double Pol_Corr_red;

double Ixx_H2O_red, Iyy_H2O_red, Izz_H2O_red, I1_H2O_red, I2_H2O_red, I3_H2O_red;
double Mass_O_red, Mass_H_red;
double De_H2O_red;
double Wall_Sigma_red, Wall_Epsilon_red, Wall_n_red, Wall_C_red;
double Wall_Phi0_red, Wall_L_red;
double CutOff_red;

void SetWaterParams(int Wt_Model) {

	WaterModel = Wt_Model;

	switch (Wt_Model) {

		case wm_SPC_E :

			Bond_Length_O_H = 1.0e-10; 				// in SPC/E model
			Bond_Angle_H_O_H = 109.47 * pi / 180.0; // in SPC/E model

			qO = -0.8476 * qe; 						// SPC/E constants
			qH = 0.4238 * qe;
			OO_Sigma = 0.3169e-9;
			OO_Epsilon = 0.6502 / kAvNum;
			Pol_Corr = 5.22 / kAvNum;
			CutOff = 9.0e-10;

			break;

		case wm_TIP4P :
			break;

		case wm_TIP4P_2005 :

			Bond_Length_O_H = 0.9572e-10; 			// in TIP4P/2005 model
			Bond_Length_O_M = 0.1546e-10;           // in TIP4P/2005 model
			Bond_Angle_H_O_H = 104.52 * pi / 180.0; // in TIP4P/2005 model


			qO = 0.0;		 						// TIP4P/2005 constants
			qH =  0.5564 * qe;
			qM = -1.1128 * qe;

			OO_Sigma = 3.1589e-10;
			OO_Epsilon = 0.7749 / kAvNum;
			Pol_Corr = 0.0;
			CutOff = 9.0e-10;

			break;
	}

	BuildReducedParams();

}

void BuildReducedParams() {

	// Reduced constants
	// Assuming E_red = E / OO_Epsilon
	// Assuming L_red = L / OO_Sigma
	// Assuming M_red = M / Mass_H2O
	// Assuming q_red = q / sqrt(4.0 * pi * ep0 * OO_Epsilon * OO_Sigma)

	Pol_Corr_red = Pol_Corr / OO_Epsilon;

	qO_red = qO / sqrt(4.0 * pi * ep0 * OO_Epsilon * OO_Sigma);
	qH_red = qH / sqrt(4.0 * pi * ep0 * OO_Epsilon * OO_Sigma);
	qM_red = qM / sqrt(4.0 * pi * ep0 * OO_Epsilon * OO_Sigma);

	Bond_Length_O_H_red = Bond_Length_O_H / OO_Sigma;
	Bond_Length_O_M_red = Bond_Length_O_M / OO_Sigma;

	CutOff_red = CutOff / OO_Sigma;

	Ixx_H2O_red = Ixx_H2O / (Mass_H2O * OO_Sigma * OO_Sigma);
	Iyy_H2O_red = Iyy_H2O / (Mass_H2O * OO_Sigma * OO_Sigma);
	Izz_H2O_red = Izz_H2O / (Mass_H2O * OO_Sigma * OO_Sigma);

	I1_H2O_red = (Iyy_H2O_red - Izz_H2O_red) / Ixx_H2O_red;
	I2_H2O_red = (Izz_H2O_red - Ixx_H2O_red) / Iyy_H2O_red;
	I3_H2O_red = (Ixx_H2O_red - Iyy_H2O_red) / Izz_H2O_red;

	Mass_O_red = Mass_O / Mass_H2O;
	Mass_H_red = Mass_H / Mass_H2O;

	De_H2O_red = De_H2O / OO_Epsilon;

	Wall_Sigma_red = Wall_Sigma / OO_Sigma;
	Wall_Epsilon_red = Wall_Epsilon / OO_Epsilon;
	Wall_n_red = Wall_n * OO_Sigma * OO_Sigma;
	Wall_C_red = Wall_Epsilon_red * Wall_n_red * pow(Wall_Sigma_red * pi, 2.0);

	Wall_Phi0_red = Wall_Phi0 / OO_Epsilon;
	Wall_L_red = Wall_L * OO_Sigma;
}



