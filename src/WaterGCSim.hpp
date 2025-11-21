/*
 * WaterGCSim.hpp
 *
 *  Created on: Dec 24, 2011
 *      Author: Mohsen Sadeghi
 */

#ifndef WaterGCSim_HPP_
#define WaterGCSim_HPP_

#include "VecQuatMath.hpp"
#include <string>

using namespace std;

// Maximum number of water molecules
#define N_MAX 1000
// Minimum acceptable distance
#define R_MIN 1.0e-4
// Maximum energy
#define E_MAX 1.0e20
// Radial resolution
#define RADIAL_RES 5.0e-12

namespace GCMonteCarlo
{
	extern int N;
	extern double L, HL, Rt, Rt2;
	extern double T, Beta, DL, DT, ChemPot;
	
	extern double q_trans, q_rot, q_elec, q_vib, q_mol, ProbConst;

	extern int NMovStep, NRotStep, NAddStep, NRemStep;
	extern int NMovAcc, NRotAcc, NAddAcc, NRemAcc;

	extern double NSample, NCPSample, NPRSample, NOPSample, NDBSample;

	extern double NProb;
	extern double *Sam_Prob_H, *Sam_Prob_O;

	extern double Sam_N, Sam_N2;

	extern double Sam_WtWtEn_N, Sam_WtWlEn_N, Sam_TotEn_N;
	extern double Sam_WtWtEn_N2, Sam_WtWlEn_N2, Sam_TotEn_N2;

	extern double Sam_WtWtEn, Sam_WtWlEn, Sam_TotEn;
	extern double Sam_WtWtEn2, Sam_WtWlEn2, Sam_TotEn2;

	extern double Sam_VirX, Sam_VirY, Sam_VirZ, Sam_VirW;
	extern double Sam_IdChemPot, Sam_BoltzFact;

	extern double NDebye;
	extern double *Sam_Debye_I;

	extern double Sam_OrdParam;

	extern int *Locate;

	extern ofstream LogFile;

	double WaterWallEnergy(int ind);
	void WaterWallVirial(int ind, double &VirW);
	double WaterEnergy(int ind);

	void CalcEnergies(double &WtWtEn, double &WtWlEn);
	void CalcVirials(double &VirX, double &VirY, double &VirZ, double &VirW);

	void CheckMovStep(int ind, Vector &dV);
	void CheckRotStep(int ind, Quaternion &dQ);
	void CheckAddStep();
	void CheckRemStep(int ind);

	void StartSampling();
	void SampleDebye();
	void SampleChemPot();
	void SampleProbs();
	void SampleOrderParameter();
	void Sample();

	void SimulationInit(double Length, double Radius,
						double Temperature, double ChemicalPotential,
						double Delta_L, double Delta_Theta, int Wt_Model);

	void SetParticles(int Wt_Model);
	void ResetCounters();
	void MakeMCSteps(int MC_Steps, bool EnableSampling, int Sample_Steps);
	void CorrectStepSize(double TargetAR);

	void SimulationEnd();

	void SetTemperature(double Temperature);
	void SetReservoirParams(double Temperature, double Pressure, double &ChemicalPotential);
	void SetChemicalPotential(double ChemicalPotential);
	void SetTrialMoves(double Delta_L, double Delta_Theta);

	void ExportCoords(string FileName);
	void ExportProbs(string FileName);
	void ExportDebye(string FileName);

	void GetAcceptRatios(double &MovAR, double &RotAR, double &AddAR, double &RemAR);
	void GetDensity(double &N_Av, double &N_Var, double &N_Err, double &Density_Av);
	void GetCompressibility(double &IsothermalComp);
	void GetEnergies(double &WtWtEn_Av, double &WtWtEn_Var, double &WtWtEn_Err,
						double &WtWlEn_Av, double &WtWlEn_Var, double &WtWlEn_Err,
						double &TotEn_Av, double &TotEn_Var, double &TotEn_Err);
	void GetPressures(double &AxlPress_Av, double &RadPress_Av);
	void GetChemicalPotential(double &IdChemPot, double &ExChemPot);
	void GetHeatCapacity(double &Cv);
	void GetThermodynamicPotentials(double &MolarInternalEnergy, double &VolGibbsFreeEn, double &MolarGibbsFreeEn,
									double &MolarHelmholtzFreeEn, double &MolarEnthalpy, double &MolarEntropy);
	void GetOrderParameter(double &OrderParameter);
	void GetTrialMoves(double &Delta_L, double &Delta_T);
}

#endif
