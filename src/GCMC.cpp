/*
 * GCMC.cpp
 *
 *  Created on: Dec 24, 2011
 *      Author: Mohsen Sadeghi
 */

#include "VecQuatMath.hpp"
#include "WaterConstants.hpp"
#include "WaterMol.hpp"
#include "WaterGCSim.hpp"

#include <time.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>

using namespace std;
using namespace GCMonteCarlo;

ofstream ResultFile;

double CNTRadius, CNTLength, Temperature, ChemicalPotential, ResPressure0, ResPressure;

int NSteps, NSamples;

void WriteHeaderToResultFile(string FileName) {

	stringstream SS;
	string ResultFileName;

	SS << FileName << "_data.csv";

	ResultFileName = SS.str();

	ResultFile.open(ResultFileName.c_str());

	ResultFile << "\"Water molecules in " << CNTRadius << " nanopore.\"" << '\n';
	ResultFile << "\"Monte Carlo simulation in NVT ensemble with "<< NSteps <<" MC steps.\"" << '\n';

	ResultFile << "\"Set Chemical Potential (kJ/mol)\"" << ",";

	ResultFile << "\"Temperature (K)\"" << ",";

	ResultFile << "\"Number of Samples\"" << ",";

	ResultFile << "\"Number of Particles\"" << ",";

	ResultFile << "\"Density (g/cm3)\"" << ",";

	ResultFile << "\"Water-Water Energy (kJ/mol)\"" << ",";
	ResultFile << "\"Water-Wall Energy (kJ/mol)\"" << ",";
	ResultFile << "\"Total Potential Energy (kJ/mol)\"" << ",";

	ResultFile << "\"Axial Pressure (Bar)\"" << ",";
	ResultFile << "\"Radial Pressure (Bar)\"" << ",";

	ResultFile << "\"Chemical Potential (kJ/mol)\"" << ",";
	ResultFile << "\"Internal Energy (kJ/mol)\"" << ",";
	ResultFile << "\"Enthalpy (kJ/mol)\"" << ",";
	ResultFile << "\"Volumetric Gibbs Free Energy (kJ/m3)\"" << ",";
	ResultFile << "\"Gibbs Free Energy (kJ/mol)\"" << ",";
	ResultFile << "\"Helmholtz Free Energy (kJ/mol)\"" << ",";
	ResultFile << "\"Entropy (J/mol.K)\"" << ",";

	ResultFile << "\"Isothermal Compressibility (1/Pa)\"" << ",";

	ResultFile << "\"Molar Heat Capacity (J/mol.K)\"" << ",";

	ResultFile << "\"Order Parameter\"" << '\n';

	ResultFile.flush();
}

void WriteDataToResultFile()
{

    double N_Av, N_Var, N_Err, Density_Av;
	double WtWtEn_Av, WtWlEn_Av, TotEn_Av;
	double WtWtEn_Var, WtWlEn_Var, TotEn_Var;
	double WtWtEn_Err, WtWlEn_Err, TotEn_Err;
	double AxlPress_Av, RadPress_Av;
	double IdChemPot, ExChemPot;
	double Cv;
	double MolarInternalEnergy, VolGibbsFreeEn, MolarGibbsFreeEn, MolarHelmholtzFreeEn, MolarEnthalpy, MolarEntropy;
	double IsothermalComp;
	double OrderParam;

	GetDensity(N_Av, N_Var, N_Err, Density_Av);

	GetCompressibility(IsothermalComp);

	GetEnergies(WtWtEn_Av, WtWtEn_Var, WtWtEn_Err,
				WtWlEn_Av, WtWlEn_Var, WtWlEn_Err,
				TotEn_Av, TotEn_Var, TotEn_Err);

	GetPressures(AxlPress_Av, RadPress_Av);

	GetChemicalPotential(IdChemPot, ExChemPot);

	GetHeatCapacity(Cv);

	GetThermodynamicPotentials(MolarInternalEnergy, VolGibbsFreeEn, MolarGibbsFreeEn,
							   MolarHelmholtzFreeEn, MolarEnthalpy, MolarEntropy);

	GetOrderParameter(OrderParam);

	ResultFile << ChemicalPotential << ",";

	ResultFile << Temperature << ",";

	ResultFile << NSamples << ",";

	ResultFile << N_Av << ",";
	ResultFile << Density_Av << ",";

	ResultFile << WtWtEn_Av << ",";
	ResultFile << WtWlEn_Av << ",";
	ResultFile << TotEn_Av << ",";

	ResultFile << AxlPress_Av << ",";
	ResultFile << RadPress_Av << ",";

	ResultFile << IdChemPot + ExChemPot << ",";

	ResultFile << MolarInternalEnergy << ",";
	ResultFile << MolarEnthalpy << ",";
	ResultFile << VolGibbsFreeEn << ",";
	ResultFile << MolarGibbsFreeEn << ",";
	ResultFile << MolarHelmholtzFreeEn << ",";
	ResultFile << MolarEntropy << ",";

	ResultFile << IsothermalComp << ",";

	ResultFile << Cv << ",";

	ResultFile << OrderParam << '\n';

	ResultFile.flush();
}

void WriteAcceptRatios()
{
	double MovAR, RotAR, AddAR, RemAR;

	GetAcceptRatios(MovAR, RotAR, AddAR, RemAR);

	cout << "Mov A.R. = " << (MovAR * 100.0) << '\n';
	cout << "Rot A.R. = " << (RotAR * 100.0) << '\n';
	cout << "Add A.R. = " << (AddAR * 100.0) << '\n';
	cout << "Rem A.R. = " << (RemAR * 100.0) << '\n';
}

void CloseFiles()
{
	ResultFile.close();
}

void SimMeta()
{
	int Loop;

	string GeneralFileName;
	stringstream FileName;
	double DeltaT = -10.0;

	NSteps = (int)5e6;
	NSamples = (int)5e4;
	CNTLength = 4.0e-9;
	CNTRadius = 0.64e-9;
	Temperature = 360.0;
	ResPressure0 = 27.0 * 133.322368; // 27 Torr

	SimulationInit(CNTLength, CNTRadius, Temperature, ChemicalPotential, 1.0e-11, 0.06, wm_SPC_E);
	
	GeneralFileName = "..\\Output\\GCMC_Filling_5e6_L4";

	WriteHeaderToResultFile(GeneralFileName);

	Loop = 0;

	while (Temperature < 365.0)
	{
		Loop++;

		if (Temperature < 250.0)
		{
			DeltaT = 10.0;
		}

		Temperature += DeltaT;

		ResPressure = ResPressure0 * Temperature / 300.0;

		SetReservoirParams(Temperature, ResPressure, ChemicalPotential);
		SetTrialMoves(1.0e-11, 0.06);

		cout << "Stage = " << Loop << '\n';
		cout << "Chemical Potential = " << ChemicalPotential << '\n';
		cout << "Temperature = " << Temperature << '\n';

		ResetCounters();

		cout << "Relaxing started..." << '\n';

		MakeMCSteps(NSteps, false, NSamples);

		WriteAcceptRatios();

		ResetCounters();

		cout << "Sampling started..." << '\n';

		MakeMCSteps(NSteps * 3, true, NSamples);

		WriteAcceptRatios();

		WriteDataToResultFile();

		FileName.str("");
		FileName << GeneralFileName << "_coord_stage_" << Loop << ".xyz";
		FileName.flush();
		ExportCoords(FileName.str());

		FileName.str("");
		FileName << GeneralFileName << "_prob_stage_" << Loop << ".csv";
		FileName.flush();
		ExportProbs(FileName.str());

		FileName.str("");
		FileName << GeneralFileName << "_debye_stage_" << Loop << ".csv";
		FileName.flush();
		ExportDebye(FileName.str());

	}

	CloseFiles();
	SimulationEnd();
}

int main()
{
	SimMeta();
	/*
	int Loop;

	string GeneralFileName;
	stringstream FileName;
	double DeltaT = -10.0;

	NSteps = (int)5e6;
	NSamples = (int)5e4;
	CNTLength = 4.0e-9;
	CNTRadius = 14.4e-10 / 2.0;
	//CNTRadius = 0.44e-9;
	Temperature = 340.0;
	//Temperature = 298.0;
	//ChemicalPotential = -55.0;
	ResPressure0 = 27.0 * 133.322368; // 27 Torr

//	SimulationInit(CNTLength, CNTRadius, Temperature, ChemicalPotential, 1.0e-11, 0.06, wm_SPC_E);
	SimulationInit(CNTLength, CNTRadius, Temperature, ChemicalPotential, 1.0e-11, 0.06, wm_TIP4P_2005);
	
	GeneralFileName = "..\\Output\\GCMC_Freezing_5e6_L4";

	WriteHeaderToResultFile(GeneralFileName);

	Loop = 0;
//	Temperature = 20.0;
//	while (ChemicalPotential < -55.0)
	while (Temperature < 345.0)
//	while (Temperature > 150.0)
	{
		Loop++;

		if (Temperature < 160.0)
		{
			DeltaT = 10.0;
		}

		Temperature += DeltaT;

		ResPressure = ResPressure0 * Temperature / 300.0;

		SetReservoirParams(Temperature, ResPressure, ChemicalPotential);
		SetTrialMoves(1.0e-11, 0.06);

		//SetTemperature(Temperature);

		cout << "Stage = " << Loop << '\n';
		cout << "Chemical Potential = " << ChemicalPotential << '\n';
		cout << "Temperature = " << Temperature << '\n';

		ResetCounters();

		cout << "Relaxing started..." << '\n';

		MakeMCSteps(NSteps, false, NSamples);

		WriteAcceptRatios();

		ResetCounters();

		cout << "Sampling started..." << '\n';

		MakeMCSteps(NSteps * 3, true, NSamples);

		WriteAcceptRatios();

		WriteDataToResultFile();

		FileName.str("");
		FileName << GeneralFileName << "_coord_stage_" << Loop << ".xyz";
		FileName.flush();
		ExportCoords(FileName.str());

		FileName.str("");
		FileName << GeneralFileName << "_prob_stage_" << Loop << ".csv";
		FileName.flush();
		ExportProbs(FileName.str());

		FileName.str("");
		FileName << GeneralFileName << "_debye_stage_" << Loop << ".csv";
		FileName.flush();
		ExportDebye(FileName.str());

		//ChemicalPotential += 0.2;
		//SetChemicalPotential(ChemicalPotential);
		
	}

	CloseFiles();
	SimulationEnd();
	*/

	return 0;
}



