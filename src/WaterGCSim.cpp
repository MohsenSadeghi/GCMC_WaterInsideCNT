/*
 * WaterGCSim.cpp
 *
 *  Created on: Dec 24, 2011
 *      Author: Mohsen Sadeghi
 */

#include "WaterGCSim.hpp"

#include "VecQuatMath.hpp"
#include "WaterConstants.hpp"
#include "WaterMol.hpp"

#include <iostream>
#include <fstream>
#include <time.h>

using namespace std;

// Number of molecules
int GCMonteCarlo::N = 0;

// Length of the box
double GCMonteCarlo::L = 0.0;

// Half the length of the box
double GCMonteCarlo::HL = 0.0;

// Radius of the cylindrical pore
double GCMonteCarlo::Rt;
double GCMonteCarlo::Rt2;

// Temperature
double GCMonteCarlo::T;
double GCMonteCarlo::Beta; // Beta = 1 / (kb * T)

// Chemical Potential
double GCMonteCarlo::ChemPot;

// Step size for translational and rotational moves
double GCMonteCarlo::DL = 0.0;
double GCMonteCarlo::DT = 0.0;

double GCMonteCarlo::q_trans = 0.0;
double GCMonteCarlo::q_rot = 0.0;
double GCMonteCarlo::q_vib = 0.0;
double GCMonteCarlo::q_elec = 0.0;
double GCMonteCarlo::q_mol = 0.0;

double GCMonteCarlo::ProbConst = 0.0;

int GCMonteCarlo::NMovStep = 0, GCMonteCarlo::NRotStep = 0;
int GCMonteCarlo::NAddStep = 0, GCMonteCarlo::NRemStep = 0;
int GCMonteCarlo::NMovAcc = 0, GCMonteCarlo::NRotAcc = 0;
int GCMonteCarlo::NAddAcc = 0, GCMonteCarlo::NRemAcc = 0;

// Number of acquired samples
double GCMonteCarlo::NSample = 0.0;
double GCMonteCarlo::NCPSample = 0.0;
double GCMonteCarlo::NPRSample = 0.0;
double GCMonteCarlo::NOPSample = 0.0;
double GCMonteCarlo::NDBSample = 0.0;

double GCMonteCarlo::Sam_N = 0.0;
double GCMonteCarlo::Sam_N2 = 0.0;

double GCMonteCarlo::Sam_WtWtEn_N = 0.0, GCMonteCarlo::Sam_WtWlEn_N = 0.0, GCMonteCarlo::Sam_TotEn_N = 0.0;
double GCMonteCarlo::Sam_WtWtEn_N2 = 0.0, GCMonteCarlo::Sam_WtWlEn_N2 = 0.0, GCMonteCarlo::Sam_TotEn_N2 = 0.0;
double GCMonteCarlo::Sam_WtWtEn = 0.0, GCMonteCarlo::Sam_WtWlEn = 0.0, GCMonteCarlo::Sam_TotEn = 0.0;
double GCMonteCarlo::Sam_WtWtEn2 = 0.0, GCMonteCarlo::Sam_WtWlEn2 = 0.0, GCMonteCarlo::Sam_TotEn2 = 0.0;
double GCMonteCarlo::Sam_VirX = 0.0, GCMonteCarlo::Sam_VirY = 0.0, GCMonteCarlo::Sam_VirZ = 0.0;
double GCMonteCarlo::Sam_VirW = 0.0;
double GCMonteCarlo::Sam_IdChemPot = 0.0;
double GCMonteCarlo::Sam_BoltzFact = 0.0;
double GCMonteCarlo::Sam_OrdParam = 0.0;

int *GCMonteCarlo::Locate;

double GCMonteCarlo::NProb = 0.0;
double *GCMonteCarlo::Sam_Prob_H, *GCMonteCarlo::Sam_Prob_O;
double GCMonteCarlo::NDebye;
double *GCMonteCarlo::Sam_Debye_I;

ofstream GCMonteCarlo::LogFile;

double GCMonteCarlo::WaterWallEnergy(int ind)
{
	Vector O_Pos;

	WaterMolCoord(ind, 0, O_Pos);

	double r2 = O_Pos.y * O_Pos.y + O_Pos.z * O_Pos.z;

	double rr2 = r2 / Rt2;
	double rr4 = rr2 * rr2;
	double rr6 = rr4 * rr2;
	double rr8 = rr4 * rr4;
	double rr10 = rr6 * rr4;

	double WtWEn = E_MAX;

	if (rr2 < 1.0)
	{
		double X = Wall_Sigma_red / (Rt * (1.0 - rr2));
		double X2 = X * X;
		double X4 = X2 * X2;
		double X10 = X4 * X4 * X2;

		// double F1 = 55.3489 * rr6 +  54.1091 * rr4 + 21.9908 * rr2 + 0.9167;
		// double F2 =  0.0057 * rr6 +   0.1393 * rr4 +  2.2503 * rr2 + 1.0000;

		double F1 = 0.0620 * rr10 + 6.0546 * rr8 + 43.0673 * rr6 +
			62.0154 * rr4 + 20.2500 * rr2 + 1.0000;
		double F2 = 0.0007 * rr10 - 0.0003 * rr8 + 0.00450 * rr6 +
			0.14050 * rr4 + 2.2500 * rr2 + 1.0000;

		WtWEn = Wall_C_red * (63.0 / 32.0 * F1 * X10 - 3.0 * F2 * X4);
		// WtWEn = Wall_Phi0 * exp(Wall_L * (rr - Rt));
	}

	return(WtWEn);
}

void GCMonteCarlo::WaterWallVirial(int ind, double &VirW)
{
	//The virial of the force exerted on the wall by particle ind

	Vector rO_G;
	double Fw;

	WaterMolCoord(ind, 0, rO_G);

	double r2 = rO_G.y * rO_G.y + rO_G.z * rO_G.z;
	double r1 = sqrt(r2);
	double r_1 = 1.0 / r1;

	double X = r2 / Rt2;
	double X2 = X * X;
	double X3 = X2 * X;
	double X4 = X3 * X;
	double X5 = X4 * X;

	Fw = E_MAX;

	if (X < 1.0)
	{
		double Y = (Rt / Wall_Sigma_red) * (1.0 - X);
		double Y_2 = 1.0 / (Y * Y);
		double Y_4 = Y_2 * Y_2;
		double Y_5 = Y_4 / Y;
		double Y_10 = Y_5 * Y_5;
		double Y_11 = Y_10 / Y;

		double Rt_s = Rt / Wall_Sigma_red;

		double F1 = 0.0620 * X5 + 6.0546 * X4 + 43.0673 * X3 +
			62.0154 * X2 + 20.2500 * X + 1.0000;
		double F2 = 0.0007 * X5 - 0.0003 * X4 + 0.00450 * X3 +
			0.14050 * X2 + 2.2500 * X + 1.0000;

		double dF1_dX = 0.3100 * X4 + 24.2184 * X3 + 129.2019 * X2 +
			124.0308 * X + 20.2500;
		double dF2_dX = 0.0035 * X4 - 0.0012 * X3 + 0.0135 * X2 +
			   0.281 * X + 2.2500;

		Fw = 2.0 * Wall_C_red * r_1 * X *
							(63.0 / 32.0 * dF1_dX * Y_10
							+ 315.0 / 16.0 * Rt_s * F1 * Y_11
							- 3.0 * dF2_dX * Y_4
							- 12.0 * Rt_s * F2 * Y_5);
	}

	VirW = (Rt - r1) * Fw;
}

double GCMonteCarlo::WaterEnergy(int ind)
{
	int i;
	int Lind = Locate[ind];

	double WtEn = WaterWallEnergy(Lind);

	for (i = 0; i < ind; i++)
	{
		WtEn += WaterWaterEnergy(Lind, Locate[i]);
	}

	for (i = ind + 1; i < N; i++)
	{
		WtEn += WaterWaterEnergy(Lind, Locate[i]);
	}

	return(WtEn);
}

void GCMonteCarlo::CalcEnergies(double &WtWtEn, double &WtWlEn)
{
	WtWtEn = 0.0;
	WtWlEn = 0.0;

	int Lind;

	for (int i = 0; i < N; i++)
	{
		Lind = Locate[i];

		WtWlEn += WaterWallEnergy(Lind);

		for (int j = i + 1; j < N; j++)
		{
			WtWtEn += WaterWaterEnergy(Lind, Locate[j]);
		}
	}
}

void GCMonteCarlo::CalcVirials(double &VirX, double &VirY, double &VirZ, double &VirW)
{
	double VirWi;
	Vector Vir_ij;
	int Lind;

	VirX = 0.0;
	VirY = 0.0;
	VirZ = 0.0;
	VirW = 0.0;

	for (int i = 0; i < N; i++)
	{
		Lind = Locate[i];

		WaterWallVirial(Lind, VirWi);

		VirW += VirWi;

		for (int j = i + 1; j < N; j++)
		{
			WaterWaterVirial(Lind, Locate[j], Vir_ij);

			VirX += Vir_ij.x;
			VirY += Vir_ij.y;
			VirZ += Vir_ij.z;
		}
	}
}

void GCMonteCarlo::CheckMovStep(int ind, Vector &dV)
{
	double EnOld, EnNew;
	int Lind = Locate[ind];

	EnOld = WaterEnergy(ind);

	WaterMolPush(Lind);

	V_AddTo(W[Lind].rM, dV);
	Wrap1D(W[Lind].rM);

	EnNew = WaterEnergy(ind);

	double BE = -Beta * (EnNew - EnOld);

	if (BE > 0.0)
	{
		NMovAcc++;
	}
	else
	{
		if (exp(BE) > Rand)
		{
			NMovAcc++;
		}
		else
		{
			WaterMolPop(Lind);
		}
	}

}

void GCMonteCarlo::CheckRotStep(int ind, Quaternion &dQ)
{
	double EnOld, EnNew;
	int Lind = Locate[ind];

	EnOld = WaterEnergy(ind);

	WaterMolPush(Lind);

	WaterMolRotate(Lind, dQ);

	EnNew = WaterEnergy(ind);

	double BE = -Beta * (EnNew - EnOld);

	if (BE > 0.0)
	{
		NRotAcc++;
	}
	else
	{
		if (exp(BE) > Rand)
		{
			NRotAcc++;
		}
		else
		{
			WaterMolPop(Lind);
		}
	}

}

void GCMonteCarlo::CheckAddStep()
{
	double EnCh;
	int Lind = Locate[N];
	bool Acc = false;

	EnCh = WaterEnergy(N);

	double BE = -Beta * EnCh;

	if (BE > 100.0)
	{
		Acc = true;
	}
	else
	{
		double PR = (ProbConst / (double)(N + 1)) * exp(BE);
		
		if (PR > Rand)
		{
			Acc = true;
		}
	}

	if (Acc)
	{
		NAddAcc++;
		N++;
	}

}

void GCMonteCarlo::CheckRemStep(int ind)
{
	int i;
	double EnCh;

	int Lind = Locate[ind];
	bool Acc = false;

	EnCh = WaterEnergy(ind);

	double BE = Beta * EnCh;

	if (BE > 100.0)
	{
		Acc = true;
	}
	else
	{
		double PR = ((double)N / ProbConst) * exp(BE);

		if (PR > Rand)
		{
			Acc = true;
		}
	}

	if (Acc)
	{
		for (i = ind; i < N - 1; i++)
		{
			Locate[i] = Locate[i + 1];
		}

		Locate[N - 1] = Lind;

		NRemAcc++;
		N--;
	}

}

void GCMonteCarlo::StartSampling()
{
	int i;

	NSample = 0.0;
	NCPSample = 0.0;
	NPRSample = 0.0;
	NOPSample = 0.0;
	NDBSample = 0.0;

	Sam_N = 0.0;
	Sam_N2 = 0.0;

	Sam_WtWtEn = 0.0;
	Sam_WtWlEn = 0.0;
	Sam_TotEn = 0.0;

	Sam_WtWtEn2 = 0.0;
	Sam_WtWlEn2 = 0.0;
	Sam_TotEn2 = 0.0;

	Sam_WtWtEn_N = 0.0;
	Sam_WtWlEn_N = 0.0;
	Sam_TotEn_N = 0.0;

	Sam_WtWtEn_N2 = 0.0;
	Sam_WtWlEn_N2 = 0.0;
	Sam_TotEn_N2 = 0.0;

	Sam_VirX = 0.0;
	Sam_VirY = 0.0;
	Sam_VirZ = 0.0;
	Sam_VirW = 0.0;

	Sam_IdChemPot = 0.0;
	Sam_BoltzFact = 0.0;

	Sam_OrdParam = 0.0;

	NProb = floor(Rt * OO_Sigma / RADIAL_RES) + 1.0;

	Sam_Prob_H = new double[(int)NProb];
	Sam_Prob_O = new double[(int)NProb];

	for (i = 0; i < NProb; i++)
	{
		Sam_Prob_H[i] = 0.0;
		Sam_Prob_O[i] = 0.0;
	}

	NDebye = 500.0;
	Sam_Debye_I = new double[(int)NDebye];

	for (i = 0; i < NDebye; i++)
	{
		Sam_Debye_I[i] = 0.0;
	}
}

void GCMonteCarlo::SampleDebye()
{
	int i, j, k, Lind1, Lind2;
	Vector O_Pos1;//, H1_Pos1, H2_Pos1;
	Vector O_Pos2;//, H1_Pos2, H2_Pos2;
	Vector dS;
	double rij;
	double q, q2, q3, q4, q5, q6, f_O, f_O2, factor, Intensity, ph;

	factor = OO_Sigma * 1.0e10;

	if (N > 1)
	{
		for (k = 0; k < NDebye; k ++)
		{
			q = 2.0 + (double)k / NDebye * 2.0;
			q2 = q * q;
			q3 = q2 * q;
			q4 = q3 * q;
			q5 = q4 * q;
			q6 = q5 * q;

			f_O = -9e-06 * q6 + 0.0004 * q5 - 0.0079 * q4 + 0.063 * q3 - 0.1086 * q2 - 1.2639 * q + 7.2567;
			f_O2 = f_O * f_O;
			Intensity = 0.0;

			for (i = 0; i < N - 1; i ++)
			{
				Lind1 = Locate[i];

				WaterMolCoord(Lind1, 0, O_Pos1);
				//WaterMolCoord(Lind1, 1, H1_Pos1);
				//WaterMolCoord(Lind1, 2, H2_Pos1);

				for (j = i + 1; j < N; j ++)
				{
					Lind2 = Locate[j];
	
					WaterMolCoord(Lind2, 0, O_Pos2);
					//WaterMolCoord(Lind2, 1, H1_Pos2);
					//WaterMolCoord(Lind2, 2, H2_Pos2);
					
					V_Sub(dS, O_Pos2, O_Pos1);
					Wrap1D(dS);

					rij = V_Len(dS);
					
					ph = q * rij * factor;

					Intensity += f_O2 * sin(ph) / ph;
				}
			}

			Sam_Debye_I[k] += (double)N * f_O2 + 2.0 * Intensity;
		}
	
		NDBSample += 1.0;
	}

}

void GCMonteCarlo::SampleChemPot()
{
	Vector Pos;

	double nR = 2.0;
	double ny, nz;
	Quaternion Q = GenRandQuaternion();
	int ind = N_MAX - 1;
	int i;

	while (nR > 1.0)
	{
		ny = 2.0 * Rand - 1.0;
		nz = 2.0 * Rand - 1.0;
		nR = ny * ny + nz * nz;
	}

	Pos.x = Rand * L - L / 2.0;
	Pos.y = ny * Rt;
	Pos.z = nz * Rt;

	WaterMolSetPosition(ind, Pos);
	WaterMolSetOrientation(ind, Q);

	double dEn = WaterWallEnergy(ind);

	for (i = 0; i < N; i++)
	{
		dEn += WaterWaterEnergy(ind, Locate[i]);
	}

	Sam_BoltzFact += exp(-Beta * dEn);

	double DN = (double)N;

	double IdChemPot = - T * log((q_mol) / (DN + 1.0)) * OO_Epsilon * kAvNum;
	Sam_IdChemPot += IdChemPot;

	NCPSample += 1.0;
}

void GCMonteCarlo::SampleProbs()
{
	int Prob_Ind;
	int Lind;
	Vector O_Pos, H1_Pos, H2_Pos;
	double Rad_O, Rad_H1, Rad_H2, Y, Z;

	if (N > 0)
	{
		for (int i = 0; i < N; i++)
		{
			Lind = Locate[i];

			WaterMolCoord(Lind, 0, O_Pos);
			WaterMolCoord(Lind, 1, H1_Pos);
			WaterMolCoord(Lind, 2, H2_Pos);

			Y = O_Pos.y;
			Z = O_Pos.z;
			Rad_O = sqrt(Y * Y + Z * Z);

			Y = H1_Pos.y;
			Z = H1_Pos.z;
			Rad_H1 = sqrt(Y * Y + Z * Z);

			Y = H2_Pos.y;
			Z = H2_Pos.z;
			Rad_H2 = sqrt(Y * Y + Z * Z);

			Prob_Ind = (int)floor((Rad_O / Rt) * NProb);
			Sam_Prob_O[Prob_Ind] ++;

			Prob_Ind = (int)floor((Rad_H1 / Rt) * NProb);
			Sam_Prob_H[Prob_Ind] ++;
			Prob_Ind = (int)floor((Rad_H2 / Rt) * NProb);
			Sam_Prob_H[Prob_Ind] ++;
		}
	
		NPRSample += 1.0;
	}	
}

void GCMonteCarlo::SampleOrderParameter()
{
	Vector O_Pos, H1_Pos, H2_Pos;
	Vector V1, V2, V;
	int Lind;
	double VLen, cosT, cos2T_av;

	cos2T_av = 0.0;
	
	if (N > 0)
	{
		for (int i = 0; i < N; i++)
		{
			Lind = Locate[i];

			WaterMolCoord(Lind, 0, O_Pos);
			WaterMolCoord(Lind, 1, H1_Pos);
			WaterMolCoord(Lind, 2, H2_Pos);

			V_Sub(V1, O_Pos, H1_Pos);
			V_Sub(V2, O_Pos, H2_Pos);
			V_Add(V, V1, V2);
			VLen = V_Len(V);

			cosT = V.x / VLen;
			cos2T_av += cosT * cosT;
		}

		cos2T_av /= (double)N;

		Sam_OrdParam += cos2T_av;

		NOPSample += 1.0;
	}

}

void GCMonteCarlo::Sample()
{
	double WtWtEn, WtWlEn;
	double VirX, VirY, VirZ, VirW;

	NSample += 1.0;

	CalcEnergies(WtWtEn, WtWlEn);
	CalcVirials(VirX, VirY, VirZ, VirW);
	
	double DN = (double)N;
		
	Sam_N += DN;
	Sam_N2 += DN * DN;

	if (N > 0) {

		double SE1 = WtWtEn * OO_Epsilon;
		double SE1_N = SE1 * DN;

		Sam_WtWtEn += SE1;
		Sam_WtWtEn2 += SE1 * SE1;
		Sam_WtWtEn_N += SE1_N;
		Sam_WtWtEn_N2 += SE1_N * SE1_N;

		double SE2 = WtWlEn * OO_Epsilon;
		double SE2_N = SE2 * DN;

		Sam_WtWlEn += SE2;
		Sam_WtWlEn2 += SE2 * SE2;
		Sam_WtWlEn_N += SE2_N;
		Sam_WtWlEn_N2 += SE2_N * SE2_N;

		double SE3 = SE1 + SE2;
		double SE3_N = SE1_N + SE2_N;

		Sam_TotEn += SE3;
		Sam_TotEn2 += SE3 * SE3;
		Sam_TotEn_N += SE3_N;
		Sam_TotEn_N2 += SE3_N * SE3_N;

		Sam_VirX += VirX * OO_Epsilon;
		Sam_VirY += VirY * OO_Epsilon;
		Sam_VirZ += VirZ * OO_Epsilon;
		Sam_VirW += VirW * OO_Epsilon;
	}
}

void GCMonteCarlo::SimulationInit(double Length, double Radius,
									double Temperature, double ChemicalPotential,
									double Delta_L, double Delta_Theta, int Wt_Model)
{
	LogFile.open("..\\Output\\simulation_log.txt");

	SetWaterParams(Wt_Model);

	SetTrialMoves(Delta_L, Delta_Theta);

	L = Length / OO_Sigma;
	HL = L / 2.0;
	Rt = Radius / OO_Sigma;
	Rt2 = Rt * Rt;

	SetWrapping(L);

	ChemPot = (ChemicalPotential / kAvNum) / OO_Epsilon;

	SetTemperature(Temperature);

	SetParticles(Wt_Model);

	srand((unsigned)time(0));

	LogFile << "Simulation Started!" << '\n';
}

void GCMonteCarlo::SetParticles(int Wt_Model)
{
	N = 0;
	BuildWaterMolecules(N_MAX, Wt_Model);

	Locate = new int[N_MAX];

	for (int i = 0; i < N_MAX; i++)
	{
		Locate[i] = -1;
	}

	Locate[N_MAX - 1] = N_MAX - 1;
}

void GCMonteCarlo::ResetCounters()
{
	NMovStep = 0;
	NMovAcc = 0;

	NRotStep = 0;
	NRotAcc = 0;

	NAddStep = 0;
	NAddAcc = 0;

	NRemStep = 0;
	NRemAcc = 0;
}

void GCMonteCarlo::MakeMCSteps(int MCSteps, bool EnableSampling, int SampleSteps)
{
	int ind, Action;
	int NewSampleSteps = (int)ceil((double)MCSteps / (double)SampleSteps);

	Vector dV, Pos;
	Quaternion dQ, Q;
	double ny, nz, nR;

	if (EnableSampling)
	{
		StartSampling();
	}

	for (int j = 0; j < MCSteps; j++)
	{
		Action = Random(4);

		switch (Action)
		{
			//Particle move
			case 0:

				if (N > 0)
				{
					ind = Random(N);

					dV.x = DL * (Rand - 0.5);
					dV.y = DL * (Rand - 0.5);
					dV.z = DL * (Rand - 0.5);

					NMovStep++;

					CheckMovStep(ind, dV);
				}

				break;

			//Particle rotate
			case 1:

				if (N > 0)
				{
					ind = Random(N);

					dQ = GenRandQuaternion();
					Q_Scale(dQ, DT);

					NRotStep++;

					CheckRotStep(ind, dQ);
				}

				break;

			//Particle add
			case 2:

				Q = GenRandQuaternion();
				nR = 2.0;

				while (nR > 1.0)
				{
					ny = 2.0 * Rand - 1.0;
					nz = 2.0 * Rand - 1.0;
					nR = ny * ny + nz * nz;
				}

				Pos.x = (Rand - 0.5) * L;
				Pos.y = ny * Rt;
				Pos.z = nz * Rt;

				if (Locate[N] == -1)
				{
					Locate[N] = N;
				}

				WaterMolSetPosition(Locate[N], Pos);
				WaterMolSetOrientation(Locate[N], Q);

				NAddStep++;

				CheckAddStep();

				break;

			//Particle remove
			case 3:

				if (N > 0)
				{
					ind = Random(N);

					NRemStep++;

					CheckRemStep(ind);
				}

				break;
		}

		if (EnableSampling)
		{
			SampleChemPot();
			SampleProbs();
			SampleOrderParameter();

			if (j % NewSampleSteps == 0)
			{
				SampleDebye();
				Sample();
			}
		}
		else if (j % 1000 == 1)
		{
				CorrectStepSize(0.4);
		}
	}
}

void GCMonteCarlo::CorrectStepSize(double TargetAR)
{
	double MovAR, RotAR, AddAR, RemAR;

	GetAcceptRatios(MovAR, RotAR, AddAR, RemAR);

	if (MovAR < (TargetAR - 0.01))
	{
		DL *= 0.9;
	}
	else if (MovAR > (TargetAR + 0.01))
	{
		DL /= 0.9;
	}

	if (RotAR < (TargetAR - 0.01))
	{
		DT *= 0.9;
	}
	else if (RotAR > (TargetAR + 0.01))
	{
		DT /= 0.9;
	}

	ResetCounters();
}

void GCMonteCarlo::SimulationEnd()
{
	DestroyWaterMolecules();

	delete []Locate;
	Locate = NULL;

	delete []Sam_Prob_H;
	Sam_Prob_H = NULL;

	delete []Sam_Prob_O;
	Sam_Prob_O = NULL;

	LogFile << "Simulation Finished!" << '\n';
	LogFile.close();
}

void GCMonteCarlo::SetTemperature(double Temperature)
{
	T = Temperature * Kb / OO_Epsilon;
	Beta = 1.0 / T;

	double Ixx_s = sqrt(Ixx_H2O);
	double Iyy_s = sqrt(Iyy_H2O);
	double Izz_s = sqrt(Izz_H2O);

	double Lambda_red = (hP / sqrt(2.0 * pi * Mass_H2O * Kb * Temperature)) / OO_Sigma;

	double Volume_red = pi * Rt2 * L;

	q_trans = Volume_red / pow(Lambda_red, 3.0);

	q_rot = 4.0 * pow(pi, 3.5)
				* Ixx_s * Iyy_s * Izz_s
				* pow(2.0 * Kb * Temperature, 1.5) / pow(hP, 3.0);

	q_vib =		exp(-thVib1_H2O / (2.0 * Temperature)) / (1.0 - exp(-thVib1_H2O / Temperature))
			*	exp(-thVib2_H2O / (2.0 * Temperature)) / (1.0 - exp(-thVib2_H2O / Temperature))
			*	exp(-thVib3_H2O / (2.0 * Temperature)) / (1.0 - exp(-thVib3_H2O / Temperature));
	
	q_elec = exp(De_H2O / (Kb * Temperature));

	LogFile << "q_trans = " << q_trans << '\n';
	LogFile << "q_rot = " << q_rot << '\n';
	LogFile << "q_vib = " << q_vib << '\n';
	LogFile << "q_elec = " << q_elec << '\n';

//	q_mol = q_trans * q_rot * q_vib * q_elec;
	q_mol = q_trans * q_rot;

	ProbConst = q_mol * exp(Beta * ChemPot);
}

void GCMonteCarlo::SetReservoirParams(double Temperature, double Pressure, double &ChemicalPotential)
{
	T = Temperature * Kb / OO_Epsilon;
	Beta = 1.0 / T;

	double Press_red = Pressure * pow(OO_Sigma, 3.0) / OO_Epsilon;
	
	double Ixx_s = sqrt(Ixx_H2O);
	double Iyy_s = sqrt(Iyy_H2O);
	double Izz_s = sqrt(Izz_H2O);

	double Lambda_red = (hP / sqrt(2.0 * pi * Mass_H2O * Kb * Temperature)) / OO_Sigma;
	double Lambda_red3 = Lambda_red * Lambda_red * Lambda_red;

	double Volume_red = pi * Rt2 * L;

	q_trans = Volume_red / Lambda_red3;

	q_rot = 4.0 * pow(pi, 3.5)
				* Ixx_s * Iyy_s * Izz_s
				* pow(2.0 * Kb * Temperature, 1.5) / pow(hP, 3.0);

	ChemPot = T * log(Lambda_red3 * Beta * Press_red / q_rot);

	ChemicalPotential = ChemPot * OO_Epsilon * kAvNum;

	ProbConst = Volume_red * Beta * Press_red;
}

void GCMonteCarlo::SetTrialMoves(double Delta_L, double Delta_Theta)
{
	DL = Delta_L / OO_Sigma;
	DT = Delta_Theta;
}

void GCMonteCarlo::SetChemicalPotential(double ChemicalPotential)
{
	ChemPot = (ChemicalPotential / kAvNum) / OO_Epsilon;
	ProbConst = q_mol * exp(Beta * ChemPot);
}

void GCMonteCarlo::ExportCoords(string FileName)
{
	ofstream CoordFile;

	Vector V;

	CoordFile.open(FileName.c_str());

	CoordFile << N * 3 << '\n';
	CoordFile << "H" << N * 2 << "O" << N << '\n';

	for (int i = 0; i < N; i++)
	{
		WaterMolCoord(Locate[i], 0, V);

		CoordFile << "O" << '\t';
		CoordFile << V.x * OO_Sigma * 1.0e10 << '\t';
		CoordFile << V.y * OO_Sigma * 1.0e10 << '\t';
		CoordFile << V.z * OO_Sigma * 1.0e10 << '\n';

		WaterMolCoord(Locate[i], 1, V);

		CoordFile << "H" << '\t';
		CoordFile << V.x * OO_Sigma * 1.0e10 << '\t';
		CoordFile << V.y * OO_Sigma * 1.0e10 << '\t';
		CoordFile << V.z * OO_Sigma * 1.0e10 << '\n';

		WaterMolCoord(Locate[i], 2, V);

		CoordFile << "H" << '\t';
		CoordFile << V.x * OO_Sigma * 1.0e10 << '\t';
		CoordFile << V.y * OO_Sigma * 1.0e10 << '\t';
		CoordFile << V.z * OO_Sigma * 1.0e10 << '\n';

	}

	CoordFile.close();
}

void GCMonteCarlo::ExportProbs(string FileName)
{
	double Prob_r, Prob_O, Prob_H;
	ofstream ProbFile;

	ProbFile.open(FileName.c_str());

	ProbFile << "\"Radius\"" << ",";
	ProbFile << "\"Oxygen Atom Probability\"" << ",";
	ProbFile << "\"Hydrogen Atom Probability\"" << '\n';

	ProbFile.flush();

	if (NPRSample > 0.0)
	{
		double N_Av = Sam_N / NSample;

		double Prob_Area, rr1, rr2, Prob_Norm;

		for (int i = 0; i < NProb; i++)
		{
			rr1 = (double)i * RADIAL_RES * 1.0e9;
			rr2 = rr1 + RADIAL_RES * 1.0e9;

			Prob_r = rr1;

			Prob_Area = pi * (rr2 * rr2 - rr1 * rr1);
			Prob_Norm = NPRSample * N_Av * Prob_Area;

			Prob_O = Sam_Prob_O[i] / Prob_Norm;
			Prob_H = Sam_Prob_H[i] / (2.0 * Prob_Norm);

			ProbFile << Prob_r << ",";
			ProbFile << Prob_O << ",";
			ProbFile << Prob_H << '\n';
		}
	}

	ProbFile.close();
}

void GCMonteCarlo::ExportDebye(string FileName)
{
	int k;
	double q, Intensity;
	ofstream DebyeFile;

	DebyeFile.open(FileName.c_str());

	DebyeFile << "\"q (1/A)\"" << ",";
	DebyeFile << "\"Intensity (a.u.)\"" << '\n';

	DebyeFile.flush();

	if (NDBSample > 0.0)
	{
		for (k = 0; k < NDebye; k++)
		{
			q = 2.0 + (double)k / NDebye * 2.0;

			Intensity = Sam_Debye_I[k] / NDBSample;

			DebyeFile << q << ",";
			DebyeFile << Intensity << '\n';
		}
	}

	DebyeFile.close();
}

void GCMonteCarlo::GetAcceptRatios(double &MovAR, double &RotAR, double &AddAR, double &RemAR)
{
	if (NMovStep > 0)
	{
		MovAR = (double)NMovAcc / (double)NMovStep;
	}
	else
	{
		MovAR = 0.0;
	}

	if (NRotStep > 0)
	{
		RotAR = (double)NRotAcc / (double)NRotStep;
	}
	else
	{
		RotAR = 0.0;
	}

	if (NAddStep > 0)
	{
		AddAR = (double)NAddAcc / (double)NAddStep;
	}
	else
	{
		AddAR = 0.0;
	}

	if (NRemStep > 0)
	{
		RemAR = (double)NRemAcc / (double)NRemStep;
	}
	else
	{
		RemAR = 0.0;
	}
}

void GCMonteCarlo::GetDensity(double &N_Av, double &N_Var, double &N_Err, double &Density_Av)
{
	if (NSample > 0.0)
	{
		N_Av = Sam_N / NSample;
		N_Var = Sam_N2 / NSample - N_Av * N_Av;
		N_Err = sqrt(N_Var / NSample);

		double Radius = Rt * OO_Sigma - 0.5 * Wall_Sigma; //d* = d - sigma_C-O
		double Length = L * OO_Sigma;
		
		// Effective volume in cubic meteres
		double Veff = pi * Radius * Radius * Length;
		
		Density_Av = (N_Av * Mass_H2O) / Veff / 1000.0; //in gr/cm3
	}
}

void GCMonteCarlo::GetCompressibility(double &IsothermalComp)
{
	if (NSample > 0.0)
	{
		double Volume = pi * Rt * Rt * L * pow(OO_Sigma, 3.0);
		double kT = T * OO_Epsilon;
		double N_Av = Sam_N / NSample;
		double N_Var = Sam_N2 / NSample - N_Av * N_Av;

		IsothermalComp = N_Var * Volume / (N_Av * N_Av * kT); //1/Pa
	}

}

void GCMonteCarlo::GetEnergies(double &WtWtEn_Av, double &WtWtEn_Var, double &WtWtEn_Err,
								double &WtWlEn_Av, double &WtWlEn_Var, double &WtWlEn_Err,
								double &TotEn_Av, double &TotEn_Var, double &TotEn_Err)
{
	if (NSample > 0.0)
	{
		double N_Av = Sam_N / NSample;

		double E_Av = Sam_WtWtEn / NSample;
		WtWtEn_Av = E_Av / N_Av * kAvNum; // kJ/mol
		WtWtEn_Var = Sam_WtWtEn2 / NSample - E_Av * E_Av;
		WtWtEn_Err = sqrt(WtWtEn_Var / NSample) / N_Av * kAvNum;

		E_Av = Sam_WtWlEn / NSample;
		WtWlEn_Av = E_Av / N_Av * kAvNum; // kJ/mol
		WtWlEn_Var = Sam_WtWlEn2 / NSample - E_Av * E_Av;
		WtWlEn_Err = sqrt(WtWlEn_Var / NSample) / N_Av * kAvNum;

		E_Av = Sam_TotEn / NSample;
		TotEn_Av = E_Av / N_Av * kAvNum; // kJ/mol
		TotEn_Var = Sam_TotEn2 / NSample - E_Av * E_Av;
		TotEn_Err = sqrt(TotEn_Var / NSample) / N_Av * kAvNum;
    }
}

void GCMonteCarlo::GetPressures(double &AxlPress_Av, double &RadPress_Av)
{
	if (NSample > 0.0)
	{
		double N_Av = Sam_N / NSample;

		double Volume = pi * Rt * Rt * L * pow(OO_Sigma, 3.0);

		double kT = T * OO_Epsilon;
		double VirX_Av = Sam_VirX / NSample;
		double VirY_Av = Sam_VirY / NSample;
		double VirZ_Av = Sam_VirZ / NSample;
		double VirW_Av = Sam_VirW / NSample;

		AxlPress_Av = 1.0e-5 * (kT * N_Av + VirX_Av) / Volume;
		RadPress_Av = 1.0e-5 * (kT * N_Av + 0.5 * (VirY_Av + VirZ_Av + VirW_Av)) / Volume;
	}
}

void GCMonteCarlo::GetChemicalPotential(double &IdChemPot, double &ExChemPot)
{
	if (NCPSample > 0)
	{
		double BoltzFact_Av = Sam_BoltzFact / NCPSample;

		ExChemPot = - T * log(BoltzFact_Av) * OO_Epsilon * kAvNum;

		IdChemPot = Sam_IdChemPot / NCPSample;
	}
}

void GCMonteCarlo::GetHeatCapacity(double &Cv)
{
	if (NSample > 0.0)
	{
		double N_Av = Sam_N / NSample; // <N>
		double N2_Av = Sam_N2 / NSample; // <N^2>

		double U_Av = Sam_TotEn / NSample; // <U>  in Joules
		double U2_Av = Sam_TotEn2 / NSample; // <U^2>  in Joules^2
		double UN_Av = Sam_TotEn_N / NSample; // <UN>  in Joules

		double kT2 = T * T * OO_Epsilon * OO_Epsilon / Kb;

		double N_Var = N2_Av - N_Av * N_Av; // <N^2> - <N>^2
		double U_Var = U2_Av - U_Av * U_Av; // <U^2> - <U>^2
		double UN_Var = UN_Av - U_Av * N_Av; // <UN> - <U><N>

		Cv = ((U_Var - UN_Var * UN_Var / N_Var) / (N_Av * kT2) + 3.0 * Kb) * AvNum; // J / mol.K
    }
}

void GCMonteCarlo::GetThermodynamicPotentials(	double &MolarInternalEnergy, double &VolGibbsFreeEn, double &MolarGibbsFreeEn,
												double &MolarHelmholtzFreeEn, double &MolarEnthalpy, double &MolarEntropy)
{
	if (NSample > 0.0)
	{
		double N_Av = Sam_N / NSample;
		double ChemicalPotential = ChemPot * OO_Epsilon; //Joules per particle
		double Volume = pi * Rt * Rt * L * pow(OO_Sigma, 3.0);

		double GibbsFreeEn = ChemicalPotential * N_Av; // Joules
		VolGibbsFreeEn = GibbsFreeEn / Volume;	//kJ/m3
		MolarGibbsFreeEn = GibbsFreeEn / N_Av * kAvNum; //kJ/mol
		
		double WtWtEn_Av = Sam_WtWtEn / NSample; // Joules

		double kT = T * OO_Epsilon;
		double Temperature = kT / Kb;
		double InternalEnergy = WtWtEn_Av + 3.0 * N_Av * kT; //Joules
		
		MolarInternalEnergy = (InternalEnergy / N_Av + Pol_Corr) * kAvNum; //kJ/mol

		double VirX_Av = Sam_VirX / NSample;
		double VirY_Av = Sam_VirY / NSample;
		double VirZ_Av = Sam_VirZ / NSample;
		double VirW_Av = Sam_VirW / NSample;

		double PLV = kT * N_Av + VirX_Av;
		double PRV = kT * N_Av + 0.5 * (VirY_Av + VirZ_Av + VirW_Av);

		double PV = (2.0 * PRV + PLV) / 3.0;
		double ResEntropy = Kb * log(1.5);

		MolarEnthalpy = ((InternalEnergy + PV) / N_Av + Pol_Corr) * kAvNum;
		MolarHelmholtzFreeEn = ((GibbsFreeEn - PV) / N_Av - Temperature * ResEntropy) * kAvNum;	//kJ/mol
		MolarEntropy = (((InternalEnergy + PV - GibbsFreeEn) / Temperature) / N_Av + Pol_Corr / Temperature + ResEntropy) * AvNum; //J/(mol.K)
		
	}
	
}

void GCMonteCarlo::GetOrderParameter(double &OrderParameter)
{
	if (NOPSample > 0.0)
	{
		Sam_OrdParam /= NOPSample;

		OrderParameter = (3.0 * Sam_OrdParam - 1.0) / 2.0;
	}
}

void GCMonteCarlo::GetTrialMoves(double &Delta_L, double &Delta_T)
{
	Delta_L = DL * OO_Sigma * 1e12;
	Delta_T = DT;
}
