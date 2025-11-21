/*
 * WaterMol.cpp
 *
 *  Created on: Dec 23, 2011
 *      Author: Mohsen Sadeghi
 */
#include "VecQuatMath.hpp"
#include "WaterConstants.hpp"
#include "WaterMol.hpp"
#include "math.h"
#include <cstdlib>

int N_WaterMolecules = 0;
WaterMolecule *W;

Vector *BuffrA, BuffrM;
Quaternion BuffqM;

void BuildWaterMolecules(int Num, int WtModel)
{
	SetWaterParams(WtModel);

	N_WaterMolecules = Num;
	W = new WaterMolecule[Num];

	for (int i = 0; i < N_WaterMolecules; i ++)
	{
		WaterMolInit(i);
	}

	BuffrA = new Vector[4];
}

void DestroyWaterMolecules()
{
	for (int i = 0; i < N_WaterMolecules; i ++)
	{
		WaterMolDestroy(i);
	}

	delete []W;
	W = NULL;

}

void WaterMolInit(int ind)
{
	V_Zero(W[ind].rM);
	V_Zero(W[ind].rM_dot);
	V_Zero(W[ind].rM_2dot);
	V_Zero(W[ind].rM_2dot_c);
	V_Zero(W[ind].rM_3dot);
	V_Zero(W[ind].rM_4dot);

	Q_Zero(W[ind].qM);
	Q_Zero(W[ind].qM_dot);
	Q_Zero(W[ind].qM_dot_c);
	Q_Zero(W[ind].qM_2dot);
	Q_Zero(W[ind].qM_3dot);
	Q_Zero(W[ind].qM_4dot);

	W[ind].qM.a = 1.0;

	V_Zero(W[ind].wM);
	V_Zero(W[ind].wM_dot);
	V_Zero(W[ind].wM_dot_c);
	V_Zero(W[ind].wM_2dot);
	V_Zero(W[ind].wM_3dot);
	V_Zero(W[ind].wM_4dot);

	V_Zero(W[ind].Force);
	V_Zero(W[ind].Moment);

	double z_COM, z_H, z_M, y_H;

	switch (WaterModel)
	{
		case wm_SPC_E :

			W[ind].N_Atoms = 3;
			W[ind].rA = new Vector[W[ind].N_Atoms];
			W[ind].rA0 = new Vector[W[ind].N_Atoms];
			W[ind].qA = new double[W[ind].N_Atoms];

			z_COM = 2.0 * 	Bond_Length_O_H_red * cos(Bond_Angle_H_O_H / 2.0) * Mass_H_red;
			y_H = 			Bond_Length_O_H_red * sin(Bond_Angle_H_O_H / 2.0);
			z_H = z_COM - 	Bond_Length_O_H_red * cos(Bond_Angle_H_O_H / 2.0);

			V_Set(W[ind].rA0[0], 0.0, 	0.0, z_COM);
			V_Set(W[ind].rA0[1], 0.0,  y_H, z_H);
			V_Set(W[ind].rA0[2], 0.0, -y_H, z_H);

			W[ind].qA[0] = qO_red;
			W[ind].qA[1] = qH_red;
			W[ind].qA[2] = qH_red;

			break;

		case wm_TIP4P_2005 :

			W[ind].N_Atoms = 4;

			W[ind].rA = new Vector[W[ind].N_Atoms];
			W[ind].rA0 = new Vector[W[ind].N_Atoms];
			W[ind].qA = new double[W[ind].N_Atoms];

			z_COM = 2.0 * 	Bond_Length_O_H_red * cos(Bond_Angle_H_O_H / 2.0) * Mass_H_red;
			y_H = 			Bond_Length_O_H_red * sin(Bond_Angle_H_O_H / 2.0);
			z_H = z_COM - 	Bond_Length_O_H_red * cos(Bond_Angle_H_O_H / 2.0);
			z_M = z_COM - 	Bond_Length_O_M_red;

			V_Set(W[ind].rA0[0], 0.0, 	0.0, z_COM);
			V_Set(W[ind].rA0[1], 0.0,  y_H, z_H);
			V_Set(W[ind].rA0[2], 0.0, -y_H, z_H);
			V_Set(W[ind].rA0[3], 0.0,  0.0, z_M);

			W[ind].qA[0] = qO_red;
			W[ind].qA[1] = qH_red;
			W[ind].qA[2] = qH_red;
			W[ind].qA[3] = qM_red;

			break;
	}

	WaterMolUpdateOrientation(ind);

}

void WaterMolDestroy(int ind)
{
	delete []W[ind].rA0;
	W[ind].rA0 = NULL;

	delete []W[ind].rA;
	W[ind].rA = NULL;

	delete []W[ind].qA;
	W[ind].qA = NULL;
}

void WaterMolPush(int ind)
{
	for (int i = 0; i < W[ind].N_Atoms; i++)
	{
		BuffrA[i] = W[ind].rA[i];
	}

	BuffrM = W[ind].rM;
	BuffqM = W[ind].qM;
}

void WaterMolPop(int ind)
{
	for (int i = 0; i < W[ind].N_Atoms; i++)
	{
		W[ind].rA[i] = BuffrA[i];
	}

	W[ind].rM = BuffrM;
	W[ind].qM = BuffqM;
}

void WaterMolSetPosition(int ind, Vector &Position)
{
	W[ind].rM = Position;
}

void WaterMolSetOrientation(int ind, Quaternion &Orientation)
{
	W[ind].qM = Orientation;
	WaterMolUpdateOrientation(ind);
}

void WaterMolMove(int ind, Vector &dV)
{
	V_AddTo(W[ind].rM, dV);
}

void WaterMolRotate(int ind, Quaternion &dQ)
{
	Q_AddTo(W[ind].qM, dQ);
	Q_Normalize(W[ind].qM);

	WaterMolUpdateOrientation(ind);
}

void WaterMolCoord(int ind, int atom_ind, Vector &rA_L, Vector &rA_G)
{
	rA_L = W[ind].rA[atom_ind];
	V_Add(rA_G, W[ind].rM, rA_L);
}

void WaterMolCoord(int ind, int atom_ind, Vector &rA_G)
{
	V_Add(rA_G, W[ind].rM, W[ind].rA[atom_ind]);
}

void WaterMolUpdateLinAccel(int ind)
{
	W[ind].rM_2dot_c = W[ind].Force;
}

void WaterMolUpdateRotAccel(int ind)
{
	Vector Moment_b = Rotate_Space2Body(W[ind].Moment, W[ind].qM);

	W[ind].wM_dot_c.x = Moment_b.x / Ixx_H2O_red + I1_H2O_red * W[ind].wM.y * W[ind].wM.z;
	W[ind].wM_dot_c.y = Moment_b.y / Iyy_H2O_red + I2_H2O_red * W[ind].wM.z * W[ind].wM.x;
	W[ind].wM_dot_c.z = Moment_b.z / Izz_H2O_red + I3_H2O_red * W[ind].wM.x * W[ind].wM.y;
}

void WaterMolUpdateQuat(int ind)
{
	W[ind].qM_dot_c.a = - 0.5 * ( W[ind].qM.b * W[ind].wM.x + W[ind].qM.c * W[ind].wM.y + W[ind].qM.d * W[ind].wM.z);
	W[ind].qM_dot_c.b =   0.5 * ( W[ind].qM.a * W[ind].wM.x - W[ind].qM.d * W[ind].wM.y + W[ind].qM.c * W[ind].wM.z);
	W[ind].qM_dot_c.c =   0.5 * ( W[ind].qM.d * W[ind].wM.x + W[ind].qM.a * W[ind].wM.y - W[ind].qM.b * W[ind].wM.z);
	W[ind].qM_dot_c.d =   0.5 * (-W[ind].qM.c * W[ind].wM.x + W[ind].qM.b * W[ind].wM.y + W[ind].qM.a * W[ind].wM.z);
}

void WaterMolUpdateOrientation(int ind)
{
	double ab = W[ind].qM.a * W[ind].qM.b;
	double ac = W[ind].qM.a * W[ind].qM.c;
	double ad = W[ind].qM.a * W[ind].qM.d;
	double b2 = W[ind].qM.b * W[ind].qM.b;
	double bc = W[ind].qM.b * W[ind].qM.c;
	double bd = W[ind].qM.b * W[ind].qM.d;
	double c2 = W[ind].qM.c * W[ind].qM.c;
	double cd = W[ind].qM.c * W[ind].qM.d;
	double d2 = W[ind].qM.d * W[ind].qM.d;

	for (int i = 0; i < W[ind].N_Atoms; i++)
	{
		W[ind].rA[i].x = 2.0 * (	-(c2 + d2) * W[ind].rA0[i].x +
									(bc - ad) * W[ind].rA0[i].y +
									(bd + ac) * W[ind].rA0[i].z) + W[ind].rA0[i].x;

		W[ind].rA[i].y = 2.0 * ( 	(bc + ad) * W[ind].rA0[i].x -
									(b2 + d2) * W[ind].rA0[i].y +
									(cd - ab) * W[ind].rA0[i].z) + W[ind].rA0[i].y;

		W[ind].rA[i].z = 2.0 * ( 	(bd - ac) * W[ind].rA0[i].x +
									(cd + ab) * W[ind].rA0[i].y -
									(b2 + c2) * W[ind].rA0[i].z) + W[ind].rA0[i].z;
	}
}

// This one uses wrapping for each atom pair
double WaterWaterEnergy(int ind1, int ind2)
{
	Vector dS, rM12;
	double EvdW = 0.0, Eel = 0.0;
	double r_1;

	V_Sub(rM12, W[ind2].rM, W[ind1].rM);

	// Van der Waals interactions
	AtomDist(dS, W[ind2].rA[0] , W[ind1].rA[0], rM12);
	Wrap1D(dS);

	double rOO2 = V_LenSq(dS);
	double rOO_6 = 1.0 / (rOO2 * rOO2 * rOO2);
	double rOO_12 = rOO_6 * rOO_6;

	EvdW = 4.0 * (rOO_12 - rOO_6);

	// Coulomb interactions

	for (int i = 0; i < W[ind1].N_Atoms; i++)
	{
		for (int j = 0; j < W[ind2].N_Atoms; j++)
		{
			AtomDist(dS, W[ind2].rA[j] , W[ind1].rA[i], rM12);
			Wrap1D(dS);
			
			r_1 = V_LenInv(dS);

			Eel += W[ind1].qA[i] * W[ind2].qA[j] * r_1;
		}
	}

	return(EvdW + Eel);
}

Vector WaterWaterForce(int ind1, int ind2)
{
	// The force exerted on particle W[ind1] by particle W[ind2]

	Vector rM12, V_Wrap;
	Vector Force;
	Vector dS;

	double r_1, r_2, r_3, r_6, r_8, r_14;
	double FvdW, Fel;

	V_Sub(rM12, W[ind1].rM, W[ind2].rM);
	WrapVector1D(rM12, V_Wrap);
	V_AddTo(V_Wrap, rM12);

	// Van der Waals interactions

	V_Sub(dS, W[ind1].rA[0] , W[ind2].rA[0]);
	V_AddTo(dS, V_Wrap);

	r_2 = V_LenSqInv(dS);
	r_6 = r_2 * r_2 * r_2;
	r_8 = r_6 * r_2;
	r_14 = r_6 * r_8;

	FvdW = 24.0 * (2.0 * r_14 - r_8);

	V_Mul(Force, dS, FvdW);

	// Coulomb interactions

	for (int i = 0; i < W[ind1].N_Atoms; i++)
	{
		for (int j = 0; j <  W[ind2].N_Atoms; j++)
		{
			V_Sub(dS, W[ind1].rA[i] , W[ind2].rA[j]);
			V_AddTo(dS, V_Wrap);

			r_2 = V_LenSqInv(dS);
			r_1 = sqrt(r_2);
			r_3 = r_1 * r_2;

			Fel = W[ind1].qA[i] * W[ind2].qA[j] * r_3;

			V_AddToSc(Force, dS, Fel);
		}
	}

	return(Force);
}

void WaterWaterVirial(int ind1, int ind2, Vector &Vir)
{
	// The virial of the force exerted on particle W[ind1] by particle W[ind2]

	Vector rM12, V_Wrap;
	Vector Force;
	Vector dS;

	double r_1, r_2, r_3, r_6, r_8, r_14;
	double FvdW, Fel;

	V_Sub(rM12, W[ind1].rM, W[ind2].rM);
	WrapVector1D(rM12, V_Wrap);
	V_AddTo(V_Wrap, rM12);

	// Van der Waals interactions

	V_Sub(dS, W[ind1].rA[0] , W[ind2].rA[0]);
	V_AddTo(dS, V_Wrap);

	r_2 = V_LenSqInv(dS);
	r_6 = r_2 * r_2 * r_2;
	r_8 = r_6 * r_2;
	r_14 = r_6 * r_8;

	FvdW = 24.0 * (2.0 * r_14 - r_8);

	V_Mul(Force, dS, FvdW);

	// Coulomb interactions

	for (int i = 0; i < W[ind1].N_Atoms; i++)
	{
		for (int j = 0; j <  W[ind2].N_Atoms; j++)
		{
			V_Sub(dS, W[ind1].rA[i] , W[ind2].rA[j]);
			V_AddTo(dS, V_Wrap);

			r_2 = V_LenSqInv(dS);
			r_1 = sqrt(r_2);
			r_3 = r_1 * r_2;

			Fel = W[ind1].qA[i] * W[ind2].qA[j] * r_3;

			V_AddToSc(Force, dS, Fel);
		}
	}

	Vir.x = V_Wrap.x * Force.x;
	Vir.y = V_Wrap.y * Force.y;
	Vir.z = V_Wrap.z * Force.z;
}

