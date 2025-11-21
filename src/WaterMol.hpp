/*
 * WaterMol.hpp
 *
 *  Created on: Dec 23, 2011
 *      Author: Mohsen Sadeghi
 */

#ifndef WaterMol_HPP_
#define WaterMol_HPP_

#include "VecQuatMath.hpp"
#include "WaterConstants.hpp"

#define AtomDist(dS, rA2, rA1, rM12) {			\
		(dS).x = (rA2).x - (rA1).x + rM12.x; 	\
		(dS).y = (rA2).y - (rA1).y + rM12.y; 	\
		(dS).z = (rA2).z - (rA1).z + rM12.z; 	\
	}

typedef struct
{
	Vector Force, Moment;

	/// Global molecule coordinates

	// Position vector of the molecule and its time derivatives
	Vector rM, rM_dot, rM_2dot, rM_2dot_c, rM_3dot, rM_4dot;

	// Quaternion of molecule orientation and its time derivatives
	Quaternion qM, qM_dot, qM_dot_c, qM_2dot, qM_3dot, qM_4dot;

	// Angular velocity of the molecule in body coordinates (w_b)
	// and its time derivatives

	Vector wM, wM_dot, wM_dot_c, wM_2dot, wM_3dot, wM_4dot;

	/// Local atomic coordinates

	// Number of atoms in the water molecule (double or virtual
	int N_Atoms;

	Vector *rA;		// Coordinates of the atoms
	Vector *rA0;	// Initial coordinates of the atoms
	double *qA;		// Electrical charge of the atoms

}	WaterMolecule;

extern int N_WaterMolecules;
extern WaterMolecule *W;

extern Vector *BuffrA, BuffrM;
extern Quaternion BuffqM;

void BuildWaterMolecules(int Num, int WtModel);
void DestroyWaterMolecules();

void WaterMolInit(int ind);
void WaterMolDestroy(int ind);

void WaterMolPush(int ind);
void WaterMolPop(int ind);

void WaterMolSetPosition(int ind, Vector &Position);
void WaterMolSetOrientation(int ind, Quaternion &Orientation);

void WaterMolMove(int ind, Vector &dV);
void WaterMolRotate(int ind, Quaternion &dQ);

void WaterMolCoord(int ind, int atom_ind, Vector &rA_L, Vector &rA_G);
void WaterMolCoord(int ind, int atom_ind, Vector &rA_G);

void WaterMolUpdateLinAccel(int ind);
void WaterMolUpdateRotAccel(int ind);
void WaterMolUpdateQuat(int ind);

void WaterMolUpdateOrientation(int ind);

double WaterWaterEnergy(int ind1, int ind2);
Vector WaterWaterForce(int ind1, int ind2);
void WaterWaterVirial(int ind1, int ind2, Vector &Vir);

#endif
