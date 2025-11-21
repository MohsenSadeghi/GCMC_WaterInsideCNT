/*
 * VecQuatMath.cpp
 *
 *  Created on: Dec 23, 2011
 *      Author: Mohsen Sadeghi
 */

#include "VecQuatMath.hpp"

#define _USE_MATH_DEFINES

#include <math.h>

using namespace std;

const double pi = M_PI; // Pi number

const double Gear_4_1_c0 = 3.0 / 8.0;
const double Gear_4_1_c1 = 1.0;        //4th order Gear predictor-corrector coefficients
const double Gear_4_1_c2 = 3.0 / 4.0;  //for a 1st order equation
const double Gear_4_1_c3 = 1.0 / 6.0;

const double Gear_4_2_c0 = 1.0 / 6.0;
const double Gear_4_2_c1 = 5.0 / 6.0;  //4th order Gear predictor-corrector coefficients
const double Gear_4_2_c2 = 1.0;        //for a 2nd order equation
const double Gear_4_2_c3 = 1.0 / 3.0;

const double Gear_5_1_c0 = 251.0 / 720.0;
const double Gear_5_1_c1 = 1.0;        	//5th order Gear predictor-corrector coefficients
const double Gear_5_1_c2 = 11.0 / 12.0;	//for a 1st order equation
const double Gear_5_1_c3 = 1.0 / 3.0;
const double Gear_5_1_c4 = 1.0 / 24.0;

const double Gear_5_2_c0 = 19.0 / 120.0;
const double Gear_5_2_c1 = 3.0 / 4.0;  	//5th order Gear predictor-corrector coefficients
const double Gear_5_2_c2 = 1.0;        	//for a 2nd order equation
const double Gear_5_2_c3 = 1.0 / 2.0;
const double Gear_5_2_c4 = 1.0 / 12.0;

double BLen, HBLen;
int Wrap_Status;	//1 : 1D wrapping
                	//3 : 3D wrapping

void SetWrapping(double L)
{
	BLen = L;
	HBLen = 0.5 * L;
}

void WrapVector1D(Vector &rMij, Vector &V_Wrap)
{
	V_Zero(V_Wrap);

	if (rMij.x > HBLen) {
		V_Wrap.x = -BLen;
	} else if (rMij.x < -HBLen) {
		V_Wrap.x = BLen;
	}
}

void WrapVector3D(Vector &rMij, Vector &V_Wrap)
{
	V_Zero(V_Wrap);

	if (rMij.x > HBLen) {
		V_Wrap.x = -BLen;
	} else if (rMij.x < -HBLen) {
		V_Wrap.x = BLen;
	}

	if (rMij.y > HBLen) {
		V_Wrap.y = -BLen;
	} else if (rMij.y < -HBLen) {
		V_Wrap.y = BLen;
	}

	if (rMij.z > HBLen) {
		V_Wrap.z = -BLen;
	} else if (rMij.z < -HBLen) {
		V_Wrap.z = BLen;
	}
}

Vector Rotate_Body2Space(Vector &V, Quaternion &Q)
{

	Vector W;

	double ab = Q.a * Q.b;
	double ac = Q.a * Q.c;
	double ad = Q.a * Q.d;
	double b2 = Q.b * Q.b;
	double bc = Q.b * Q.c;
	double bd = Q.b * Q.d;
	double c2 = Q.c * Q.c;
	double cd = Q.c * Q.d;
	double d2 = Q.d * Q.d;

	W.x = 2.0 * (-(c2 + d2) * V.x + (bc - ad) * V.y + (bd + ac) * V.z) + V.x;
	W.y = 2.0 * ( (bc + ad) * V.x - (b2 + d2) * V.y + (cd - ab) * V.z) + V.y;
	W.z = 2.0 * ( (bd - ac) * V.x + (cd + ab) * V.y - (b2 + c2) * V.z) + V.z;

	return(W);
}

Vector Rotate_Space2Body(Vector &V, Quaternion &Q)
{

	Vector W;

	double ab = Q.a * Q.b;
	double ac = Q.a * Q.c;
	double ad = Q.a * Q.d;
	double b2 = Q.b * Q.b;
	double bc = Q.b * Q.c;
	double bd = Q.b * Q.d;
	double c2 = Q.c * Q.c;
	double cd = Q.c * Q.d;
	double d2 = Q.d * Q.d;

	W.x = 2.0 * (-(c2 + d2) * V.x + (bc + ad) * V.y + (bd - ac) * V.z) + V.x;
	W.y = 2.0 * ( (bc - ad) * V.x - (b2 + d2) * V.y + (cd + ab) * V.z) + V.y;
	W.z = 2.0 * ( (bd + ac) * V.x + (cd - ab) * V.y - (b2 + c2) * V.z) + V.z;

	return(W);

}

// Quaternion algebra

Quaternion GenRandQuaternion() {

	double z0, z1, z2, z3, zs, zl;
	Quaternion Q;

	zs = 2.0;

	while (zs > 1.0) {
		z0 = 2.0 * Rand - 1.0;
		z1 = 2.0 * Rand - 1.0;
		z2 = 2.0 * Rand - 1.0;
		z3 = 2.0 * Rand - 1.0;

		zs = z0 * z0 + z1 * z1 + z2 * z2 + z3 * z3;
	}

	zl = sqrt(zs);

	Q.a = z0 / zl;
	Q.b = z1 / zl;
	Q.c = z2 / zl;
	Q.d = z3 / zl;

	return(Q);

}

void Q_Normalize(Quaternion &Q) {

	double Len_1 = 1.0 / Q_Len(Q);

	Q_Scale(Q, Len_1);

}
