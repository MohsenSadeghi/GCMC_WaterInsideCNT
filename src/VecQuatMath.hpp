/*
 * VecQuatMath.hpp
 *
 *  Created on: Dec 23, 2011
 *      Author: Mohsen
 */

#ifndef VecQuadMath_HPP_
#define VecQuadMath_HPP_

#include "math.h"
#include <cstdlib>

extern const double pi; // Pi number

//4th order Gear predictor-corrector coefficients

extern const double Gear_4_1_c0, Gear_4_1_c1, Gear_4_1_c2, Gear_4_1_c3;
extern const double Gear_4_2_c0, Gear_4_2_c1, Gear_4_2_c2, Gear_4_2_c3;

//5th order Gear predictor-corrector coefficients

extern const double Gear_5_1_c0, Gear_5_1_c1, Gear_5_1_c2, Gear_5_1_c3, Gear_5_1_c4;
extern const double Gear_5_2_c0, Gear_5_2_c1, Gear_5_2_c2, Gear_5_2_c3, Gear_5_2_c4;

extern double BLen, HBLen;

typedef struct
{
	double x, y, z;
}	Vector;

typedef struct
{
	double a, b, c, d;
}	Quaternion;

#define Rand ((double)rand() / (double)RAND_MAX)
#define Random(N) (rand() % N)

// Vector algebra

#define V_Zero(V) {						\
		(V).x = 0.0;	  				\
		(V).y = 0.0;	 				\
		(V).z = 0.0;                    \
	}

#define V_Set(V, x0, y0, z0) {			\
		(V).x = x0;					  	\
		(V).y = y0;					  	\
		(V).z = z0;                     \
	}

#define V_LenSq(V)	((V).x * (V).x + (V).y * (V).y + (V).z * (V).z)

#define V_LenSqInv(V)	(1.0 / V_LenSq(V))

#define V_Len(V)	sqrt((V).x * (V).x + (V).y * (V).y + (V).z * (V).z)

#define V_LenInv(V)	(1.0 / V_Len(V))

#define V_Dot(V1, V2)	((V1).x * (V2).x + (V1).y * (V2).y + (V1).z * (V2).z)

#define V_Add(V, V1, V2) { 		 		\
		(V).x = (V1).x + (V2).x;   		\
		(V).y = (V1).y + (V2).y;   		\
		(V).z = (V1).z + (V2).z;        \
	}

#define V_AddTo(V, V1) {  		 		\
		(V).x += (V1).x; 	  	 		\
		(V).y += (V1).y;	 	 		\
		(V).z += (V1).z;          	    \
	}

#define V_AddTo2(V, V1, V2) { 			\
		(V).x += ((V1).x + (V2).x);  	\
		(V).y += ((V1).y + (V2).y);  	\
		(V).z += ((V1).z + (V2).z);     \
	}

#define V_AddTo3(V, V1, V2, V3) {  	   				\
		(V).x += ((V1).x + (V2).x + (V3).x);		\
		(V).y += ((V1).y + (V2).y + (V3).y);		\
		(V).z += ((V1).z + (V2).z + (V3).z);        \
	}

#define V_AddToSc(V, V1, s) {			\
		(V).x += ((s) * (V1).x);   		\
		(V).y += ((s) * (V1).y);   		\
		(V).z += ((s) * (V1).z);   		\
	}

#define V_AddToSc2(V, V1, V2, s1, s2) { 				\
		(V).x += ((s1) * (V1).x + (s2) * (V2).x); 		\
		(V).y += ((s1) * (V1).y + (s2) * (V2).y); 	 	\
		(V).z += ((s1) * (V1).z + (s2) * (V2).z);		\
	}

#define V_AddToSc3(V, V1, V2, V3, s1, s2, s3) { 						\
		(V).x += ((s1) * (V1).x + (s2) * (V2).x + (s3) * (V3).x); 		\
		(V).y += ((s1) * (V1).y + (s2) * (V2).y + (s3) * (V3).y); 	 	\
		(V).z += ((s1) * (V1).z + (s2) * (V2).z + (s3) * (V3).z);		\
	}

#define V_AddToSc4(V, V1, V2, V3, V4, s1, s2, s3, s4) { 								\
		(V).x += ((s1) * (V1).x + (s2) * (V2).x + (s3) * (V3).x + (s4) * (V4).x); 		\
		(V).y += ((s1) * (V1).y + (s2) * (V2).y + (s3) * (V3).y + (s4) * (V4).y); 	 	\
		(V).z += ((s1) * (V1).z + (s2) * (V2).z + (s3) * (V3).z + (s4) * (V4).z);		\
	}

#define V_Sub(V, V1, V2) { 		 		\
		(V).x = (V1).x - (V2).x;   		\
		(V).y = (V1).y - (V2).y;   		\
		(V).z = (V1).z - (V2).z;        \
	}

#define V_SubFrom(V, V1) {				\
		(V).x -= (V1).x; 				\
		(V).y -= (V1).y; 				\
		(V).z -= (V1).z;				\
	}

#define V_Mul(V, V1, s) {				\
		(V).x = (V1).x * (s);	   	  	\
		(V).y = (V1).y * (s);	   	  	\
		(V).z = (V1).z * (s);	  		\
	}

#define V_Scale(V, s) {					\
		(V).x *= (s);    				\
		(V).y *= (s);   				\
		(V).z *= (s);                   \
	}

#define V_Neg(V) {						\
		(V).x = -(V).x;    				\
		(V).y = -(V).y;    				\
		(V).z = -(V).z;                 \
	}

#define V_AddToCross(V, V1, V2) { 						\
		(V).x += ((V1).y * (V2).z - (V1).z * (V2).y);	\
		(V).y += ((V1).z * (V2).x - (V1).x * (V2).z);	\
		(V).z += ((V1).x * (V2).y - (V1).y * (V2).x);   \
	}

#define V_Sub_MinImage(V, V1, V2) {						\
														\
		(V).x = (V1).x - (V2).x;                        \
		(V).y = (V1).y - (V2).y;                        \
		(V).z = (V1).z - (V2).z;                        \
														\
		if ((V).x > (HBLen)) {                          \
			(V).x  -= (BLen);                           \
		} else if ((V).x < -(HBLen)) {                  \
			(V).x  += (BLen);                           \
		}                                               \
														\
		if (Wrap_Status == 3) {							\
			if ((V).y > (HBLen)) {                      \
				(V).y  -= (BLen);                       \
			} else if ((V).y < -(HBLen)) {              \
				(V).y  += (BLen);                       \
			}                                           \
														\
			if ((V).z > (HBLen)) {                      \
				(V).z  -= (BLen);                       \
			} else if ((V).z < -(HBLen)) {              \
				(V).z  += (BLen);                       \
			}                                           \
		}                                               \
	}

#define V_Cross(V, V1, V2) {							\
														\
		V.x = V1.y * V2.z - V1.z * V2.y;                \
		V.y = V1.z * V2.x - V1.x * V2.z;                \
		V.z = V1.x * V2.y - V1.y * V2.x;                \
	}

void SetWrapping(double L);

void WrapVector1D(Vector &rMij, Vector &V_Wrap);
void WrapVector3D(Vector &rMij, Vector &V_Wrap);

#define Wrap1D(V) {					\
	if ((V).x > HBLen) {			\
		(V).x -= BLen;				\
	} else if ((V).x < -HBLen) {	\
		(V).x += BLen;				\
	}								\
}

#define Wrap3D(V) {					\
	if ((V).x > HBLen) {			\
		(V).x -= BLen;				\
	} else if ((V).x < -HBLen) {	\
		(V).x += BLen;				\
	}								\
	if ((V).y > HBLen) {			\
		(V).y -= BLen;				\
	} else if ((V).y < -HBLen) {	\
		(V).y += BLen;				\
	}								\
	if ((V).z > HBLen) {			\
		(V).z -= BLen;				\
	} else if ((V).z < -HBLen) {	\
		(V).z += BLen;				\
	}								\
}

Vector Rotate_Body2Space(Vector &V, Quaternion &Q);

Vector Rotate_Space2Body(Vector &V, Quaternion &Q);

// Quaternion algebra

Quaternion GenRandQuaternion();

#define Q_Zero(Q)						\
	(Q).a = 0.0,				  		\
	(Q).b = 0.0,				 		\
	(Q).c = 0.0,						\
	(Q).d = 0.0

#define Q_Set(Q, a0, b0, c0, d0)   		\
	(Q).a = a0,							\
	(Q).b = b0,							\
	(Q).c = c0,							\
	(Q).d = d0

#define Q_Scale(Q, s)			   		\
	(Q).a *= s,							\
	(Q).b *= s,							\
	(Q).c *= s,							\
	(Q).d *= s

#define Q_LenSq(Q)							   							\
	 ((Q).a * (Q).a + (Q).b * (Q).b + (Q).c * (Q).c + (Q).d * (Q).d)

#define Q_Len(Q) sqrt(Q_LenSq(Q))

#define Q_Add(Q, Q1, Q2) {			   		\
		(Q).a = (Q1).a + (Q2).a;	 		\
		(Q).b = (Q1).b + (Q2).b;	 		\
		(Q).c = (Q1).c + (Q2).c;	 		\
		(Q).d = (Q1).d + (Q2).d;	 		\
	}

#define Q_AddTo(Q, Q1) { 			   		\
		(Q).a += (Q1).a; 					\
		(Q).b += (Q1).b; 					\
		(Q).c += (Q1).c; 					\
		(Q).d += (Q1).d;					\
	}

#define Q_AddToSc(Q, Q1, s)	{	  	\
		(Q).a += ((s) * (Q1).a);   	\
		(Q).b += ((s) * (Q1).b);  	\
		(Q).c += ((s) * (Q1).c);  	\
		(Q).d += ((s) * (Q1).d);  	\
	}

#define Q_AddTo2(Q, Q1, Q2) {			\
		(Q).a += ((Q1).a + (Q2).a);    	\
		(Q).b += ((Q1).b + (Q2).b);    	\
		(Q).c += ((Q1).c + (Q2).c);    	\
		(Q).d += ((Q1).d + (Q2).d);		\
	}

#define Q_AddToSc2(Q, Q1, Q2, s1, s2) {  			\
	(Q).a += ((s1) * (Q1).a + (s2) * (Q2).a);	 	\
	(Q).b += ((s1) * (Q1).b + (s2) * (Q2).b);		\
	(Q).c += ((s1) * (Q1).c + (s2) * (Q2).c);		\
	(Q).d += ((s1) * (Q1).d + (s2) * (Q2).d);		\
	}

#define Q_AddTo3(Q, Q1, Q2, Q3) {		   			\
		(Q).a += ((Q1).a + (Q2).a + (Q3).a);		\
		(Q).b += ((Q1).b + (Q2).b + (Q3).b);		\
		(Q).c += ((Q1).c + (Q2).c + (Q3).c);		\
		(Q).d += ((Q1).d + (Q2).d + (Q3).d);		\
	}

#define Q_AddToSc3(Q, Q1, Q2, Q3, s1, s2, s3) {		  			 		\
		(Q).a += ((s1) * (Q1).a + (s2) * (Q2).a + (s3) * (Q3).a); 		\
		(Q).b += ((s1) * (Q1).b + (s2) * (Q2).b + (s3) * (Q3).b); 		\
		(Q).c += ((s1) * (Q1).c + (s2) * (Q2).c + (s3) * (Q3).c); 		\
		(Q).d += ((s1) * (Q1).d + (s2) * (Q2).d + (s3) * (Q3).d);		\
	}

#define Q_AddToSc4(Q, Q1, Q2, Q3, Q4, s1, s2, s3, s4) {		 					  	\
		(Q).a += ((s1) * (Q1).a + (s2) * (Q2).a + (s3) * (Q3).a + (s4) * (Q4).a); 	\
		(Q).b += ((s1) * (Q1).b + (s2) * (Q2).b + (s3) * (Q3).b + (s4) * (Q4).b); 	\
		(Q).c += ((s1) * (Q1).c + (s2) * (Q2).c + (s3) * (Q3).c + (s4) * (Q4).c); 	\
		(Q).d += ((s1) * (Q1).d + (s2) * (Q2).d + (s3) * (Q3).d + (s4) * (Q4).d);	\
	}

#define Q_Sub(Q, Q1, Q2) {			   		\
		(Q).a = (Q1).a - (Q2).a;			\
		(Q).b = (Q1).b - (Q2).b;			\
		(Q).c = (Q1).c - (Q2).c;			\
		(Q).d = (Q1).d - (Q2).d;			\
	}

void Q_Normalize(Quaternion &Q);

#endif
