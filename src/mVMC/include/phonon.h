/*
mVMC - A numerical solver package for a wide range of quantum lattice models based on many-variable Variational Monte Carlo method
Copyright (C) 2016 The University of Tokyo, All rights reserved.

This program is developed based on the mVMC-mini program
(https://github.com/fiber-miniapp/mVMC-mini)
which follows "The BSD 3-Clause License".

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program. If not, see http://www.gnu.org/licenses/.
*/
/*-------------------------------------------------------------
 * Variational Monte Carlo
 * Holstein and SSH electron-phonon couplings
 *-------------------------------------------------------------
 * Wave function
 *   Psi(nu, q) = Psi_el(nu) prod_k phi_k(q_k)
 *                exp[ sum_{i r} alpha_{i r} n_i x_r + sum_r beta_r x_r ]
 *   phi_k(q)   = exp(-q^2/2) P_k(q),  P_k(q) = sum_{n=0}^{nMax[k]} c_{k n} Ht_n(q)
 *   Ht_n       = H_n / sqrt(2^n n!)   (physicists' Hermite polynomials)
 *   x_r        = sum_k T[k][r] q_k
 * Hamiltonian (the zero-point energy sum_k omega_k/2 is not included)
 *   H_ph+ep = sum_k omega_k/2 (-d^2/dq_k^2 + q_k^2 - 1)
 *             + sum_{r i} g_{r i} x_r n_i - sum_r s_r x_r
 *             + sum_r (deltaA_r x_r^2 + b_r x_r^4) + H_SSH
 *
 * H_SSH sums h*x*(c_i^+ c_j + c_j^+ c_i) over the specified rows.
 * calham_real.c evaluates it with the electron Green functions.
 *
 * The functions declared here do not use the global variables of mVMC.
 * phonon_mvmc.c connects them to the sampler and to the measurement.
 *-------------------------------------------------------------*/
#ifndef _PHONON_H
#define _PHONON_H

typedef struct PhononAnharmonicTerm {
  int disp;
  double deltaA, b;
} PhononAnharmonicTerm;

typedef struct PhononBond {
  int i, j, spin, disp;
  double h;
} PhononBond;

typedef struct PhononModel {
  int nSite;     /* number of electron sites */
  int nMode;     /* number of normal modes k = number of displacements r */
  int nCoeff;    /* sum_k (nMax[k]+1) */
  int nAlpha;    /* number of electron-phonon correlation parameters */
  int nBeta;     /* number of auxiliary (electron independent) parameters */
  int nCoupling; /* number of rows of the density-displacement coupling */

  int nBond;
  PhononBond *bond; /* [nBond] one row for both directions, in input order */
  int nAnharmonic;
  PhononAnharmonicTerm *anharmonic; /* [nAnharmonic] in input order */

  /* definitions */
  double *omega;       /* [nMode] frequency of mode k (> 0) */
  double *ft;          /* [nMode*nMode] ft[k*nMode+r] = T[k][r] */
  int *nMax;           /* [nMode] highest Hermite order of mode k */
  int *coeffOffset;    /* [nMode+1] coefficients of mode k start here */
  int *couplingDisp;   /* [nCoupling] r */
  int *couplingSite;   /* [nCoupling] i */
  double *couplingVal; /* [nCoupling] g_{r i} */
  double *shift;       /* [nMode] s_r */
  int *alphaIdx;       /* [nSite*nMode] parameter of (i, r) at i*nMode+r, or -1 */
  int *betaIdx;        /* [nMode] parameter of r, or -1 */

  /* variational parameters */
  double *coeff;       /* [nCoeff] c_{k n} at coeffOffset[k]+n */
  double *alpha;       /* [nAlpha] */
  double *beta;        /* [nBeta] */

  /* tables made from the parameters by PhononModelRefresh() */
  double *alphaMode;   /* [nSite*nMode] sum_r T[k][r] alpha_{i r} at i*nMode+k */
  double *betaMode;    /* [nMode] sum_r T[k][r] beta_r */
} PhononModel;

/* State of the phonon coordinates for one electron configuration.
 * q is the primary quantity; the others are rebuilt from q, the electron
 * densities and the model. */
typedef struct PhononState {
  double *q;    /* [nMode] normal coordinate */
  double *x;    /* [nMode] displacement */
  double *poly; /* [nMode] P_k(q_k) */
  double *herm; /* [nCoeff] Ht_n(q_k) at coeffOffset[k]+n */
  double *a;    /* [nMode] A_k = sum_i n_i alphaMode[i][k] + betaMode[k] */
  double *v;    /* [nSite] V_i = sum_r alpha_{i r} x_r */
} PhononState;

/* Largest |z| of the standard normal deviate used for the proposals. The
 * Box-Muller transform takes a uniform number with 32 bits, whose smallest
 * value is 2^-32, so |z| <= sqrt(-2 log 2^-32) = sqrt(64 log 2). A proposal
 * of width sigma reaches the coordinates within PHONON_PROPOSAL_REACH*sigma
 * of its centre and no others. */
#define PHONON_PROPOSAL_REACH 6.6604368892615815

/* status of a proposed phonon coordinate */
enum {
  PHONON_PROPOSAL_OK = 0,
  PHONON_PROPOSAL_NODE = 1,     /* the wave function vanishes at the new coordinate */
  PHONON_PROPOSAL_NONFINITE = 2 /* the new coordinate or the ratio is not finite */
};

/* phonon.c */
int PhononModelAlloc(PhononModel *m, int nSite, int nMode, const int *nMax,
                     int nAlpha, int nBeta, int nCoupling);
int PhononAllocAnharmonic(PhononModel *m, int count);
int PhononBondLimit(int nSite, int nMode);
int PhononAllocBonds(PhononModel *m, int count);
void PhononModelFree(PhononModel *m);
int PhononStateAlloc(const PhononModel *m, PhononState *s);
void PhononStateFree(PhononState *s);
void PhononHermite(double q, int nMax, double *herm);
double PhononPoly(const double *coeff, const double *herm, int nMax);
void PhononPolyDerivatives(const double *coeff, const double *herm, int nMax,
                           double *d1, double *d2);

/* phonon_projection.c */
void PhononModelRefresh(PhononModel *m);
void PhononStateRefreshCoordinates(const PhononModel *m, PhononState *s);
void PhononStateRebuild(const PhononModel *m, const int *eleNum, PhononState *s);
double PhononEleHopLogRatio(const PhononState *s, int from, int to);
void PhononEleHopCommit(const PhononModel *m, PhononState *s, int from, int to);
double PhononLogWave(const PhononModel *m, const PhononState *s, int *sign);
void PhononDerivatives(const PhononModel *m, const int *eleNum,
                       const PhononState *s, double *o);

/* phonon_update.c */
int PhononProposeMode(const PhononModel *m, const PhononState *s, int k,
                      double qNew, double sigma, double *logRatio,
                      double *polyNew, double *hermNew);
void PhononAcceptMode(const PhononModel *m, PhononState *s, int k, double qNew,
                      double polyNew, const double *hermNew);
int PhononStateIsValid(const PhononModel *m, const PhononState *s);
double PhononSigmaMinForOrder(int nMaxAll);
double PhononSigmaMin(const PhononModel *m);

/* phonon_calham.c */
double PhononLocalEnergy(const PhononModel *m, const int *eleNum,
                         const PhononState *s, double *parts);

/* phonon_calgrn.c */
#define PHONON_HISTOGRAM_MAX 1048576 /* cells including both tails, all rows */
typedef struct PhononHistogram {
  int length;
  int *offset;
  double *edge; /* B+1 edges per row, padded to the B+2 weight stride */
  double *sum, *reduced;
} PhononHistogram;

int PhononHistogramSize(int length, int bins);
int PhononHistogramEdges(int bins, double lo, double hi, double *edge);
int PhononHistogramAlloc(PhononHistogram *h, int rows, const int *idx, const double *range);
void PhononHistogramFree(PhononHistogram *h);
int PhononHistogramAdd(int bins, const double *edge, double x, double w, double *sum);

void PhononMeasure(const PhononModel *m, const int *eleNum,
                   const PhononState *s, double w, double *sumX,
                   int nXN, const int *xnIdx, double *sumXN,
                   int nXX, const int *xxIdx, double *sumXX);

#endif /* _PHONON_H */
