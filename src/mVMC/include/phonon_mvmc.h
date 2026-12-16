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
 * Electron-phonon coupling: global state and the interface used by
 * the sampler, the measurement and the input reader.
 * This header belongs to the single translation unit of vmcmain.c.
 *-------------------------------------------------------------*/
#ifndef _PHONON_MVMC_H
#define _PHONON_MVMC_H

#include <complex.h>
#include <stdio.h>
#include "mvmc_mpi.h"
#include "phonon.h"

/***** Electron-phonon coupling *****/
int NPhononMode = 0;    /* number of normal modes; 0: phonons are off */
int NPhononCoeff = 0;   /* number of Hermite coefficients (CoeffPh) */
int NElePhProj = 0;     /* number of electron-phonon correlation parameters */
int NElePhProjAux = 0;  /* number of auxiliary linear parameters */
int NPhononPara = 0;    /* NPhononCoeff + NElePhProj + NElePhProjAux, at the end of Para */
int NEPCoupling = 0;    /* number of density-displacement couplings */
int NXiNj = 0;          /* number of measured <x_r n_i> */
int NOffDiagEPCoupling = 0; /* number of hopping-displacement couplings */
int NPhononAnharmonic = 0; /* number of potential corrections */
int NPhononHistogram = 0; /* number of displacements with a requested distribution */
int NXiXj = 0;          /* number of measured <x_r x_r'> */
/* Width of the Gaussian proposal of a normal coordinate (ModPara keyword
 * DPhononSigma). The proposal is centred on the Gaussian part of the wave
 * function, whose |Psi|^2 has the width 1/sqrt(2); 1.5 is accepted about half
 * of the time and satisfies PhononSigmaMin() up to the Hermite order 23. */
double DPhononSigma = 1.5;
#define PHONON_SIGMA_MAX 1.0e150 /* the square of a proposed coordinate must stay finite */

PhononModel PhModel;
PhononState PhTmpState; /* state of the Markov chain */
PhononState PhCalState; /* state rebuilt for the stored sample being measured */
double *PhSampleQ = NULL; /* [NVMCSample][NPhononMode] normal coordinates of the samples */
double *PhBurnQ = NULL;   /* [NPhononMode] coordinates kept between two samplings */
int PhBurnFlag = 0;       /* 1: PhBurnQ holds coordinates */
double *PhProposalHerm = NULL; /* work space of a proposal */

int *XiNjIdx = NULL; /* [NXiNj][2] displacement, site */
int *XiXjIdx = NULL; /* [NXiXj][2] displacement, displacement */
int *PhHistIdx = NULL;     /* [NPhononHistogram][2] displacement, bins */
double *PhHistRange = NULL; /* [NPhononHistogram][2] lower, upper */
double *PhysPhX = NULL;  /* [NPhononMode] <x_r> */
double *PhysXiNj = NULL; /* [NXiNj] */
double *PhysXiXj = NULL; /* [NXiXj] */

/* Site potentials V_i of the sample whose Green functions are being
 * calculated. NULL: no electron-phonon factor in the Green functions. */
const double *PhGreenV = NULL;

/* 0: proposals, 1: accepted, 2: proposals onto a node, 3: non-finite proposals */
#define PH_COUNTER_SIZE 4
long long PhCounter[PH_COUNTER_SIZE] = {0, 0, 0, 0};

FILE *FilePhX = NULL;
FILE *FileXiNj = NULL;
FILE *FileXiXj = NULL;

/* phonon_readdef.c */
char *PhononReadDefCount(int iKWidx, FILE *fp);
int PhononFinishCounts(int nsite);
void PhononBcastCounts(MPI_Comm comm);
int PhononCheckSupported(int rank);
int PhononAllocDef(void);
int PhononReadDef(int iKWidx, FILE *fp, const char *defname, int *optFlag,
                  int *countIdx);
int PhononFinishDef(void);
int PhononBcastDef(MPI_Comm comm);
int PhononReadInput(int iKWidx, FILE *fp, const char *defname, int headerCount);

/* phonon_mvmc.c */
void PhononAllocRuntime(MPI_Comm comm);
void PhononFreeRuntime(void);
void PhononInitParameter(void);
void PhononSyncParameter(MPI_Comm comm);
void PhononCheckAcceptance(MPI_Comm comm, int rank);
void PhononCheckSRCut(int cutNum, int activeNum, int rank);
void PhononReportWarnings(int rank);
void PhononSamplerBegin(const int *eleNum, MPI_Comm comm);
void PhononSamplerSweep(const int *eleNum);
double PhononSamplerHopLogRatio(int from, int to);
void PhononSamplerHopCommit(int from, int to);
void PhononSamplerSave(int sample);
void PhononSamplerEnd(MPI_Comm comm);
void PhononSamplerToBurn(void);
void PhononCalBegin(int sample, const int *eleNum, MPI_Comm comm);
double PhononCalEnergy(const int *eleNum, MPI_Comm comm);
void PhononCalDerivatives(double complex *srOptO, const int *eleNum);
void PhononCalMeasure(double w, const int *eleNum, int sample, MPI_Comm comm);
void PhononMeasurementError(MPI_Comm comm, int sample, const char *quantity);
void PhononCheckMoments(MPI_Comm comm, int sample);
void PhononCalEnd(void);
void PhononClearPhys(void);
void PhononWeightAverage(MPI_Comm comm);
void PhononReduceCounter(MPI_Comm comm);
void PhononOutputData(void);
void PhononOutputOptData(FILE *fp, int n);
#ifdef MVMC_ENABLE_FAULT_INJECTION
void PhononDumpSROpt(int step, int rank);
void PhononBeginSampleDump(int parentRank);
void PhononDumpSample(int sample, const int *eleNum, double w, double energy);
#endif
void PhononInitFilePhysCal(int idx);
void PhononCloseFilePhysCal(void);

#endif /* _PHONON_MVMC_H */
