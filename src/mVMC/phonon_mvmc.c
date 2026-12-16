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
 * Electron-phonon coupling: connection of phonon*.c to the sampler,
 * the measurement, the variational parameters and the output.
 *-------------------------------------------------------------
 * Variational parameters: the phonon parameters are the last NPhononPara
 * entries of Para, in the order CoeffPh [NPhononCoeff], ElePhProj
 * [NElePhProj], ElePhProjAux [NElePhProjAux]. They are real.
 *
 * Stored samples keep the normal coordinates q only. Everything else is
 * rebuilt from q, the electron configuration and the current parameters.
 *-------------------------------------------------------------*/
#ifndef _SRC_PHONON_MVMC
#define _SRC_PHONON_MVMC

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "global.h"
#include "phonon_mvmc.h"

static PhononHistogram PhHist;
static FILE *FilePhHist = NULL, *FilePhHistTail = NULL;
static double *PhDerivWork = NULL; /* [NPhononPara] */
static double *PhChainWork = NULL; /* [2*NPhononMode] */

static void PhononAbort(MPI_Comm comm, const char *message) {
  fprintf(stderr, "Error: electron-phonon coupling: %s\n", message);
  fflush(stderr);
  MPI_Abort(comm, EXIT_FAILURE);
}

/*-----------------------------------------------------------------
 * memory
 *-----------------------------------------------------------------*/
void PhononAllocRuntime(MPI_Comm comm) {
  int k, nMaxAll = 1;

  if (NPhononMode == 0) return;
  for (k = 0; k < NPhononMode; k++) {
    if (PhModel.nMax[k] > nMaxAll) nMaxAll = PhModel.nMax[k];
  }
  PhSampleQ = (double *)calloc((size_t)NVMCSample * (size_t)NPhononMode, sizeof(double));
  PhBurnQ = (double *)calloc((size_t)NPhononMode, sizeof(double));
  PhProposalHerm = (double *)calloc((size_t)nMaxAll + 1, sizeof(double));
  PhDerivWork = (double *)calloc((size_t)NPhononPara, sizeof(double));
  PhChainWork = (double *)calloc(2 * (size_t)NPhononMode, sizeof(double));
  PhysPhX = (double *)calloc((size_t)NPhononMode, sizeof(double));
  PhysXiNj = (double *)calloc((size_t)(NXiNj > 0 ? NXiNj : 1), sizeof(double));
  PhysXiXj = (double *)calloc((size_t)(NXiXj > 0 ? NXiXj : 1), sizeof(double));
  if (PhononStateAlloc(&PhModel, &PhTmpState) != 0 ||
      PhononStateAlloc(&PhModel, &PhCalState) != 0 || PhSampleQ == NULL ||
      PhBurnQ == NULL || PhProposalHerm == NULL || PhDerivWork == NULL ||
      PhChainWork == NULL ||
      PhysPhX == NULL || PhysXiNj == NULL || PhysXiXj == NULL) {
    PhononAbort(comm, "memory allocation failed.");
  }
  if (NVMCCalMode == 1 && NPhononHistogram > 0 &&
      PhononHistogramAlloc(&PhHist, NPhononHistogram, PhHistIdx, PhHistRange) != 0)
    PhononAbort(comm, "cannot initialize PhononHistogram.");
  PhBurnFlag = 0;
}

void PhononFreeRuntime(void) {
  if (NPhononMode == 0) return;
  PhononStateFree(&PhTmpState);
  PhononStateFree(&PhCalState);
  free(PhSampleQ); PhSampleQ = NULL;
  free(PhBurnQ); PhBurnQ = NULL;
  free(PhProposalHerm); PhProposalHerm = NULL;
  free(PhDerivWork); PhDerivWork = NULL;
  free(PhChainWork); PhChainWork = NULL;
  free(PhysPhX); PhysPhX = NULL;
  free(PhysXiNj); PhysXiNj = NULL;
  free(PhysXiXj); PhysXiXj = NULL;
  free(XiNjIdx); XiNjIdx = NULL;
  free(XiXjIdx); XiXjIdx = NULL;
  PhononHistogramFree(&PhHist);
  free(PhHistIdx); PhHistIdx = NULL;
  free(PhHistRange); PhHistRange = NULL;
  NPhononHistogram = 0;
  PhononModelFree(&PhModel);
  PhGreenV = NULL;
}

/*-----------------------------------------------------------------
 * variational parameters
 *-----------------------------------------------------------------*/
/* Initial values: the Gaussian ground state of every mode (c_0 = 1) and no
 * electron-phonon correlation. No random number is used. */
void PhononInitParameter(void) {
  double complex *para;
  int i, k;

  if (NPhononMode == 0) return;
  para = Para + (NPara - NPhononPara);
  for (i = 0; i < NPhononPara; i++) para[i] = 0.0;
  for (k = 0; k < NPhononMode; k++) para[PhModel.coeffOffset[k]] = 1.0;
}

/* Copy the phonon parameters from Para to the model and rebuild its
 * tables. Called on every rank after Para has been synchronized. */
void PhononSyncParameter(MPI_Comm comm) {
  const double complex *para;
  char message[256];
  int i, k, n, nonzero;

  if (NPhononMode == 0) return;
  para = Para + (NPara - NPhononPara);
  for (i = 0; i < NPhononPara; i++) {
    if (!isfinite(creal(para[i])) || cimag(para[i]) != 0.0) {
      snprintf(message, sizeof(message),
               "phonon parameter %d is not a finite real number (% .6e, % .6e).",
               i, creal(para[i]), cimag(para[i]));
      PhononAbort(comm, message);
    }
  }
  for (i = 0; i < NPhononCoeff; i++) PhModel.coeff[i] = creal(para[i]);
  for (i = 0; i < NElePhProj; i++) PhModel.alpha[i] = creal(para[NPhononCoeff + i]);
  for (i = 0; i < NElePhProjAux; i++) {
    PhModel.beta[i] = creal(para[NPhononCoeff + NElePhProj + i]);
  }
  for (k = 0; k < NPhononMode; k++) {
    nonzero = 0;
    for (n = 0; n <= PhModel.nMax[k]; n++) {
      if (PhModel.coeff[PhModel.coeffOffset[k] + n] != 0.0) nonzero = 1;
    }
    if (!nonzero) {
      snprintf(message, sizeof(message),
               "all Hermite coefficients of mode %d are zero.", k);
      PhononAbort(comm, message);
    }
  }
  PhononModelRefresh(&PhModel);
}

/*-----------------------------------------------------------------
 * sampling
 *-----------------------------------------------------------------*/
/* standard normal deviate (Box-Muller); 1-u keeps the logarithm finite */
static double PhononGaussian(void) {
  const double u1 = 1.0 - genrand_real2();
  const double u2 = genrand_real2();
  return sqrt(-2.0 * log(u1)) * sin(2.0 * M_PI * u2);
}

/* Prepare the phonon coordinates of the Markov chain: continue from the
 * coordinates kept at the end of the previous sampling when the electron
 * configuration is continued as well, otherwise start from q = 0.
 * A coordinate on a node of the wave function is drawn again. */
void PhononSamplerBegin(const int *eleNum, MPI_Comm comm) {
  char message[256];
  int k, tries, redrawn = 0;

  if (NPhononMode == 0) return;
  for (k = 0; k < PH_COUNTER_SIZE; k++) PhCounter[k] = 0;
  if (BurnFlag != 0 && PhBurnFlag != 0) {
    for (k = 0; k < NPhononMode; k++) PhTmpState.q[k] = PhBurnQ[k];
  } else {
    for (k = 0; k < NPhononMode; k++) PhTmpState.q[k] = 0.0;
  }
  PhononStateRebuild(&PhModel, eleNum, &PhTmpState);
  for (k = 0; k < NPhononMode; k++) {
    tries = 0;
    while (!isfinite(PhTmpState.q[k]) || !isfinite(PhTmpState.poly[k]) ||
           PhTmpState.poly[k] == 0.0) {
      if (++tries > 100) {
        snprintf(message, sizeof(message),
                 "no coordinate with a finite nonzero wave function was "
                 "found for mode %d.", k);
        PhononAbort(comm, message);
      }
      PhTmpState.q[k] = PhononGaussian();
      PhononHermite(PhTmpState.q[k], PhModel.nMax[k],
                    PhTmpState.herm + PhModel.coeffOffset[k]);
      PhTmpState.poly[k] = PhononPoly(PhModel.coeff + PhModel.coeffOffset[k],
                                      PhTmpState.herm + PhModel.coeffOffset[k],
                                      PhModel.nMax[k]);
      redrawn = 1;
    }
  }
  if (redrawn) PhononStateRebuild(&PhModel, eleNum, &PhTmpState);
}

/* NVMCInterval*NPhononMode proposals of single normal coordinates. Each
 * coordinate is proposed from a Gaussian of width DPhononSigma centred at
 * A_k, the centre of the Gaussian part of the wave function for the current
 * electrons. Every proposal uses four random numbers whether it is accepted
 * or not. */
void PhononSamplerSweep(const int *eleNum) {
  const int nStep = NVMCInterval * NPhononMode;
  double qNew, uniform, logRatio, polyNew;
  int step, k, status;

  if (NPhononMode == 0) return;
  /* A_k follows the current electron configuration */
  PhononStateRebuild(&PhModel, eleNum, &PhTmpState);
  for (step = 0; step < nStep; step++) {
    k = (int)(gen_rand32() % (unsigned int)NPhononMode);
    qNew = PhTmpState.a[k] + DPhononSigma * PhononGaussian();
    uniform = genrand_real2();
    status = PhononProposeMode(&PhModel, &PhTmpState, k, qNew, DPhononSigma,
                               &logRatio, &polyNew, PhProposalHerm);
    PhCounter[0]++;
    if (status == PHONON_PROPOSAL_NODE) {
      PhCounter[2]++;
    } else if (status == PHONON_PROPOSAL_NONFINITE) {
      PhCounter[3]++;
    } else if (log(uniform) < logRatio) {
      PhononAcceptMode(&PhModel, &PhTmpState, k, qNew, polyNew, PhProposalHerm);
      PhCounter[1]++;
    }
  }
  /* displacements and site potentials for the electron updates */
  PhononStateRefreshCoordinates(&PhModel, &PhTmpState);
}

/* log of the ratio of the electron-phonon factor for an electron moving
 * from site `from` to site `to` */
double PhononSamplerHopLogRatio(int from, int to) {
  return PhononEleHopLogRatio(&PhTmpState, from, to);
}

void PhononSamplerHopCommit(int from, int to) {
  PhononEleHopCommit(&PhModel, &PhTmpState, from, to);
}

#if defined(_mpi_use) && defined(MVMC_ENABLE_FAULT_INJECTION)
/* Compare the saved history in bounded chunks. The final state alone
 * cannot expose a difference that disappeared on a later sweep. */
static void PhononCheckHistory(MPI_Comm comm, int size) {
  const char *mismatch = getenv("MVMC_PHONON_CHAIN_MISMATCH");
  int check = getenv("MVMC_PHONON_CHAIN_CHECK") != NULL;
  int rank;
  MPI_Comm_rank(comm, &rank);
  MPI_Bcast(&check, 1, MPI_INT, 0, comm);
  if (!check) return;
  if (rank == size - 1 && mismatch != NULL && mismatch[0] == '2')
    PhSampleQ[0] += 1.0;
  const size_t total = (size_t)NVMCSample * NPhononMode;
  enum { chunk = 512 };
  double reference[chunk];
  for (size_t start = 0; start < total; start += chunk) {
    const int count = total - start < chunk ? (int)(total - start) : chunk;
    if (rank == 0) memcpy(reference, PhSampleQ + start, count * sizeof(double));
    MPI_Bcast(reference, count, MPI_DOUBLE, 0, comm);
    for (int i = 0; i < count; i++) {
      if (PhSampleQ[start + i] != reference[i]) {
        char message[160];
        snprintf(message, sizeof(message), "different stored coordinates on rank %d "
                 "at sample %zu, mode %zu.", rank, (start + i) / NPhononMode,
                 (start + i) % NPhononMode);
        PhononAbort(comm, message);
      }
    }
  }
}
#endif

/* After the sweeps of one sampling: a run in which no proposal could be
 * evaluated has not moved the phonons at all and must not be used.
 * comm joins the ranks that share this Markov chain (NSplitSize > 1). They
 * use the same random numbers, and the measurement lets each of them read a
 * part of the stored samples, so their coordinates have to be identical. */
void PhononSamplerEnd(MPI_Comm comm) {
#ifdef _mpi_use
  char message[256];
  int k, size;
#endif

  if (NPhononMode == 0) return;
  if (PhCounter[0] > 0 && PhCounter[3] == PhCounter[0]) {
    PhononAbort(comm, "every proposal of a phonon coordinate was non-finite; "
                      "check DPhononSigma and the electron-phonon factors.");
  }
#ifdef _mpi_use
  MPI_Comm_size(comm, &size);
  if (size > 1) {
    double *qMin = PhChainWork, *qMax = PhChainWork + NPhononMode;
#ifdef MVMC_ENABLE_FAULT_INJECTION
    PhononCheckHistory(comm, size);
    /* Test builds only: MVMC_PHONON_CHAIN_MISMATCH=1 shifts a coordinate on
     * the last rank of the chain, so that the check below can be tested. */
    {
      const char *mismatch = getenv("MVMC_PHONON_CHAIN_MISMATCH");
      int chainRank;
      MPI_Comm_rank(comm, &chainRank);
      if (mismatch != NULL && mismatch[0] == '1' && chainRank == size - 1) {
        PhTmpState.q[0] += 1.0;
      }
    }
#endif
    MPI_Allreduce(PhTmpState.q, qMin, NPhononMode, MPI_DOUBLE, MPI_MIN, comm);
    MPI_Allreduce(PhTmpState.q, qMax, NPhononMode, MPI_DOUBLE, MPI_MAX, comm);
    for (k = 0; k < NPhononMode; k++) {
      if (qMin[k] != qMax[k]) {
        snprintf(message, sizeof(message),
                 "the ranks of one Markov chain hold different coordinates of "
                 "mode %d (% .17e and % .17e).", k, qMin[k], qMax[k]);
        PhononAbort(comm, message);
      }
    }
  }
#endif
}

void PhononSamplerSave(int sample) {
  if (NPhononMode == 0) return;
  memcpy(PhSampleQ + (size_t)sample * (size_t)NPhononMode, PhTmpState.q,
         sizeof(double) * (size_t)NPhononMode);
}

void PhononSamplerToBurn(void) {
  if (NPhononMode == 0) return;
  memcpy(PhBurnQ, PhTmpState.q, sizeof(double) * (size_t)NPhononMode);
  PhBurnFlag = 1;
}

/*-----------------------------------------------------------------
 * measurement of a stored sample
 *-----------------------------------------------------------------*/
#ifdef MVMC_ENABLE_FAULT_INJECTION
/* Tests can prescribe the normal coordinates for a single measurement
 * block. This does not modify the Markov chain or its stored samples. */
static FILE *PhTestCoordinates = NULL;
#endif

/* Rebuild the phonon state of the sample. From here to PhononCalEnd() the
 * electron Green functions include the electron-phonon factor. */
void PhononCalBegin(int sample, const int *eleNum, MPI_Comm comm) {
  char message[256];

  memcpy(PhCalState.q, PhSampleQ + (size_t)sample * (size_t)NPhononMode,
         sizeof(double) * (size_t)NPhononMode);
#ifdef MVMC_ENABLE_FAULT_INJECTION
  if (PhTestCoordinates != NULL) {
    int k;
    for (k = 0; k < NPhononMode; k++) {
      if (fscanf(PhTestCoordinates, "%lf", &PhCalState.q[k]) != 1 ||
          !isfinite(PhCalState.q[k]))
        PhononAbort(comm, "expected finite normal coordinates for every test sample.");
    }
  }
#endif
  PhononStateRebuild(&PhModel, eleNum, &PhCalState);
  if (!PhononStateIsValid(&PhModel, &PhCalState)) {
    snprintf(message, sizeof(message),
             "the phonon wave function of sample %d is zero or not finite.",
             sample);
    PhononAbort(comm, message);
  }
  /* A finite normal coordinate can yield a non-finite displacement.
   * Report the affected row before using x in the local energy. */
  if (PhHist.length > 0) {
    int i;
    for (i = 0; i < NPhononHistogram; i++) {
      int r = PhHistIdx[2 * i];
      if (!isfinite(PhCalState.x[r])) {
        snprintf(message, sizeof(message), "non-finite displacement %d in PhononHistogram", r);
        PhononMeasurementError(comm, sample, message);
      }
    }
  }
  PhGreenV = PhCalState.v;
}

/* local energy of the oscillators, the coupling and the shift */
double PhononCalEnergy(const int *eleNum, MPI_Comm comm) {
  const double e = PhononLocalEnergy(&PhModel, eleNum, &PhCalState, NULL);
  if (!isfinite(e)) {
    PhononAbort(comm, "the phonon part of the local energy is not finite.");
  }
  return e;
}

/* Write d log Psi / d p of the phonon parameters to the SR buffer.
 * srOptO[2*(p+1)] is the real slot of parameter p. */
void PhononCalDerivatives(double complex *srOptO, const int *eleNum) {
  const int paraStart = NPara - NPhononPara;
  int i;

  PhononDerivatives(&PhModel, eleNum, &PhCalState, PhDerivWork);
  for (i = 0; i < NPhononPara; i++) {
    srOptO[2 * (paraStart + i + 1)] = PhDerivWork[i];
    srOptO[2 * (paraStart + i + 1) + 1] = 0.0;
  }
}

void PhononCalMeasure(double w, const int *eleNum, int sample, MPI_Comm comm) {
  if (PhHist.length > 0) {
    int i;
    for (i = 0; i < NPhononHistogram; i++) {
      int r = PhHistIdx[2 * i], bins = PhHistIdx[2 * i + 1];
      int offset = PhHist.offset[i];
      if (PhononHistogramAdd(bins, PhHist.edge + offset, PhCalState.x[r], w,
                             PhHist.sum + offset) != 0) {
        char message[128];
        snprintf(message, sizeof(message), "invalid PhononHistogram value for displacement %d", r);
        PhononMeasurementError(comm, sample, message);
      }
    }
  }
  PhononMeasure(&PhModel, eleNum, &PhCalState, w, PhysPhX, NXiNj, XiNjIdx,
                PhysXiNj, NXiXj, XiXjIdx, PhysXiXj);
}

void PhononMeasurementError(MPI_Comm comm, int sample, const char *quantity) {
  char message[256];
  int rank;
  MPI_Comm_rank(comm, &rank);
  if (sample >= 0) {
    snprintf(message, sizeof(message), "rank %d, sample %d: %s.", rank, sample, quantity);
  } else {
    snprintf(message, sizeof(message), "rank %d, after reduction: %s.", rank, quantity);
  }
  PhononAbort(comm, message);
}

/* A finite local energy need not have a representable sum of squares.
 * Also check the reduced sums before division and the resulting means. */
void PhononCheckMoments(MPI_Comm comm, int sample) {
  if (!isfinite(creal(Wc)) || cimag(Wc) != 0.0 || (sample < 0 && creal(Wc) <= 0.0))
    PhononMeasurementError(comm, sample, "invalid total weight");
  if (!isfinite(creal(Etot)) || !isfinite(cimag(Etot)))
    PhononMeasurementError(comm, sample, "energy moment is not finite");
  if (!isfinite(creal(Etot2)) || !isfinite(cimag(Etot2)))
    PhononMeasurementError(comm, sample, "second energy moment is not finite");
}

#ifdef MVMC_ENABLE_FAULT_INJECTION
/* One file per world rank. Use the first world rank of each input group
 * as its ID. SplitLoop assigns each (chain, block, sample) to one rank. */
static FILE *PhSampleDump = NULL;
static int PhDumpGroup, PhDumpChain, PhDumpBlock;

void PhononBeginSampleDump(int parentRank) {
  const char *prefix = getenv("MVMC_PHONON_SAMPLE_DUMP");
  char path[D_FileNameMax];
  const char *coords = getenv("MVMC_PHONON_TEST_COORDINATES");
  int world, length;
  if (coords != NULL && *coords) {
    int size;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    if (size != 1 || NVMCCalMode != 1 || reweight != 0 || NDataQtySmp != 1 ||
        prefix == NULL || !*prefix)
      PhononAbort(MPI_COMM_WORLD,
          "test coordinates require one rank, one measurement block, a sample dump and reweight 0.");
    PhTestCoordinates = fopen(coords, "r");
    if (PhTestCoordinates == NULL)
      PhononAbort(MPI_COMM_WORLD, "cannot open MVMC_PHONON_TEST_COORDINATES.");
  }
  if (prefix == NULL || *prefix == '\0') return;
  MPI_Comm_rank(MPI_COMM_WORLD, &world);
  length = snprintf(path, sizeof(path), "%s.%d", prefix, world);
  if (length < 0 || length >= (int)sizeof(path) ||
      (PhSampleDump = fopen(path, "a")) == NULL)
    PhononAbort(MPI_COMM_WORLD, "cannot open MVMC_PHONON_SAMPLE_DUMP.");
  PhDumpGroup = world - parentRank;
  PhDumpChain = parentRank / NSplitSize;
  PhDumpBlock++;
}

void PhononDumpSample(int sample, const int *eleNum, double w, double energy) {
  int i;
  if (PhSampleDump == NULL) return;
  fprintf(PhSampleDump, "%d %d %d %d %.17e %.17e", PhDumpGroup, PhDumpChain,
          PhDumpBlock, sample, w, energy);
  for (i = 0; i < 2 * Nsite; i++) fprintf(PhSampleDump, " %d", eleNum[i]);
  for (i = 0; i < NPhononMode; i++) fprintf(PhSampleDump, " %.17e", PhCalState.q[i]);
  fprintf(PhSampleDump, "\n");
}
#endif

void PhononCalEnd(void) {
#ifdef MVMC_ENABLE_FAULT_INJECTION
  if (PhTestCoordinates != NULL) {
    char extra;
    int failed = fscanf(PhTestCoordinates, " %c", &extra) == 1 || ferror(PhTestCoordinates);
    if (fclose(PhTestCoordinates) || failed)
      PhononAbort(MPI_COMM_WORLD, "unexpected data after the last test coordinate.");
    PhTestCoordinates = NULL;
  }
  if (PhSampleDump != NULL) {
    int failed = ferror(PhSampleDump);
    if (fclose(PhSampleDump) || failed)
      PhononAbort(MPI_COMM_WORLD, "cannot write MVMC_PHONON_SAMPLE_DUMP.");
    PhSampleDump = NULL;
  }
#endif
  PhGreenV = NULL;
}

void PhononClearPhys(void) {
  int i;

  if (NPhononMode == 0) return;
  for (i = 0; i < NPhononMode; i++) PhysPhX[i] = 0.0;
  for (i = 0; i < NXiNj; i++) PhysXiNj[i] = 0.0;
  for (i = 0; i < NXiXj; i++) PhysXiXj[i] = 0.0;
  if (PhHist.length > 0) memset(PhHist.sum, 0, (size_t)PhHist.length * sizeof(double));
}

static void PhononRequireFinite(MPI_Comm comm, const char *name, const double *v, int n) {
  char message[160];
  int i;

  for (i = 0; i < n; i++) {
    if (!isfinite(v[i])) {
      snprintf(message, sizeof(message), "the measured %s[%d] is not finite.", name, i);
      PhononAbort(comm, message);
    }
  }
}

/* Sum over the ranks and divide by the total weight; rank 0 gets the result.
 * A non-finite average stops the run instead of being written. */
void PhononWeightAverage(MPI_Comm comm) {
  int rank;

  if (NPhononMode == 0) return;
  weightAverageReduce(NPhononMode, PhysPhX, comm);
  if (NXiNj > 0) weightAverageReduce(NXiNj, PhysXiNj, comm);
  if (NXiXj > 0) weightAverageReduce(NXiXj, PhysXiXj, comm);
  MPI_Comm_rank(comm, &rank);
  /* Wc already includes all samples in this input group. Combine the raw
   * weights before normalizing, including the two tails of every row. */
  if (PhHist.length > 0) {
    int size, i;
    MPI_Comm_size(comm, &size);
    if (size > 1) SafeMpiReduce(PhHist.sum, PhHist.reduced, PhHist.length, comm);
    if (rank == 0) {
      const double *sum = size > 1 ? PhHist.reduced : PhHist.sum;
      for (i = 0; i < PhHist.length; i++) PhHist.sum[i] = sum[i] / creal(Wc);
      PhononRequireFinite(comm, "phonon_hist", PhHist.sum, PhHist.length);
    }
  }
  if (rank == 0) {
    PhononRequireFinite(comm, "phonon_x", PhysPhX, NPhononMode);
    PhononRequireFinite(comm, "xinj", PhysXiNj, NXiNj);
    PhononRequireFinite(comm, "xixj", PhysXiXj, NXiXj);
  }
}

void PhononReduceCounter(MPI_Comm comm) {
#ifdef _mpi_use
  long long recv[PH_COUNTER_SIZE];
  int i, rank;

  if (NPhononMode == 0) return;
  MPI_Comm_rank(comm, &rank);
  MPI_Allreduce(PhCounter, recv, PH_COUNTER_SIZE, MPI_LONG_LONG, MPI_SUM, comm);
  if (rank == 0) {
    for (i = 0; i < PH_COUNTER_SIZE; i++) PhCounter[i] = recv[i];
  }
#endif
}

/*-----------------------------------------------------------------
 * warnings (rank 0 of the group); the run goes on
 *-----------------------------------------------------------------*/
/* A Markov chain in which fewer than this fraction of the updates were
 * accepted in one sampling counts as nearly frozen. */
#define PH_FROZEN_ACCEPTANCE 1e-3
/* lines printed for each kind of warning; the totals follow at the end */
#define PH_WARNING_LINES 5

static long long PhSamplingCount = 0; /* samplings checked */
static long long PhFrozenCount = 0;   /* ... with a nearly frozen chain */
static long long PhSRStepCount = 0;   /* SR updates checked */
static long long PhSRCutCount = 0;    /* ... with more than half removed */

/* Called on every rank before the acceptance counters are summed over the
 * chains. comm joins one rank of every Markov chain; rank is the rank in the
 * group. With a strong electron-phonon factor an electron hop can change the
 * weight by many orders of magnitude; the electron configuration then stops
 * moving and the samples no longer represent the distribution, while the
 * energy looks converged. A proposal width far from the width of the wave
 * function does the same to the phonon coordinates. */
void PhononCheckAcceptance(MPI_Comm comm, int rank) {
  const long long eleTry = (long long)Counter[0] + (long long)Counter[2];
  const long long eleAcc = (long long)Counter[1] + (long long)Counter[3];
  long long local[2], sum[2];
  int nChain = 1;

  if (NPhononMode == 0) return;
  local[0] = (eleTry > 0 &&
              (double)eleAcc < PH_FROZEN_ACCEPTANCE * (double)eleTry) ? 1 : 0;
  local[1] = (PhCounter[0] > 0 &&
              (double)PhCounter[1] < PH_FROZEN_ACCEPTANCE * (double)PhCounter[0]) ? 1 : 0;
  sum[0] = local[0];
  sum[1] = local[1];
#ifdef _mpi_use
  MPI_Allreduce(local, sum, 2, MPI_LONG_LONG, MPI_SUM, comm);
  MPI_Comm_size(comm, &nChain);
#endif
  if (rank != 0) return;
  PhSamplingCount++;
  if (sum[0] == 0 && sum[1] == 0) return;
  PhFrozenCount++;
  if (PhFrozenCount <= PH_WARNING_LINES) {
    fprintf(stderr,
            "warning: electron-phonon coupling: sampling %lld: fewer than %g of "
            "the updates were accepted in %lld (electrons) and %lld (phonon "
            "coordinates) of %d Markov chain(s). The sampling is nearly frozen; "
            "its averages are not reliable.\n",
            PhSamplingCount, PH_FROZEN_ACCEPTANCE, sum[0], sum[1], nChain);
    fflush(stderr);
  }
}

/* Called by the SR solvers after the diagonal cut: cutNum of the optimized
 * parameters were removed by DSROptRedCut and activeNum are updated. The
 * diagonal of the overlap matrix of a phonon parameter can be orders of
 * magnitude larger than that of the other parameters, so the cut relative
 * to the largest diagonal can remove most of them. */
void PhononCheckSRCut(int cutNum, int activeNum, int rank) {
  if (NPhononMode == 0 || rank != 0) return;
  PhSRStepCount++;
  if (cutNum <= activeNum) return;
  PhSRCutCount++;
  if (PhSRCutCount <= PH_WARNING_LINES) {
    fprintf(stderr,
            "warning: electron-phonon coupling: SR update %lld: DSROptRedCut = %g "
            "removed %d of the %d optimized parameters from the update (more "
            "than half). If the optimization stalls, use a smaller DSROptRedCut; "
            "column 4 of the SRinfo file lists the number removed.\n",
            PhSRStepCount, DSROptRedCut, cutNum, cutNum + activeNum);
    fflush(stderr);
  }
}

/* Totals of the two warnings at the end of the calculation. */
void PhononReportWarnings(int rank) {
  if (NPhononMode == 0 || rank != 0) return;
  if (PhFrozenCount > 0) {
    fprintf(stderr,
            "warning: electron-phonon coupling: %lld of %lld samplings were "
            "nearly frozen (acceptance below %g in a Markov chain).\n",
            PhFrozenCount, PhSamplingCount, PH_FROZEN_ACCEPTANCE);
  }
  if (PhSRCutCount > 0) {
    fprintf(stderr,
            "warning: electron-phonon coupling: in %lld of %lld SR updates "
            "DSROptRedCut removed more than half of the optimized parameters.\n",
            PhSRCutCount, PhSRStepCount);
  }
  fflush(stderr);
}

/*-----------------------------------------------------------------
 * output (rank 0)
 *-----------------------------------------------------------------*/
/* fileName [D_FileNameMax] = head + suffix. A name that does not fit is an
 * error; it is never truncated. */
static void PhononFileName(char *fileName, const char *head, const char *suffix) {
  if (snprintf(fileName, D_FileNameMax, "%s%s", head, suffix) >= D_FileNameMax) {
    fprintf(stderr, "Error: the output file name %s%s is too long.\n", head, suffix);
    fflush(stderr);
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
  }
}

static FILE *PhononOpenData(const char *kind, int idx) {
  char fileName[D_FileNameMax];
  char suffix[64];
  FILE *fp;

  snprintf(suffix, sizeof(suffix), "_%s_%03d.dat", kind, idx);
  PhononFileName(fileName, CDataFileHead, suffix);
  fp = fopen(fileName, "w");
  if (fp == NULL) {
    fprintf(stderr, "Error: failed to open %s.\n", fileName);
    fflush(stderr);
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
  }
  return fp;
}

void PhononInitFilePhysCal(int idx) {
  if (NPhononMode == 0) return;
  FilePhX = PhononOpenData("phonon_x", idx);
  if (NXiNj > 0) FileXiNj = PhononOpenData("xinj", idx);
  if (NXiXj > 0) FileXiXj = PhononOpenData("xixj", idx);
  if (PhHist.length > 0) {
    FilePhHist = PhononOpenData("phonon_hist", idx);
    FilePhHistTail = PhononOpenData("phonon_hist_tail", idx);
  }
}

void PhononCloseFilePhysCal(void) {
  if (NPhononMode == 0) return;
  if (FilePhX != NULL) { fclose(FilePhX); FilePhX = NULL; }
  if (FileXiNj != NULL) { fclose(FileXiNj); FileXiNj = NULL; }
  if (FileXiXj != NULL) { fclose(FileXiXj); FileXiXj = NULL; }
  if (FilePhHist != NULL) {
    int failed = ferror(FilePhHist) || ferror(FilePhHistTail);
    if (fclose(FilePhHist) != 0) failed = 1;
    if (fclose(FilePhHistTail) != 0) failed = 1;
    FilePhHist = FilePhHistTail = NULL;
    if (failed) PhononAbort(MPI_COMM_WORLD, "failed to write PhononHistogram output.");
  }
}

static void PhononOutputHistogram(void) {
  int i, j;
  for (i = 0; i < NPhononHistogram; i++) {
    const int r = PhHistIdx[2 * i], bins = PhHistIdx[2 * i + 1];
    const double *edge = PhHist.edge + PhHist.offset[i];
    const double *p = PhHist.sum + PhHist.offset[i];
    for (j = 0; j < bins; j++) {
      double density = p[j + 1] / (edge[j + 1] - edge[j]);
      if (!isfinite(density)) PhononAbort(MPI_COMM_WORLD, "non-finite PhononHistogram density.");
      fprintf(FilePhHist, "%d %d % .18e % .18e % .18e % .18e\n",
              r, j, edge[j], edge[j + 1], p[j + 1], density);
    }
    fprintf(FilePhHistTail, "%d % .18e % .18e % .18e\n", r, p[0], p[bins + 1], creal(Wc));
  }
  fprintf(FilePhHist, "\n");
  fprintf(FilePhHistTail, "\n");
}

/* One block per bin: "disp <x>", "disp site <x n>", "disp disp <x x>". */
void PhononOutputData(void) {
  int i;

  if (NPhononMode == 0 || NVMCCalMode != 1) return;
  if (FilePhHist != NULL) PhononOutputHistogram();
  if (FilePhX != NULL) {
    for (i = 0; i < NPhononMode; i++) {
      fprintf(FilePhX, "%d % .18e\n", i, PhysPhX[i]);
    }
    fprintf(FilePhX, "\n");
  }
  if (FileXiNj != NULL) {
    for (i = 0; i < NXiNj; i++) {
      fprintf(FileXiNj, "%d %d % .18e\n", XiNjIdx[2 * i], XiNjIdx[2 * i + 1],
              PhysXiNj[i]);
    }
    fprintf(FileXiNj, "\n");
  }
  if (FileXiXj != NULL) {
    for (i = 0; i < NXiXj; i++) {
      fprintf(FileXiXj, "%d %d % .18e\n", XiXjIdx[2 * i], XiXjIdx[2 * i + 1],
              PhysXiXj[i]);
    }
    fprintf(FileXiXj, "\n");
  }
}

/* Append the averaged phonon parameters to the full parameter file fp and
 * write them to their own files. n = 2+NPara is the record length of
 * SROptData. */
void PhononOutputOptData(FILE *fp, int n) {
  const int countStart = 2 + NPara - NPhononPara;
  char fileName[D_FileNameMax];

  if (NPhononMode == 0) return;
  PhononFileName(fileName, CParaFileHead, "_phonon_coeff_opt.dat");
  Child_OutputOptData(fp, fileName, "NPhononCoeff", NPhononCoeff, NPhononCoeff,
                      countStart, n);
  if (NElePhProj + NElePhProjAux > 0) {
    PhononFileName(fileName, CParaFileHead, "_eleph_proj_opt.dat");
    Child_OutputOptData(fp, fileName, "NElePhProj", NElePhProj + NElePhProjAux,
                        NElePhProj + NElePhProjAux, countStart + NPhononCoeff, n);
  }
}

#ifdef MVMC_ENABLE_FAULT_INJECTION
/* Test builds only: append the averaged SR quantities of this step to the
 * file named by MVMC_PHONON_SR_DUMP (rank 0, real parameters).
 *   E <H>
 *   P p <O_p> <H O_p>            for every parameter p
 *   OO p q <O_p O_q>             for p <= q (SR-CG keeps the diagonal only)
 * They are compared with the direct evaluation of the same wave function. */
void PhononDumpSROpt(int step, int rank) {
  const char *path = getenv("MVMC_PHONON_SR_DUMP");
  FILE *fp;
  int p, q;

  if (NPhononMode == 0 || rank != 0 || path == NULL || *path == '\0') return;
  if (AllComplexFlag != 0) return;
  fp = fopen(path, "a");
  if (fp == NULL) {
    fprintf(stderr, "Error: failed to open MVMC_PHONON_SR_DUMP '%s'.\n", path);
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
  }
  fprintf(fp, "STEP %d NPARA %d NPHONONPARA %d\n", step, NPara, NPhononPara);
  fprintf(fp, "E %.17e\n", SROptHO_real[0]);
  for (p = 0; p < NPara; p++) {
    fprintf(fp, "P %d %.17e %.17e\n", p, SROptOO_real[p + 1], SROptHO_real[p + 1]);
  }
  if (NSRCG != 0) {
    /* SROptOO_real = [<O>, <O O> diagonal, ...] */
    for (p = 0; p < NPara; p++) {
      fprintf(fp, "OO %d %d %.17e\n", p, p,
              SROptOO_real[(size_t)SROptSize + (size_t)(p + 1)]);
    }
  } else {
    for (p = 0; p < NPara; p++) {
      for (q = p; q < NPara; q++) {
        fprintf(fp, "OO %d %d %.17e\n", p, q,
                SROptOO_real[(size_t)(p + 1) * (size_t)SROptSize + (size_t)(q + 1)]);
      }
    }
  }
  fclose(fp);
}
#endif /* MVMC_ENABLE_FAULT_INJECTION */

#endif /* _SRC_PHONON_MVMC */
