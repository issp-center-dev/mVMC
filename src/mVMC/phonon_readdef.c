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
 * Electron-phonon coupling: definition files
 *-------------------------------------------------------------
 * Every file starts with the usual five header lines; the second line is
 * "<label> <count>". The data rows are
 *   PhononOmega   mode omega                 (count = number of modes)
 *   PhononFT      mode disp coeff            (count = modes^2)
 *   PhononCoeff   mode n idx                 (count = number of coefficients)
 *                 idx optflag
 *   EPCoupling    disp site g
 *   PhononShift   disp s                     (count = number of modes)
 *   ElePhProj     site disp idx              (count = number of parameters)
 *                 idx optflag
 *   ElePhProjAux  disp idx                   (count = number of parameters)
 *                 idx optflag
 *   XiNj          idx disp site
 *   XiXj          idx disp disp
 *   PhononHistogram disp bins xmin xmax
 *   PhononAnharmonic disp delta_a b
 *   OffDiagEPCoupling i j spin disp h
 * The group root reads the files; the tables are then sent to all ranks.
 *
 * Initial values of the phonon parameters (optional), in the format of the
 * files that an optimization writes:
 *   InPhononCoeff idx real imag              (count = number of coefficients;
 *                                             <head>_phonon_coeff_opt.dat)
 *   InElePhProj   idx real imag              (count = ElePhProj + ElePhProjAux
 *                                             parameters, in this order;
 *                                             <head>_eleph_proj_opt.dat)
 * They are read after the full parameter file of the command line, if one
 * is given, and replace its values. The imaginary parts must be zero.
 *-------------------------------------------------------------*/
#ifndef _SRC_PHONON_READDEF
#define _SRC_PHONON_READDEF

#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "global.h"
#include "readdef.h"
#include "phonon_mvmc.h"

enum {
  PhDefOmega, PhDefFT, PhDefCoeff, PhDefCoupling, PhDefShift,
  PhDefProj, PhDefAux, PhDefXiNj, PhDefXiXj, PhDefHistogram, PhDefAnharmonic, PhDefBond,
  /* initial values; their rows are read by PhononReadInput() */
  PhDefInCoeff, PhDefInProj, PhDefEnd
};
/* the slots below this one are definitions read by PhononReadDef() */
#define PhDefTableEnd PhDefInCoeff

static const char *PhDefName[PhDefEnd] = {
  "PhononOmega", "PhononFT", "PhononCoeff", "EPCoupling", "PhononShift",
  "ElePhProj", "ElePhProjAux", "XiNj", "XiXj", "PhononHistogram", "PhononAnharmonic", "OffDiagEPCoupling",
  "InPhononCoeff", "InElePhProj"
};

static int PhDefPresent[PhDefEnd]; /* the keyword is in the name list */
static int PhDefCount[PhDefEnd];   /* count in the header */
static int PhDefDone[PhDefEnd];    /* the rows were read (root only) */

/* tables staged for the broadcast; the same size on every rank */
static int *PhStageBondIdx = NULL;    /* [NOffDiagEPCoupling][4] i, j, spin, disp */
static double *PhStageBondH = NULL;   /* [NOffDiagEPCoupling] */
static int *PhStageAnhDisp = NULL;     /* [NPhononAnharmonic] */
static double *PhStageAnhCoef = NULL;  /* [NPhononAnharmonic][2] delta_a, b */
static int *PhStageNMax = NULL;        /* [NPhononMode] */
static int *PhStageCoupling = NULL;    /* [NEPCoupling][2] disp, site */
static int *PhStageAlphaIdx = NULL;    /* [Nsite][NPhononMode] */
static int *PhStageBetaIdx = NULL;     /* [NPhononMode] */
static double *PhStageOmega = NULL;    /* [NPhononMode] */
static double *PhStageFT = NULL;       /* [NPhononMode][NPhononMode] */
static double *PhStageCouplingVal = NULL; /* [NEPCoupling] */
static double *PhStageShift = NULL;    /* [NPhononMode] */
/* root only: (mode, n) of each coefficient index */
static int *PhStageCoeffMode = NULL;   /* [NPhononCoeff] */
static int *PhStageCoeffN = NULL;      /* [NPhononCoeff] */

static int PhononDefSlot(int iKWidx) {
  switch (iKWidx) {
    case KWPhononOmega: return PhDefOmega;
    case KWPhononFT: return PhDefFT;
    case KWPhononCoeff: return PhDefCoeff;
    case KWEPCoupling: return PhDefCoupling;
    case KWPhononShift: return PhDefShift;
    case KWElePhProj: return PhDefProj;
    case KWElePhProjAux: return PhDefAux;
    case KWXiNj: return PhDefXiNj;
    case KWXiXj: return PhDefXiXj;
    case KWPhononHistogram: return PhDefHistogram;
    case KWPhononAnharmonic: return PhDefAnharmonic;
    case KWOffDiagEPCoupling: return PhDefBond;
    case KWInPhononCoeff: return PhDefInCoeff;
    case KWInElePhProj: return PhDefInProj;
    default: return -1;
  }
}

static int PhononDefError(const char *file, const char *message) {
  fprintf(stderr, "Error in %s: %s\n", file, message);
  return 1;
}

static int PhononRowError(const char *file, int row, const char *message) {
  fprintf(stderr, "Error in %s, data row %d: %s\n", file, row, message);
  return 1;
}

/* Read the next line that is not blank. Returns 0, or 1 at the end of file
 * and 2 when the line is too long. */
static int PhononNextLine(FILE *fp, char *line, int size) {
  const char *c;
  while (fgets(line, size, fp) != NULL) {
    if (strchr(line, '\n') == NULL && !feof(fp)) return 2;
    for (c = line; *c != '\0'; c++) {
      if (!isspace((unsigned char)*c)) return 0;
    }
  }
  return 1;
}

/* Parse exactly nInt integers followed by nDouble finite real numbers. */
static int PhononParseRow(const char *line, int nInt, int *iv, int nDouble,
                          double *dv) {
  const char *cursor = line;
  char *end;
  long long lv;
  int i;

  for (i = 0; i < nInt; i++) {
    errno = 0;
    lv = strtoll(cursor, &end, 10);
    if (end == cursor || errno == ERANGE || lv < INT_MIN || lv > INT_MAX ||
        (*end != '\0' && !isspace((unsigned char)*end))) {
      return 1;
    }
    iv[i] = (int)lv;
    cursor = end;
  }
  for (i = 0; i < nDouble; i++) {
    errno = 0;
    dv[i] = strtod(cursor, &end);
    if (end == cursor || !isfinite(dv[i]) ||
        (*end != '\0' && !isspace((unsigned char)*end))) {
      return 1;
    }
    cursor = end;
  }
  while (*cursor != '\0') {
    if (!isspace((unsigned char)*cursor)) return 1;
    cursor++;
  }
  return 0;
}

static int PhononReadRow(FILE *fp, const char *file, int row, int nInt,
                         int *iv, int nDouble, double *dv) {
  char line[512];
  const int status = PhononNextLine(fp, line, sizeof(line));
  if (status == 1) return PhononRowError(file, row, "the file ended before this row.");
  if (status == 2) return PhononRowError(file, row, "the line is too long.");
  if (PhononParseRow(line, nInt, iv, nDouble, dv) != 0) {
    fprintf(stderr,
            "Error in %s, data row %d: expected %d integer and %d real "
            "column(s) with finite values.\n",
            file, row, nInt, nDouble);
    return 1;
  }
  return 0;
}

static int PhononExpectEnd(FILE *fp, const char *file) {
  char line[512];
  if (PhononNextLine(fp, line, sizeof(line)) != 1) {
    return PhononDefError(file, "there are rows after the last expected one.");
  }
  return 0;
}

/* "idx optflag" rows. The imaginary parts are never optimized. */
static int PhononReadOptFlag(FILE *fp, const char *file, int rowStart, int n,
                             int paraStart, int *optFlag) {
  unsigned char *seen = (unsigned char *)calloc((size_t)(n > 0 ? n : 1), 1);
  int iv[2], i, info = 0;

  if (seen == NULL) return PhononDefError(file, "memory allocation failed.");
  for (i = 0; i < n && info == 0; i++) {
    if (PhononReadRow(fp, file, rowStart + i, 2, iv, 0, NULL) != 0) {
      info = 1;
    } else if (iv[0] < 0 || iv[0] >= n) {
      info = PhononRowError(file, rowStart + i, "the parameter index is out of range.");
    } else if (seen[iv[0]]) {
      info = PhononRowError(file, rowStart + i, "the optimization flag of this index is given twice.");
    } else if (iv[1] != 0 && iv[1] != 1) {
      info = PhononRowError(file, rowStart + i, "the optimization flag must be 0 or 1.");
    } else {
      seen[iv[0]] = 1;
      optFlag[2 * (paraStart + iv[0])] = iv[1];
      optFlag[2 * (paraStart + iv[0]) + 1] = 0;
    }
  }
  free(seen);
  return info;
}

/*-----------------------------------------------------------------
 * first pass: the counts in the headers (group root)
 *-----------------------------------------------------------------*/
char *PhononReadDefCount(int iKWidx, FILE *fp) {
  const int slot = PhononDefSlot(iKWidx);
  int count = 0;

  if (slot < 0) return "";
  if (ReadBuffInt(fp, &count) == NULL) return NULL;
  PhDefPresent[slot] = 1;
  PhDefCount[slot] = count;
  return "";
}

/* Check the counts against each other and set the global sizes.
 * Returns 0 when the phonons are off or the counts are consistent. */
int PhononFinishCounts(int nsite) {
  int slot, any = 0, info = 0;
  long long nMode, pairs;

  for (slot = 0; slot < PhDefEnd; slot++) any |= PhDefPresent[slot];
  if (!any) return 0;

  if (!PhDefPresent[PhDefOmega]) {
    for (slot = 0; slot < PhDefEnd; slot++) {
      if (PhDefPresent[slot]) {
        fprintf(stderr,
                "Error: %s is given without PhononOmega. The phonon keywords "
                "require PhononOmega, PhononFT and PhononCoeff.\n",
                PhDefName[slot]);
      }
    }
    return 1;
  }
  if (!PhDefPresent[PhDefFT] || !PhDefPresent[PhDefCoeff]) {
    fprintf(stderr, "Error: PhononOmega requires PhononFT and PhononCoeff.\n");
    return 1;
  }
  for (slot = 0; slot < PhDefEnd; slot++) {
    if (PhDefPresent[slot] && PhDefCount[slot] < 0) {
      fprintf(stderr, "Error: the count of %s must not be negative (got %d).\n",
              PhDefName[slot], PhDefCount[slot]);
      info = 1;
    }
  }
  if (info != 0) return 1;

  nMode = PhDefCount[PhDefOmega];
  pairs = (long long)nsite * nMode;
  if (nMode < 1 || nMode > 32767 || nsite < 1 || pairs > INT_MAX / 16) {
    fprintf(stderr,
            "Error: the number of phonon modes (%lld) is outside the "
            "supported range for Nsite=%d.\n", nMode, nsite);
    return 1;
  }
  if ((long long)PhDefCount[PhDefFT] != nMode * nMode) {
    fprintf(stderr,
            "Error: PhononFT must list all %lld (mode, disp) pairs (got %d).\n",
            nMode * nMode, PhDefCount[PhDefFT]);
    info = 1;
  }
  if ((long long)PhDefCount[PhDefCoeff] < 2 * nMode ||
      PhDefCount[PhDefCoeff] > INT_MAX / 16) {
    fprintf(stderr,
            "Error: PhononCoeff must give n=0 and n=1 at least for each of "
            "the %lld modes (got %d coefficients).\n",
            nMode, PhDefCount[PhDefCoeff]);
    info = 1;
  }
  if (PhDefPresent[PhDefShift] && PhDefCount[PhDefShift] != nMode) {
    fprintf(stderr,
            "Error: PhononShift must list all %lld displacements (got %d).\n",
            nMode, PhDefCount[PhDefShift]);
    info = 1;
  }
  if (PhDefPresent[PhDefProj] &&
      (PhDefCount[PhDefProj] < 1 || PhDefCount[PhDefProj] > pairs)) {
    fprintf(stderr,
            "Error: the number of ElePhProj parameters must be between 1 and "
            "Nsite*modes=%lld (got %d).\n", pairs, PhDefCount[PhDefProj]);
    info = 1;
  }
  if (PhDefPresent[PhDefAux] &&
      (PhDefCount[PhDefAux] < 1 || PhDefCount[PhDefAux] > nMode)) {
    fprintf(stderr,
            "Error: the number of ElePhProjAux parameters must be between 1 "
            "and the number of modes %lld (got %d).\n",
            nMode, PhDefCount[PhDefAux]);
    info = 1;
  }
  if (PhDefPresent[PhDefCoupling] && PhDefCount[PhDefCoupling] > pairs) {
    fprintf(stderr,
            "Error: EPCoupling has more rows (%d) than (disp, site) pairs (%lld).\n",
            PhDefCount[PhDefCoupling], pairs);
    info = 1;
  }
  if (PhDefCount[PhDefXiNj] > INT_MAX / 16 || PhDefCount[PhDefXiXj] > INT_MAX / 16) {
    fprintf(stderr, "Error: XiNj or XiXj has too many rows.\n");
    info = 1;
  }
  if (PhDefPresent[PhDefBond]) {
    const int limit = PhononBondLimit(nsite, (int)nMode);
    if (limit == 0) {
      fprintf(stderr, "Error: OffDiagEPCoupling requires at least two sites.\n");
      info = 1;
    } else if (PhDefCount[PhDefBond] < 1 || PhDefCount[PhDefBond] > limit) {
      fprintf(stderr, "Error: OffDiagEPCoupling needs 1 to %d rows (got %d).\n",
              limit, PhDefCount[PhDefBond]);
      info = 1;
    }
  }
  for (slot = PhDefHistogram; slot <= PhDefAnharmonic; slot++) {
    if (PhDefPresent[slot] && (PhDefCount[slot] < 1 || PhDefCount[slot] > nMode)) {
      fprintf(stderr, "Error: %s needs 1 to %lld rows (got %d).\n",
              PhDefName[slot], nMode, PhDefCount[slot]);
      info = 1;
    }
  }
  if (PhDefPresent[PhDefInCoeff] &&
      PhDefCount[PhDefInCoeff] != PhDefCount[PhDefCoeff]) {
    fprintf(stderr,
            "Error: InPhononCoeff must list all %d coefficients of PhononCoeff "
            "(got %d).\n", PhDefCount[PhDefCoeff], PhDefCount[PhDefInCoeff]);
    info = 1;
  }
  if (PhDefPresent[PhDefInProj]) {
    const long long nProj =
        (long long)(PhDefPresent[PhDefProj] ? PhDefCount[PhDefProj] : 0) +
        (long long)(PhDefPresent[PhDefAux] ? PhDefCount[PhDefAux] : 0);
    if (!PhDefPresent[PhDefProj] && !PhDefPresent[PhDefAux]) {
      fprintf(stderr,
              "Error: InElePhProj is given, but neither ElePhProj nor "
              "ElePhProjAux is.\n");
      info = 1;
    } else if ((long long)PhDefCount[PhDefInProj] != nProj) {
      fprintf(stderr,
              "Error: InElePhProj must list all %lld parameters of ElePhProj "
              "and ElePhProjAux (got %d).\n", nProj, PhDefCount[PhDefInProj]);
      info = 1;
    }
  }
  if (!isfinite(DPhononSigma) || !(DPhononSigma > 0.0) ||
      DPhononSigma > PHONON_SIGMA_MAX) {
    fprintf(stderr,
            "Error: DPhononSigma must be finite, positive and at most %g (got %g).\n",
            PHONON_SIGMA_MAX, DPhononSigma);
    info = 1;
  }
  if (info != 0) return 1;

  NPhononMode = (int)nMode;
  NPhononCoeff = PhDefCount[PhDefCoeff];
  NElePhProj = PhDefPresent[PhDefProj] ? PhDefCount[PhDefProj] : 0;
  NElePhProjAux = PhDefPresent[PhDefAux] ? PhDefCount[PhDefAux] : 0;
  NEPCoupling = PhDefPresent[PhDefCoupling] ? PhDefCount[PhDefCoupling] : 0;
  NXiNj = PhDefPresent[PhDefXiNj] ? PhDefCount[PhDefXiNj] : 0;
  NXiXj = PhDefPresent[PhDefXiXj] ? PhDefCount[PhDefXiXj] : 0;
  NOffDiagEPCoupling = PhDefPresent[PhDefBond] ? PhDefCount[PhDefBond] : 0;
  NPhononAnharmonic = PhDefPresent[PhDefAnharmonic] ? PhDefCount[PhDefAnharmonic] : 0;
  NPhononHistogram = PhDefPresent[PhDefHistogram] ? PhDefCount[PhDefHistogram] : 0;
  return 0;
}

void PhononBcastCounts(MPI_Comm comm) {
  int buf[10];

  buf[0] = NPhononMode;
  buf[1] = NPhononCoeff;
  buf[2] = NElePhProj;
  buf[3] = NElePhProjAux;
  buf[4] = NEPCoupling;
  buf[5] = NXiNj;
  buf[6] = NXiXj;
  buf[7] = NPhononHistogram;
  buf[8] = NPhononAnharmonic;
  buf[9] = NOffDiagEPCoupling;
  MPI_Bcast(buf, (int)(sizeof(buf) / sizeof(buf[0])), MPI_INT, 0, comm);
  MPI_Bcast(PhDefPresent, PhDefEnd, MPI_INT, 0, comm);
  MPI_Bcast(&DPhononSigma, 1, MPI_DOUBLE, 0, comm);
  NPhononMode = buf[0];
  NPhononCoeff = buf[1];
  NElePhProj = buf[2];
  NElePhProjAux = buf[3];
  NEPCoupling = buf[4];
  NXiNj = buf[5];
  NXiXj = buf[6];
  NPhononHistogram = buf[7];
  NPhononAnharmonic = buf[8];
  NOffDiagEPCoupling = buf[9];
  NPhononPara = NPhononCoeff + NElePhProj + NElePhProjAux;
}

/*-----------------------------------------------------------------
 * combinations that the phonon code does not support
 *-----------------------------------------------------------------*/
static int PhononUnsupported(int rank, const char *setting, const char *reason) {
  if (rank == 0) {
    fprintf(stderr, "Error: electron-phonon coupling does not support %s: %s\n",
            setting, reason);
  }
  return 1;
}

/* Called on every rank after the sizes and modes are known.
 * Returns the number of unsupported settings. */
int PhononCheckSupported(int rank) {
  int n = 0;

  if (NPhononMode == 0) return 0;

  if (AllComplexFlag != 0)
    n += PhononUnsupported(rank, "complex variational parameters",
                           "the phonon code is real only.");
  if (iFlgOrbitalGeneral != 0)
    n += PhononUnsupported(rank, "OrbitalGeneral / OrbitalParallel (FSZ)",
                           "only the Sz-conserving anti-parallel orbital is connected.");
  if (FlagGrandCanonical != 0)
    n += PhononUnsupported(rank, "NGrandCanonical != 0",
                           "the grand-canonical sampler has no phonon update.");
  if (NBackFlowIdx != 0 || NProjBF != 0)
    n += PhononUnsupported(rank, "BackFlow", "the BackFlow sampler has no phonon update.");
  if (FlagRBM != 0)
    n += PhononUnsupported(rank, "RBM", "not connected.");
  if (NTwist > 0)
    n += PhononUnsupported(rank, "Twist", "not connected.");
  if (FlagOptTrans > 0)
    n += PhononUnsupported(rank, "OptTrans optimization", "not connected.");
  if (NExUpdatePath != 0 && NExUpdatePath != 1)
    n += PhononUnsupported(rank, "NExUpdatePath other than 0 or 1",
                           "only the hopping and exchange updates carry the phonon factor.");
  if (FlagUpdateWeight != 0)
    n += PhononUnsupported(rank, "InUpdateWeight", "not connected.");
  if (NLanczosMode != 0 || FlagLsExplicit != 0 || DLanczosGuideEps > 0.0)
    n += PhononUnsupported(rank, "the Lanczos step (NLanczosMode, LsTrans, LsInterAll, DLanczosGuideEps)",
                           "the Lanczos estimators have no phonon part.");
  if (NLocSpn != 0)
    n += PhononUnsupported(rank, "local spins", "all sites must be itinerant.");
  if (NExchangeCoupling != 0 || NPairHopping != 0 || NInterAll != 0 ||
      NNBodyInterAll != 0 || NAnomalousTerm != 0)
    n += PhononUnsupported(rank, "Exchange, PairHop, InterAll, NBodyInterAll or AnomalousTerm",
                           "the electron interaction must be of the density type "
                           "(CoulombIntra, CoulombInter, Hund).");
  if (NNBodyG != 0 || NAnomalousG != 0)
    n += PhononUnsupported(rank, "NBodyG or AnomalousG", "not connected.");
  if (NVMCCalMode != 0 && NVMCCalMode != 1)
    n += PhononUnsupported(rank, "NVMCCalMode other than 0 or 1", "not connected.");
  /* Supported without a check here:
   * - NSplitSize > 1. The ranks that share one Markov chain start from the
   *   same random seed and update the phonon coordinates without
   *   communication. PhononSamplerEnd() checks their final coordinates.
   *   The split tests additionally compare every saved sample.
   * - SR-CG (NSRCG 1, 2). The derivatives of the phonon parameters are
   *   written to the SR buffer before it is copied to the stored-O array that
   *   the CG solver works on.
   * - reweight 1. The weight stored with a sample and the weight recomputed
   *   in the measurement both leave out the phonon factor, so their ratio is
   *   1 up to rounding for the parameters the sample was drawn with. */
#ifdef _pf_block_update
  n += PhononUnsupported(rank, "the blocked Pfaffian update build",
                         "the blocked update is not connected to the phonon factor.");
#endif
  if ((long long)NVMCInterval * (long long)NPhononMode > INT_MAX) {
    n += PhononUnsupported(rank, "this NVMCInterval",
                           "NVMCInterval times the number of modes overflows.");
  }
  if (NVMCCalMode == 0) {
    /* setmemory.c sizes the SR buffers with int arithmetic; the phonon
     * parameters bring NPara closer to the limit. */
    const long long size = (long long)NPara + 1;
    if ((NSRCG == 0 && 2 * size > INT_MAX / (2 * size + 2)) ||
        (NSRCG != 0 && 8 * size > INT_MAX) ||
        ((NSRCG != 0 || NStoreO != 0) && size * NVMCSample > INT_MAX) ||
        (long long)NSROptItrSmp * ((long long)NPara + 2) > INT_MAX) {
      n += PhononUnsupported(rank, "this number of variational parameters and samples",
                             "the size of an SR buffer does not fit in an int.");
    }
  }
  return n;
}

/*-----------------------------------------------------------------
 * second pass: the rows
 *-----------------------------------------------------------------*/
static void PhononFreeStage(void) {
  free(PhStageBondIdx); PhStageBondIdx = NULL;
  free(PhStageBondH); PhStageBondH = NULL;
  free(PhStageAnhDisp); PhStageAnhDisp = NULL;
  free(PhStageAnhCoef); PhStageAnhCoef = NULL;
  free(PhStageNMax); PhStageNMax = NULL;
  free(PhStageCoupling); PhStageCoupling = NULL;
  free(PhStageAlphaIdx); PhStageAlphaIdx = NULL;
  free(PhStageBetaIdx); PhStageBetaIdx = NULL;
  free(PhStageOmega); PhStageOmega = NULL;
  free(PhStageFT); PhStageFT = NULL;
  free(PhStageCouplingVal); PhStageCouplingVal = NULL;
  free(PhStageShift); PhStageShift = NULL;
  free(PhStageCoeffMode); PhStageCoeffMode = NULL;
  free(PhStageCoeffN); PhStageCoeffN = NULL;
}

static void *PhononStageAlloc(size_t count, size_t size) {
  if (size && count > (size_t)-1 / size) return NULL;
  return calloc(count > 0 ? count : 1, size);
}

/* Allocate the staging tables on every rank. Returns 0 on success. */
int PhononAllocDef(void) {
  const size_t nMode = (size_t)NPhononMode;
  const size_t nPair = (size_t)Nsite * nMode;
  size_t i;

  if (NPhononMode == 0) return 0;
  /* The mode limit (32767) bounds the pair counts and broadcast lengths. */
  if (NPhononHistogram < 0 || NPhononHistogram > NPhononMode) return 1;
  if (NPhononAnharmonic < 0 || NPhononAnharmonic > NPhononMode) return 1;
  if (NOffDiagEPCoupling < 0 ||
      NOffDiagEPCoupling > PhononBondLimit(Nsite, NPhononMode)) return 1;
  if (NOffDiagEPCoupling > 0) {
    PhStageBondIdx = PhononStageAlloc(4 * (size_t)NOffDiagEPCoupling, sizeof(int));
    PhStageBondH = PhononStageAlloc((size_t)NOffDiagEPCoupling, sizeof(double));
  }
  if (NPhononAnharmonic > 0) {
    PhStageAnhDisp = PhononStageAlloc((size_t)NPhononAnharmonic, sizeof(int));
    PhStageAnhCoef = PhononStageAlloc(2 * (size_t)NPhononAnharmonic, sizeof(double));
  }
  if (NPhononHistogram > 0) {
    size_t count = 2 * (size_t)NPhononHistogram;
    PhHistIdx = (int *)PhononStageAlloc(count, sizeof(int));
    PhHistRange = (double *)PhononStageAlloc(count, sizeof(double));
  }
  PhStageNMax = (int *)PhononStageAlloc(nMode, sizeof(int));
  PhStageCoupling = (int *)PhononStageAlloc(2 * (size_t)NEPCoupling, sizeof(int));
  PhStageAlphaIdx = (int *)PhononStageAlloc(nPair, sizeof(int));
  PhStageBetaIdx = (int *)PhononStageAlloc(nMode, sizeof(int));
  PhStageOmega = (double *)PhononStageAlloc(nMode, sizeof(double));
  PhStageFT = (double *)PhononStageAlloc(nMode * nMode, sizeof(double));
  PhStageCouplingVal = (double *)PhononStageAlloc((size_t)NEPCoupling, sizeof(double));
  PhStageShift = (double *)PhononStageAlloc(nMode, sizeof(double));
  PhStageCoeffMode = (int *)PhononStageAlloc((size_t)NPhononCoeff, sizeof(int));
  PhStageCoeffN = (int *)PhononStageAlloc((size_t)NPhononCoeff, sizeof(int));
  XiNjIdx = (int *)PhononStageAlloc(2 * (size_t)NXiNj, sizeof(int));
  XiXjIdx = (int *)PhononStageAlloc(2 * (size_t)NXiXj, sizeof(int));
  if (PhStageNMax == NULL || PhStageCoupling == NULL || PhStageAlphaIdx == NULL ||
      PhStageBetaIdx == NULL || PhStageOmega == NULL || PhStageFT == NULL ||
      PhStageCouplingVal == NULL || PhStageShift == NULL ||
      PhStageCoeffMode == NULL || PhStageCoeffN == NULL || XiNjIdx == NULL ||
      XiXjIdx == NULL ||
      (NOffDiagEPCoupling > 0 && (PhStageBondIdx == NULL || PhStageBondH == NULL)) ||
      (NPhononAnharmonic > 0 && (PhStageAnhDisp == NULL || PhStageAnhCoef == NULL)) ||
      (NPhononHistogram > 0 && (PhHistIdx == NULL || PhHistRange == NULL))) {
    free(PhHistIdx); PhHistIdx = NULL;
    free(PhHistRange); PhHistRange = NULL;
    PhononFreeStage();
    return 1;
  }
  /* markers of rows that were not given */
  for (i = 0; i < nMode; i++) {
    PhStageOmega[i] = -1.0;
    PhStageBetaIdx[i] = -1;
    PhStageNMax[i] = -1;
  }
  for (i = 0; i < nPair; i++) PhStageAlphaIdx[i] = -1;
  for (i = 0; i < (size_t)NPhononCoeff; i++) PhStageCoeffMode[i] = -1;
  for (i = 0; i < 2 * (size_t)NXiNj; i++) XiNjIdx[i] = -1;
  for (i = 0; i < 2 * (size_t)NXiXj; i++) XiXjIdx[i] = -1;
  return 0;
}

/* Sort a copy for duplicate detection. Keep the evaluation order unchanged. */
typedef struct {
  int index[4], row;
} PhononBondKey;

static int PhononCompareBondKeys(const void *left, const void *right) {
  const PhononBondKey *a = left, *b = right;
  int k;
  for (k = 0; k < 4; k++) {
    if (a->index[k] < b->index[k]) return -1;
    if (a->index[k] > b->index[k]) return 1;
  }
  return 0;
}

static int PhononReadBonds(FILE *fp, const char *file) {
  const int n = NOffDiagEPCoupling;
  PhononBondKey *keys = PhononStageAlloc((size_t)n, sizeof(*keys));
  int row, info = 0;
  if (keys == NULL) return PhononDefError(file, "memory allocation failed.");
  for (row = 0; row < n && info == 0; row++) {
    int *iv = keys[row].index;
    keys[row].row = row;
    if (PhononReadRow(fp, file, row, 4, iv, 1, PhStageBondH + row) != 0) info = 1;
    else if (iv[0] < 0 || iv[0] >= Nsite || iv[1] < 0 || iv[1] >= Nsite)
      info = PhononRowError(file, row, "the site index is out of range.");
    else if (iv[0] >= iv[1])
      info = PhononRowError(file, row,
          "each row includes both directions. Write the bond once with i < j.");
    else if (iv[2] != 0 && iv[2] != 1)
      info = PhononRowError(file, row, "spin must be 0 or 1.");
    else if (iv[3] < 0 || iv[3] >= NPhononMode)
      info = PhononRowError(file, row, "the displacement index is out of range.");
    else memcpy(PhStageBondIdx + 4 * row, iv, sizeof(keys[row].index));
  }
  if (info == 0) {
    qsort(keys, (size_t)n, sizeof(*keys), PhononCompareBondKeys);
    for (row = 1; row < n; row++) {
      if (PhononCompareBondKeys(keys + row - 1, keys + row) == 0) {
        int a = keys[row - 1].row, b = keys[row].row;
        info = PhononRowError(file, a > b ? a : b, "duplicate (i, j, spin, disp).");
        break;
      }
    }
  }
  free(keys);
  return info;
}

/* Read the rows of one phonon file (group root). The file is positioned
 * after the header. Returns 0 on success. */
int PhononReadDef(int iKWidx, FILE *fp, const char *defname, int *optFlag,
                  int *countIdx) {
  const int slot = PhononDefSlot(iKWidx);
  const int nMode = NPhononMode;
  const int paraStart = NPara - NPhononPara;
  unsigned char *seen = NULL;
  int iv[3], row, info = 0;
  double dv[2];

  if (slot < 0 || slot >= PhDefTableEnd || nMode == 0) return 0;
  /* The optimization flags below are written at paraStart. A count that was
   * not set on this rank must stop here instead of writing past OptFlag. */
  if (NPhononPara != NPhononCoeff + NElePhProj + NElePhProjAux || paraStart < 0) {
    return PhononDefError(defname, "internal error: the number of phonon parameters is not set.");
  }

  switch (slot) {
    case PhDefOmega:
      for (row = 0; row < nMode && info == 0; row++) {
        if (PhononReadRow(fp, defname, row, 1, iv, 1, dv) != 0) info = 1;
        else if (iv[0] < 0 || iv[0] >= nMode)
          info = PhononRowError(defname, row, "the mode index is out of range.");
        else if (PhStageOmega[iv[0]] > 0.0)
          info = PhononRowError(defname, row, "the mode is given twice.");
        else if (!(dv[0] > 0.0))
          info = PhononRowError(defname, row, "the frequency must be positive.");
        else PhStageOmega[iv[0]] = dv[0];
      }
      break;

    case PhDefFT:
      seen = (unsigned char *)calloc((size_t)nMode * (size_t)nMode, 1);
      if (seen == NULL) { info = PhononDefError(defname, "memory allocation failed."); break; }
      for (row = 0; row < nMode * nMode && info == 0; row++) {
        if (PhononReadRow(fp, defname, row, 2, iv, 1, dv) != 0) info = 1;
        else if (iv[0] < 0 || iv[0] >= nMode || iv[1] < 0 || iv[1] >= nMode)
          info = PhononRowError(defname, row, "the mode or displacement index is out of range.");
        else if (seen[iv[0] * nMode + iv[1]])
          info = PhononRowError(defname, row, "the (mode, disp) pair is given twice.");
        else {
          seen[iv[0] * nMode + iv[1]] = 1;
          PhStageFT[iv[0] * nMode + iv[1]] = dv[0];
        }
      }
      break;

    case PhDefCoeff:
      for (row = 0; row < NPhononCoeff && info == 0; row++) {
        if (PhononReadRow(fp, defname, row, 3, iv, 0, NULL) != 0) info = 1;
        else if (iv[0] < 0 || iv[0] >= nMode)
          info = PhononRowError(defname, row, "the mode index is out of range.");
        else if (iv[1] < 0 || iv[1] >= NPhononCoeff)
          info = PhononRowError(defname, row, "the Hermite order n is out of range.");
        else if (iv[2] < 0 || iv[2] >= NPhononCoeff)
          info = PhononRowError(defname, row, "the coefficient index is out of range.");
        else if (PhStageCoeffMode[iv[2]] >= 0)
          info = PhononRowError(defname, row, "the coefficient index is given twice.");
        else {
          PhStageCoeffMode[iv[2]] = iv[0];
          PhStageCoeffN[iv[2]] = iv[1];
        }
      }
      if (info == 0) {
        info = PhononReadOptFlag(fp, defname, NPhononCoeff, NPhononCoeff,
                                 paraStart, optFlag);
      }
      if (info == 0) *countIdx += NPhononCoeff;
      break;

    case PhDefCoupling:
      seen = (unsigned char *)calloc((size_t)nMode * (size_t)Nsite, 1);
      if (seen == NULL) { info = PhononDefError(defname, "memory allocation failed."); break; }
      for (row = 0; row < NEPCoupling && info == 0; row++) {
        if (PhononReadRow(fp, defname, row, 2, iv, 1, dv) != 0) info = 1;
        else if (iv[0] < 0 || iv[0] >= nMode)
          info = PhononRowError(defname, row, "the displacement index is out of range.");
        else if (iv[1] < 0 || iv[1] >= Nsite)
          info = PhononRowError(defname, row, "the site index is out of range.");
        else if (seen[iv[0] * Nsite + iv[1]])
          info = PhononRowError(defname, row, "the (disp, site) pair is given twice.");
        else {
          seen[iv[0] * Nsite + iv[1]] = 1;
          PhStageCoupling[2 * row] = iv[0];
          PhStageCoupling[2 * row + 1] = iv[1];
          PhStageCouplingVal[row] = dv[0];
        }
      }
      break;

    case PhDefShift:
      seen = (unsigned char *)calloc((size_t)nMode, 1);
      if (seen == NULL) { info = PhononDefError(defname, "memory allocation failed."); break; }
      for (row = 0; row < nMode && info == 0; row++) {
        if (PhononReadRow(fp, defname, row, 1, iv, 1, dv) != 0) info = 1;
        else if (iv[0] < 0 || iv[0] >= nMode)
          info = PhononRowError(defname, row, "the displacement index is out of range.");
        else if (seen[iv[0]])
          info = PhononRowError(defname, row, "the displacement is given twice.");
        else {
          seen[iv[0]] = 1;
          PhStageShift[iv[0]] = dv[0];
        }
      }
      break;

    case PhDefProj:
      for (row = 0; row < Nsite * nMode && info == 0; row++) {
        if (PhononReadRow(fp, defname, row, 3, iv, 0, NULL) != 0) info = 1;
        else if (iv[0] < 0 || iv[0] >= Nsite)
          info = PhononRowError(defname, row, "the site index is out of range.");
        else if (iv[1] < 0 || iv[1] >= nMode)
          info = PhononRowError(defname, row, "the displacement index is out of range.");
        else if (iv[2] < 0 || iv[2] >= NElePhProj)
          info = PhononRowError(defname, row, "the parameter index is out of range.");
        else if (PhStageAlphaIdx[iv[0] * nMode + iv[1]] >= 0)
          info = PhononRowError(defname, row, "the (site, disp) pair is given twice.");
        else PhStageAlphaIdx[iv[0] * nMode + iv[1]] = iv[2];
      }
      if (info == 0) {
        info = PhononReadOptFlag(fp, defname, Nsite * nMode, NElePhProj,
                                 paraStart + NPhononCoeff, optFlag);
      }
      if (info == 0) *countIdx += NElePhProj;
      break;

    case PhDefAux:
      for (row = 0; row < nMode && info == 0; row++) {
        if (PhononReadRow(fp, defname, row, 2, iv, 0, NULL) != 0) info = 1;
        else if (iv[0] < 0 || iv[0] >= nMode)
          info = PhononRowError(defname, row, "the displacement index is out of range.");
        else if (iv[1] < 0 || iv[1] >= NElePhProjAux)
          info = PhononRowError(defname, row, "the parameter index is out of range.");
        else if (PhStageBetaIdx[iv[0]] >= 0)
          info = PhononRowError(defname, row, "the displacement is given twice.");
        else PhStageBetaIdx[iv[0]] = iv[1];
      }
      if (info == 0) {
        info = PhononReadOptFlag(fp, defname, nMode, NElePhProjAux,
                                 paraStart + NPhononCoeff + NElePhProj, optFlag);
      }
      if (info == 0) *countIdx += NElePhProjAux;
      break;

    case PhDefBond:
      info = PhononReadBonds(fp, defname);
      break;

    case PhDefAnharmonic:
      seen = (unsigned char *)calloc((size_t)nMode, 1);
      if (seen == NULL) { info = PhononDefError(defname, "memory allocation failed."); break; }
      for (row = 0; row < NPhononAnharmonic && info == 0; row++) {
        if (PhononReadRow(fp, defname, row, 1, iv, 2, dv) != 0) info = 1;
        else if (iv[0] < 0 || iv[0] >= nMode)
          info = PhononRowError(defname, row, "the displacement index is out of range.");
        else if (seen[iv[0]])
          info = PhononRowError(defname, row, "the displacement is given twice.");
        else if (dv[1] < 0.0 || (dv[1] == 0.0 && dv[0] < 0.0))
          info = PhononRowError(defname, row,
              "PhononAnharmonic requires b >= 0 and b > 0 when delta_a < 0.");
        else {
          seen[iv[0]] = 1;
          PhStageAnhDisp[row] = iv[0];
          PhStageAnhCoef[2 * row] = dv[0];
          PhStageAnhCoef[2 * row + 1] = dv[1];
        }
      }
      break;

    case PhDefHistogram: {
      int length = 0;
      seen = (unsigned char *)calloc((size_t)nMode, 1);
      if (seen == NULL) { info = PhononDefError(defname, "memory allocation failed."); break; }
      for (row = 0; row < NPhononHistogram && info == 0; row++) {
        if (PhononReadRow(fp, defname, row, 2, iv, 2, dv) != 0) info = 1;
        else if (iv[0] < 0 || iv[0] >= nMode)
          info = PhononRowError(defname, row, "the displacement index is out of range.");
        else if (seen[iv[0]])
          info = PhononRowError(defname, row, "the displacement is given twice.");
        else if ((length = PhononHistogramSize(length, iv[1])) < 0)
          info = PhononRowError(defname, row,
              "PhononHistogram needs positive bin counts and at most 1048576 cells including tails.");
        else if (PhononHistogramEdges(iv[1], dv[0], dv[1], NULL) != 0)
          info = PhononRowError(defname, row,
              "PhononHistogram needs increasing edges with finite widths and inverse widths.");
        else {
          seen[iv[0]] = 1;
          PhHistIdx[2 * row] = iv[0];
          PhHistIdx[2 * row + 1] = iv[1];
          PhHistRange[2 * row] = dv[0];
          PhHistRange[2 * row + 1] = dv[1];
        }
      }
      break;
    }

    case PhDefXiNj:
      for (row = 0; row < NXiNj && info == 0; row++) {
        if (PhononReadRow(fp, defname, row, 3, iv, 0, NULL) != 0) info = 1;
        else if (iv[0] < 0 || iv[0] >= NXiNj)
          info = PhononRowError(defname, row, "the output index is out of range.");
        else if (XiNjIdx[2 * iv[0]] >= 0)
          info = PhononRowError(defname, row, "the output index is given twice.");
        else if (iv[1] < 0 || iv[1] >= nMode)
          info = PhononRowError(defname, row, "the displacement index is out of range.");
        else if (iv[2] < 0 || iv[2] >= Nsite)
          info = PhononRowError(defname, row, "the site index is out of range.");
        else {
          XiNjIdx[2 * iv[0]] = iv[1];
          XiNjIdx[2 * iv[0] + 1] = iv[2];
        }
      }
      break;

    case PhDefXiXj:
      for (row = 0; row < NXiXj && info == 0; row++) {
        if (PhononReadRow(fp, defname, row, 3, iv, 0, NULL) != 0) info = 1;
        else if (iv[0] < 0 || iv[0] >= NXiXj)
          info = PhononRowError(defname, row, "the output index is out of range.");
        else if (XiXjIdx[2 * iv[0]] >= 0)
          info = PhononRowError(defname, row, "the output index is given twice.");
        else if (iv[1] < 0 || iv[1] >= nMode || iv[2] < 0 || iv[2] >= nMode)
          info = PhononRowError(defname, row, "the displacement index is out of range.");
        else {
          XiXjIdx[2 * iv[0]] = iv[1];
          XiXjIdx[2 * iv[0] + 1] = iv[2];
        }
      }
      break;

    default:
      break;
  }
  free(seen);
  if (info == 0) info = PhononExpectEnd(fp, defname);
  if (info == 0) PhDefDone[slot] = 1;
  return info;
}

/* Checks that need all files (group root). Returns 0 on success. */
int PhononFinishDef(void) {
  const int nMode = NPhononMode;
  unsigned char *used = NULL;
  int *offset = NULL;
  int slot, i, k, n, info = 0;

  if (nMode == 0) return 0;

  for (slot = 0; slot < PhDefTableEnd; slot++) {
    if (PhDefPresent[slot] && !PhDefDone[slot]) {
      fprintf(stderr, "Error: the definition of %s is incomplete.\n", PhDefName[slot]);
      info = 1;
    }
  }
  if (info != 0) return 1;

  /* PhononCoeff: each mode lists n = 0..nMax (nMax >= 1) without gaps, and
   * idx = offset[mode] + n with the modes in increasing order. */
  for (i = 0; i < NPhononCoeff; i++) {
    k = PhStageCoeffMode[i];
    if (PhStageCoeffN[i] > PhStageNMax[k]) PhStageNMax[k] = PhStageCoeffN[i];
  }
  offset = (int *)calloc((size_t)nMode + 1, sizeof(int));
  if (offset == NULL) return PhononDefError("PhononCoeff", "memory allocation failed.");
  for (k = 0; k < nMode && info == 0; k++) {
    /* in long long: with gaps in n the sum can exceed the number of rows */
    const long long next = (long long)offset[k] + (long long)PhStageNMax[k] + 1;
    if (PhStageNMax[k] < 1) {
      fprintf(stderr,
              "Error: PhononCoeff must give n=0 and n=1 at least for mode %d "
              "(use a zero coefficient of n=1 for a pure Gaussian).\n", k);
      info = 1;
    } else if (next > (long long)NPhononCoeff) {
      fprintf(stderr,
              "Error: PhononCoeff lists %d coefficients, but the highest orders "
              "of modes 0 to %d already need %lld. Every n from 0 to the highest "
              "order must appear once for each mode.\n", NPhononCoeff, k, next);
      info = 1;
    } else {
      offset[k + 1] = (int)next;
    }
  }
  if (info == 0 && offset[nMode] != NPhononCoeff) {
    fprintf(stderr,
            "Error: PhononCoeff lists %d coefficients, but the highest orders "
            "of the modes need %d. Every n from 0 to the highest order must "
            "appear once for each mode.\n", NPhononCoeff, offset[nMode]);
    info = 1;
  }
  for (i = 0; i < NPhononCoeff && info == 0; i++) {
    k = PhStageCoeffMode[i];
    n = PhStageCoeffN[i];
    if (i != offset[k] + n) {
      fprintf(stderr,
              "Error: PhononCoeff index %d is assigned to (mode %d, n %d); "
              "the index of that pair must be %d (modes in increasing order, "
              "n from 0).\n", i, k, n, offset[k] + n);
      info = 1;
    }
  }
  free(offset);
  if (info != 0) return 1;

  /* The proposals must reach the whole support of the highest Hermite
   * function; a narrower width leaves part of the distribution unsampled
   * however long the run is. */
  {
    int nMaxAll = 1;
    double sigmaMin;
    for (k = 0; k < nMode; k++) {
      if (PhStageNMax[k] > nMaxAll) nMaxAll = PhStageNMax[k];
    }
    sigmaMin = PhononSigmaMinForOrder(nMaxAll);
    if (DPhononSigma < sigmaMin) {
      fprintf(stderr,
              "Error: DPhononSigma = %.17g is too small. Proposals reach %.4g*DPhononSigma "
              "from their centre, and the Hermite functions up to order %d need a reach "
              "of %.4g. Set DPhononSigma >= %.17g in the ModPara file.\n",
              DPhononSigma, PHONON_PROPOSAL_REACH, nMaxAll,
              sigmaMin * PHONON_PROPOSAL_REACH, sigmaMin);
      return 1;
    }
  }

  if (PhDefPresent[PhDefProj]) {
    used = (unsigned char *)calloc((size_t)NElePhProj, 1);
    if (used == NULL) return PhononDefError("ElePhProj", "memory allocation failed.");
    for (i = 0; i < Nsite * nMode; i++) used[PhStageAlphaIdx[i]] = 1;
    for (i = 0; i < NElePhProj; i++) {
      if (!used[i]) {
        fprintf(stderr, "Error: ElePhProj parameter %d is not used by any (site, disp) pair.\n", i);
        info = 1;
      }
    }
    free(used);
  }
  if (PhDefPresent[PhDefAux]) {
    used = (unsigned char *)calloc((size_t)NElePhProjAux, 1);
    if (used == NULL) return PhononDefError("ElePhProjAux", "memory allocation failed.");
    for (i = 0; i < nMode; i++) used[PhStageBetaIdx[i]] = 1;
    for (i = 0; i < NElePhProjAux; i++) {
      if (!used[i]) {
        fprintf(stderr, "Error: ElePhProjAux parameter %d is not used by any displacement.\n", i);
        info = 1;
      }
    }
    free(used);
  }

  /* The electron-phonon factor is attached to spin-conserving hops only. */
  for (i = 0; i < NTransfer; i++) {
    if (Transfer[i][1] != Transfer[i][3]) {
      fprintf(stderr,
              "Error: Trans row %d flips the spin; electron-phonon coupling "
              "requires spin-conserving Trans.\n", i);
      info = 1;
      break;
    }
  }
  return info;
}

/* Send the tables to all ranks and build the model. Returns 0 on success. */
int PhononBcastDef(MPI_Comm comm) {
  const int nMode = NPhononMode;
  int i, k, info;

  if (nMode == 0) return 0;

  MPI_Bcast(PhStageNMax, nMode, MPI_INT, 0, comm);
  MPI_Bcast(PhStageCoupling, 2 * NEPCoupling, MPI_INT, 0, comm);
  MPI_Bcast(PhStageAlphaIdx, Nsite * nMode, MPI_INT, 0, comm);
  MPI_Bcast(PhStageBetaIdx, nMode, MPI_INT, 0, comm);
  MPI_Bcast(XiNjIdx, 2 * NXiNj, MPI_INT, 0, comm);
  MPI_Bcast(XiXjIdx, 2 * NXiXj, MPI_INT, 0, comm);
  if (NPhononHistogram > 0) {
    int length = 0;
    MPI_Bcast(PhHistIdx, 2 * NPhononHistogram, MPI_INT, 0, comm);
    MPI_Bcast(PhHistRange, 2 * NPhononHistogram, MPI_DOUBLE, 0, comm);
    for (i = 0; i < NPhononHistogram; i++) {
      length = PhononHistogramSize(length, PhHistIdx[2 * i + 1]);
      if (length < 0 || PhHistIdx[2 * i] < 0 || PhHistIdx[2 * i] >= nMode) return 1;
    }
  }
  if (NPhononAnharmonic > 0) {
    MPI_Bcast(PhStageAnhDisp, NPhononAnharmonic, MPI_INT, 0, comm);
    MPI_Bcast(PhStageAnhCoef, 2 * NPhononAnharmonic, MPI_DOUBLE, 0, comm);
  }
  if (NOffDiagEPCoupling > 0) {
    MPI_Bcast(PhStageBondIdx, 4 * NOffDiagEPCoupling, MPI_INT, 0, comm);
    MPI_Bcast(PhStageBondH, NOffDiagEPCoupling, MPI_DOUBLE, 0, comm);
  }
  MPI_Bcast(PhStageOmega, nMode, MPI_DOUBLE, 0, comm);
  MPI_Bcast(PhStageFT, nMode * nMode, MPI_DOUBLE, 0, comm);
  MPI_Bcast(PhStageCouplingVal, NEPCoupling, MPI_DOUBLE, 0, comm);
  MPI_Bcast(PhStageShift, nMode, MPI_DOUBLE, 0, comm);

  info = PhononModelAlloc(&PhModel, Nsite, nMode, PhStageNMax, NElePhProj,
                          NElePhProjAux, NEPCoupling);
  if (info == 0 && PhModel.nCoeff != NPhononCoeff) info = 1;
  if (info == 0) info = PhononAllocAnharmonic(&PhModel, NPhononAnharmonic);
  if (info == 0) info = PhononAllocBonds(&PhModel, NOffDiagEPCoupling);
  if (info != 0) PhononModelFree(&PhModel);
  if (info == 0) {
    for (k = 0; k < nMode; k++) {
      PhModel.omega[k] = PhStageOmega[k];
      PhModel.shift[k] = PhStageShift[k];
      PhModel.betaIdx[k] = PhStageBetaIdx[k];
    }
    for (i = 0; i < nMode * nMode; i++) PhModel.ft[i] = PhStageFT[i];
    for (i = 0; i < Nsite * nMode; i++) PhModel.alphaIdx[i] = PhStageAlphaIdx[i];
    for (i = 0; i < NOffDiagEPCoupling; i++) {
      PhononBond *bond = &PhModel.bond[i];
      bond->i = PhStageBondIdx[4 * i];
      bond->j = PhStageBondIdx[4 * i + 1];
      bond->spin = PhStageBondIdx[4 * i + 2];
      bond->disp = PhStageBondIdx[4 * i + 3];
      bond->h = PhStageBondH[i];
    }
    for (i = 0; i < NPhononAnharmonic; i++) {
      PhModel.anharmonic[i].disp = PhStageAnhDisp[i];
      PhModel.anharmonic[i].deltaA = PhStageAnhCoef[2 * i];
      PhModel.anharmonic[i].b = PhStageAnhCoef[2 * i + 1];
    }
    for (i = 0; i < NEPCoupling; i++) {
      PhModel.couplingDisp[i] = PhStageCoupling[2 * i];
      PhModel.couplingSite[i] = PhStageCoupling[2 * i + 1];
      PhModel.couplingVal[i] = PhStageCouplingVal[i];
    }
  }
  PhononFreeStage();
  return info;
}

/*-----------------------------------------------------------------
 * initial values of the phonon parameters (group root)
 *-----------------------------------------------------------------*/
/* Read the rows of InPhononCoeff or InElePhProj and store the values in
 * Para. The file is positioned after the header; headerCount is the count
 * in the header. Every index must be given once. Para is changed only when
 * the whole file is valid. Returns 0 on success. */
int PhononReadInput(int iKWidx, FILE *fp, const char *defname, int headerCount) {
  const int slot = PhononDefSlot(iKWidx);
  double *value = NULL;
  unsigned char *seen = NULL;
  double dv[2];
  int iv[1], count, offset, row, i, k, n, nonzero, info = 0;

  if (slot != PhDefInCoeff && slot != PhDefInProj) return 0;
  fprintf(stdout, "Read %s File. \n", PhDefName[slot]);
  if (NPhononMode == 0 || NPara < NPhononPara ||
      NPhononPara != NPhononCoeff + NElePhProj + NElePhProjAux) {
    return PhononDefError(defname, "internal error: the number of phonon parameters is not set.");
  }
  if (slot == PhDefInCoeff) {
    count = NPhononCoeff;
    offset = NPara - NPhononPara;
  } else {
    count = NElePhProj + NElePhProjAux;
    offset = NPara - NPhononPara + NPhononCoeff;
  }
  if (headerCount != count) {
    fprintf(stderr, "Error in %s: %s expects %d parameters, got %d.\n",
            defname, PhDefName[slot], count, headerCount);
    return 1;
  }

  value = (double *)calloc((size_t)(count > 0 ? count : 1), sizeof(double));
  seen = (unsigned char *)calloc((size_t)(count > 0 ? count : 1), 1);
  if (value == NULL || seen == NULL) {
    free(value);
    free(seen);
    return PhononDefError(defname, "memory allocation failed.");
  }
  for (row = 0; row < count && info == 0; row++) {
    if (PhononReadRow(fp, defname, row, 1, iv, 2, dv) != 0) info = 1;
    else if (iv[0] < 0 || iv[0] >= count)
      info = PhononRowError(defname, row, "the parameter index is out of range.");
    else if (seen[iv[0]])
      info = PhononRowError(defname, row, "the parameter index is given twice.");
    else if (dv[1] != 0.0)
      info = PhononRowError(defname, row, "the imaginary part must be zero.");
    else {
      seen[iv[0]] = 1;
      value[iv[0]] = dv[0];
    }
  }
  if (info == 0) info = PhononExpectEnd(fp, defname);
  if (info == 0 && slot == PhDefInCoeff) {
    for (k = 0; k < NPhononMode; k++) {
      nonzero = 0;
      for (n = 0; n <= PhModel.nMax[k]; n++) {
        if (value[PhModel.coeffOffset[k] + n] != 0.0) nonzero = 1;
      }
      if (!nonzero) {
        fprintf(stderr, "Error in %s: all Hermite coefficients of mode %d are zero.\n",
                defname, k);
        info = 1;
      }
    }
  }
  if (info == 0) {
    for (i = 0; i < count; i++) Para[offset + i] = value[i];
  }
  free(value);
  free(seen);
  return info;
}

#endif /* _SRC_PHONON_READDEF */
