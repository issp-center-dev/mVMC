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
 * Electron-phonon coupling: oscillator wave functions
 *-------------------------------------------------------------*/
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "phonon.h"

static void *phononCalloc(size_t count, size_t size) {
  /* calloc(0, ...) may return NULL; keep a valid pointer for empty blocks */
  return calloc(count > 0 ? count : 1, size);
}

/* Allocate a model. nMax[k] >= 1 for every mode. Returns 0 on success. */
int PhononModelAlloc(PhononModel *m, int nSite, int nMode, const int *nMax,
                     int nAlpha, int nBeta, int nCoupling) {
  int k;
  long long nCoeff = 0;

  memset(m, 0, sizeof(*m));
  if (nSite <= 0 || nMode <= 0 || nAlpha < 0 || nBeta < 0 || nCoupling < 0 ||
      nMax == NULL) {
    return 1;
  }
  for (k = 0; k < nMode; k++) {
    if (nMax[k] < 1) return 1;
    nCoeff += (long long)nMax[k] + 1;
    if (nCoeff > 0x3fffffff) return 1;
  }
  if ((long long)nSite * (long long)nMode > 0x3fffffff ||
      (long long)nMode * (long long)nMode > 0x3fffffff) {
    return 1;
  }

  m->nSite = nSite;
  m->nMode = nMode;
  m->nCoeff = (int)nCoeff;
  m->nAlpha = nAlpha;
  m->nBeta = nBeta;
  m->nCoupling = nCoupling;

  m->omega = (double *)phononCalloc((size_t)nMode, sizeof(double));
  m->ft = (double *)phononCalloc((size_t)nMode * (size_t)nMode, sizeof(double));
  m->nMax = (int *)phononCalloc((size_t)nMode, sizeof(int));
  m->coeffOffset = (int *)phononCalloc((size_t)nMode + 1, sizeof(int));
  m->couplingDisp = (int *)phononCalloc((size_t)nCoupling, sizeof(int));
  m->couplingSite = (int *)phononCalloc((size_t)nCoupling, sizeof(int));
  m->couplingVal = (double *)phononCalloc((size_t)nCoupling, sizeof(double));
  m->shift = (double *)phononCalloc((size_t)nMode, sizeof(double));
  m->alphaIdx = (int *)phononCalloc((size_t)nSite * (size_t)nMode, sizeof(int));
  m->betaIdx = (int *)phononCalloc((size_t)nMode, sizeof(int));
  m->coeff = (double *)phononCalloc((size_t)m->nCoeff, sizeof(double));
  m->alpha = (double *)phononCalloc((size_t)nAlpha, sizeof(double));
  m->beta = (double *)phononCalloc((size_t)nBeta, sizeof(double));
  m->alphaMode = (double *)phononCalloc((size_t)nSite * (size_t)nMode, sizeof(double));
  m->betaMode = (double *)phononCalloc((size_t)nMode, sizeof(double));
  if (m->omega == NULL || m->ft == NULL || m->nMax == NULL ||
      m->coeffOffset == NULL || m->couplingDisp == NULL ||
      m->couplingSite == NULL || m->couplingVal == NULL || m->shift == NULL ||
      m->alphaIdx == NULL || m->betaIdx == NULL || m->coeff == NULL ||
      m->alpha == NULL || m->beta == NULL || m->alphaMode == NULL ||
      m->betaMode == NULL) {
    PhononModelFree(m);
    return 1;
  }

  m->coeffOffset[0] = 0;
  for (k = 0; k < nMode; k++) {
    m->nMax[k] = nMax[k];
    m->coeffOffset[k + 1] = m->coeffOffset[k] + nMax[k] + 1;
    /* Gaussian ground state of every mode */
    m->coeff[m->coeffOffset[k]] = 1.0;
    m->betaIdx[k] = -1;
  }
  for (k = 0; k < nSite * nMode; k++) m->alphaIdx[k] = -1;
  return 0;
}

/* Optional sparse rows. The mode bound in PhononModelAlloc limits the
 * number of rows to 32767. A model owns at most one such table. */
int PhononAllocAnharmonic(PhononModel *m, int count) {
  if (count < 0 || count > m->nMode || m->anharmonic != NULL) return 1;
  if (count == 0) return 0;
  m->anharmonic = calloc((size_t)count, sizeof(*m->anharmonic));
  if (m->anharmonic == NULL) return 1;
  m->nAnharmonic = count;
  return 0;
}

/* Two spins per unordered site pair and displacement. Cap the count
 * before multiplying by the last factor, including for large dimensions. */
int PhononBondLimit(int nSite, int nMode) {
  const int cap = INT_MAX / 16;
  const long long pairs = (long long)nSite * nMode;
  if (nSite < 2 || nMode < 1) return 0;
  if (pairs > cap / (nSite - 1)) return cap;
  return (int)pairs * (nSite - 1);
}

int PhononAllocBonds(PhononModel *m, int count) {
  if (count < 0 || count > PhononBondLimit(m->nSite, m->nMode) || m->bond != NULL ||
      (size_t)count > (size_t)-1 / sizeof(*m->bond)) return 1;
  if (count == 0) return 0;
  m->bond = calloc((size_t)count, sizeof(*m->bond));
  if (m->bond == NULL) return 1;
  m->nBond = count;
  return 0;
}

void PhononModelFree(PhononModel *m) {
  free(m->bond);
  free(m->anharmonic);
  free(m->omega);
  free(m->ft);
  free(m->nMax);
  free(m->coeffOffset);
  free(m->couplingDisp);
  free(m->couplingSite);
  free(m->couplingVal);
  free(m->shift);
  free(m->alphaIdx);
  free(m->betaIdx);
  free(m->coeff);
  free(m->alpha);
  free(m->beta);
  free(m->alphaMode);
  free(m->betaMode);
  memset(m, 0, sizeof(*m));
}

int PhononStateAlloc(const PhononModel *m, PhononState *s) {
  memset(s, 0, sizeof(*s));
  s->q = (double *)phononCalloc((size_t)m->nMode, sizeof(double));
  s->x = (double *)phononCalloc((size_t)m->nMode, sizeof(double));
  s->poly = (double *)phononCalloc((size_t)m->nMode, sizeof(double));
  s->herm = (double *)phononCalloc((size_t)m->nCoeff, sizeof(double));
  s->a = (double *)phononCalloc((size_t)m->nMode, sizeof(double));
  s->v = (double *)phononCalloc((size_t)m->nSite, sizeof(double));
  if (s->q == NULL || s->x == NULL || s->poly == NULL || s->herm == NULL ||
      s->a == NULL || s->v == NULL) {
    PhononStateFree(s);
    return 1;
  }
  return 0;
}

void PhononStateFree(PhononState *s) {
  free(s->q);
  free(s->x);
  free(s->poly);
  free(s->herm);
  free(s->a);
  free(s->v);
  memset(s, 0, sizeof(*s));
}

/* herm[n] = Ht_n(q) = H_n(q)/sqrt(2^n n!) for n = 0..nMax (nMax >= 1).
 * Recurrence: sqrt(n) Ht_n = sqrt(2) q Ht_{n-1} - sqrt(n-1) Ht_{n-2}. */
void PhononHermite(double q, int nMax, double *herm) {
  const double sqrt2q = sqrt(2.0) * q;
  int n;

  herm[0] = 1.0;
  herm[1] = sqrt2q;
  for (n = 2; n <= nMax; n++) {
    herm[n] = (sqrt2q * herm[n - 1] - sqrt((double)(n - 1)) * herm[n - 2]) /
              sqrt((double)n);
  }
}

/* P(q) = sum_n coeff[n] Ht_n(q) */
double PhononPoly(const double *coeff, const double *herm, int nMax) {
  double p = 0.0;
  int n;

  for (n = 0; n <= nMax; n++) p += coeff[n] * herm[n];
  return p;
}

/* d1 = P'(q), d2 = P''(q), with Ht_n' = sqrt(2n) Ht_{n-1}.
 * The derivatives of phi = exp(-q^2/2) P follow as
 *   phi'/phi  = P'/P - q
 *   phi''/phi = P''/P - 2 q P'/P + q^2 - 1 */
void PhononPolyDerivatives(const double *coeff, const double *herm, int nMax,
                           double *d1, double *d2) {
  double p1 = 0.0, p2 = 0.0;
  int n;

  for (n = 1; n <= nMax; n++) {
    p1 += coeff[n] * sqrt(2.0 * (double)n) * herm[n - 1];
  }
  for (n = 2; n <= nMax; n++) {
    p2 += coeff[n] * 2.0 * sqrt((double)n * (double)(n - 1)) * herm[n - 2];
  }
  *d1 = p1;
  *d2 = p2;
}
