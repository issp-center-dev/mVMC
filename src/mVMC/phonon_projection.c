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
 * Electron-phonon coupling: correlation factor
 *   exp[ sum_{i r} alpha_{i r} n_i x_r + sum_r beta_r x_r ]
 *   = exp[ sum_k A_k q_k ],  A_k = sum_i n_i alphaMode[i][k] + betaMode[k]
 *-------------------------------------------------------------*/
#include <math.h>
#include <stddef.h>

#include "phonon.h"

/* Rebuild the tables that depend on the variational parameters.
 * Call after alpha or beta has changed. */
void PhononModelRefresh(PhononModel *m) {
  const int nSite = m->nSite;
  const int nMode = m->nMode;
  int i, k, r, idx;
  double t, sum;

  for (i = 0; i < nSite; i++) {
    for (k = 0; k < nMode; k++) {
      sum = 0.0;
      for (r = 0; r < nMode; r++) {
        t = m->ft[k * nMode + r];
        idx = m->alphaIdx[i * nMode + r];
        if (t != 0.0 && idx >= 0) sum += t * m->alpha[idx];
      }
      m->alphaMode[i * nMode + k] = sum;
    }
  }
  for (k = 0; k < nMode; k++) {
    sum = 0.0;
    for (r = 0; r < nMode; r++) {
      t = m->ft[k * nMode + r];
      idx = m->betaIdx[r];
      if (t != 0.0 && idx >= 0) sum += t * m->beta[idx];
    }
    m->betaMode[k] = sum;
  }
}

/* x_r = sum_k T[k][r] q_k and V_i = sum_k alphaMode[i][k] q_k from q */
void PhononStateRefreshCoordinates(const PhononModel *m, PhononState *s) {
  const int nSite = m->nSite;
  const int nMode = m->nMode;
  int i, k, r;
  double sum;

  for (r = 0; r < nMode; r++) {
    sum = 0.0;
    for (k = 0; k < nMode; k++) sum += m->ft[k * nMode + r] * s->q[k];
    s->x[r] = sum;
  }
  for (i = 0; i < nSite; i++) {
    sum = 0.0;
    for (k = 0; k < nMode; k++) sum += m->alphaMode[i * nMode + k] * s->q[k];
    s->v[i] = sum;
  }
}

/* Rebuild every derived quantity from s->q and the electron densities.
 * eleNum[i + spin*nSite] is the occupation (0 or 1). */
void PhononStateRebuild(const PhononModel *m, const int *eleNum, PhononState *s) {
  const int nSite = m->nSite;
  const int nMode = m->nMode;
  int i, k, n;

  PhononStateRefreshCoordinates(m, s);

  for (k = 0; k < nMode; k++) {
    PhononHermite(s->q[k], m->nMax[k], s->herm + m->coeffOffset[k]);
    s->poly[k] = PhononPoly(m->coeff + m->coeffOffset[k],
                            s->herm + m->coeffOffset[k], m->nMax[k]);
    s->a[k] = m->betaMode[k];
  }
  for (i = 0; i < nSite; i++) {
    n = eleNum[i] + eleNum[i + nSite];
    if (n == 0) continue;
    for (k = 0; k < nMode; k++) {
      s->a[k] += (double)n * m->alphaMode[i * nMode + k];
    }
  }
}

/* Logarithm of the ratio of the correlation factor when one electron moves
 * from site `from` to site `to` with the phonon coordinates fixed. */
double PhononEleHopLogRatio(const PhononState *s, int from, int to) {
  return s->v[to] - s->v[from];
}

/* Update A_k after one electron has moved from `from` to `to`. */
void PhononEleHopCommit(const PhononModel *m, PhononState *s, int from, int to) {
  const int nMode = m->nMode;
  const double *aTo = m->alphaMode + to * nMode;
  const double *aFrom = m->alphaMode + from * nMode;
  int k;

  if (from == to) return;
  for (k = 0; k < nMode; k++) s->a[k] += aTo[k] - aFrom[k];
}

/* log| prod_k phi_k(q_k) exp(sum_k A_k q_k) | and its sign.
 * Returns -HUGE_VAL when the wave function vanishes. */
double PhononLogWave(const PhononModel *m, const PhononState *s, int *sign) {
  const int nMode = m->nMode;
  double logWave = 0.0;
  int k, sgn = 1;

  for (k = 0; k < nMode; k++) {
    if (s->poly[k] == 0.0) {
      if (sign != NULL) *sign = 0;
      return -HUGE_VAL;
    }
    if (s->poly[k] < 0.0) sgn = -sgn;
    logWave += log(fabs(s->poly[k])) - 0.5 * s->q[k] * s->q[k] +
               s->a[k] * s->q[k];
  }
  if (sign != NULL) *sign = sgn;
  return logWave;
}

/* Logarithmic derivatives with respect to the phonon parameters, in the
 * order coeff [nCoeff], alpha [nAlpha], beta [nBeta]:
 *   d log Psi / d c_{k n}  = Ht_n(q_k) / P_k(q_k)
 *   d log Psi / d alpha_a  = sum_{(i,r) with index a} n_i x_r
 *   d log Psi / d beta_b   = sum_{r with index b} x_r */
void PhononDerivatives(const PhononModel *m, const int *eleNum,
                       const PhononState *s, double *o) {
  const int nSite = m->nSite;
  const int nMode = m->nMode;
  double *oAlpha = o + m->nCoeff;
  double *oBeta = oAlpha + m->nAlpha;
  int i, k, n, r, idx, offset;
  double inv;

  for (k = 0; k < nMode; k++) {
    offset = m->coeffOffset[k];
    inv = 1.0 / s->poly[k];
    for (n = 0; n <= m->nMax[k]; n++) o[offset + n] = s->herm[offset + n] * inv;
  }
  for (idx = 0; idx < m->nAlpha; idx++) oAlpha[idx] = 0.0;
  for (idx = 0; idx < m->nBeta; idx++) oBeta[idx] = 0.0;
  if (m->nAlpha > 0) {
    for (i = 0; i < nSite; i++) {
      n = eleNum[i] + eleNum[i + nSite];
      if (n == 0) continue;
      for (r = 0; r < nMode; r++) {
        idx = m->alphaIdx[i * nMode + r];
        if (idx >= 0) oAlpha[idx] += (double)n * s->x[r];
      }
    }
  }
  for (r = 0; r < nMode; r++) {
    idx = m->betaIdx[r];
    if (idx >= 0) oBeta[idx] += s->x[r];
  }
}
