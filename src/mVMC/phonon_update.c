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
 * Electron-phonon coupling: Monte Carlo update of a normal coordinate
 *-------------------------------------------------------------*/
#include <math.h>

#include "phonon.h"

/* Propose q_k -> qNew, where qNew was drawn from a Gaussian of mean A_k and
 * standard deviation sigma, independently of the current coordinate.
 *
 * For the current electron configuration |Psi|^2 depends on q_k as
 * P_k(q)^2 exp(-(q - A_k)^2), so the proposal is centred where the Gaussian
 * part of the wave function is. A_k does not depend on q, hence the proposal
 * density g is the same for the move and its reverse.
 *
 * With d = (qNew - A_k)^2 - (q - A_k)^2,
 * logRatio = log( |Psi(qNew)/Psi(q)|^2 g(q)/g(qNew) )
 *          = 2 log|P(qNew)/P(q)| - d + d/(2 sigma^2).
 * The move is accepted when log(uniform) < logRatio. A pure Gaussian
 * (P constant) with sigma^2 = 1/2 is always accepted.
 *
 * polyNew and hermNew [nMax[k]+1] receive the values at qNew, for use by
 * PhononAcceptMode(). Returns one of PHONON_PROPOSAL_*. */
int PhononProposeMode(const PhononModel *m, const PhononState *s, int k,
                      double qNew, double sigma, double *logRatio,
                      double *polyNew, double *hermNew) {
  const double qOld = s->q[k];
  const int offset = m->coeffOffset[k];
  const double uNew = qNew - s->a[k];
  const double uOld = qOld - s->a[k];
  const double d = (uNew - uOld) * (uNew + uOld);
  double p, lr;

  *logRatio = -HUGE_VAL;
  *polyNew = 0.0;
  if (!isfinite(qNew)) return PHONON_PROPOSAL_NONFINITE;

  PhononHermite(qNew, m->nMax[k], hermNew);
  p = PhononPoly(m->coeff + offset, hermNew, m->nMax[k]);
  *polyNew = p;
  if (!isfinite(p)) return PHONON_PROPOSAL_NONFINITE;
  if (p == 0.0) return PHONON_PROPOSAL_NODE;

  lr = 2.0 * (log(fabs(p)) - log(fabs(s->poly[k]))) - d +
       d / (2.0 * sigma * sigma);
  if (isnan(lr)) return PHONON_PROPOSAL_NONFINITE;
  *logRatio = lr;
  return PHONON_PROPOSAL_OK;
}

/* Accept the proposal. Only q, P and the Hermite values of mode k change
 * here; A_k does not depend on q. The displacements x and the site
 * potentials v are left for PhononStateRefreshCoordinates(), which must be
 * called before the next electron update or measurement. */
void PhononAcceptMode(const PhononModel *m, PhononState *s, int k, double qNew,
                      double polyNew, const double *hermNew) {
  const int offset = m->coeffOffset[k];
  int n;

  s->q[k] = qNew;
  s->poly[k] = polyNew;
  for (n = 0; n <= m->nMax[k]; n++) s->herm[offset + n] = hermNew[n];
}

/* Smallest proposal width that reaches the support of every mode.
 * Ht_n(q) exp(-q^2/2) extends to the classical turning point sqrt(2n+1) and
 * decays like a Gaussian beyond it; three more units leave a weight below
 * 1e-9 outside. The proposals reach PHONON_PROPOSAL_REACH*sigma from the
 * centre. The bound is above 1/sqrt(2), the width of |Psi|^2 for a Gaussian,
 * so the tails of the proposal are never narrower than those of the target. */
double PhononSigmaMinForOrder(int nMaxAll) {
  return (sqrt(2.0 * (double)nMaxAll + 1.0) + 3.0) / PHONON_PROPOSAL_REACH;
}

double PhononSigmaMin(const PhononModel *m) {
  int k, nMaxAll = 1;

  for (k = 0; k < m->nMode; k++) {
    if (m->nMax[k] > nMaxAll) nMaxAll = m->nMax[k];
  }
  return PhononSigmaMinForOrder(nMaxAll);
}

/* 1 when every coordinate is finite and the wave function is finite and
 * nonzero, 0 otherwise. */
int PhononStateIsValid(const PhononModel *m, const PhononState *s) {
  int k;

  for (k = 0; k < m->nMode; k++) {
    if (!isfinite(s->q[k]) || !isfinite(s->poly[k]) || s->poly[k] == 0.0 ||
        !isfinite(s->a[k])) {
      return 0;
    }
  }
  return 1;
}
