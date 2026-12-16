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
 * Electron-phonon coupling: local energy of the phonon part
 *-------------------------------------------------------------*/
#include <stddef.h>

#include "phonon.h"

/* Local energy of
 *   sum_k omega_k/2 (-d^2/dq_k^2 + q_k^2 - 1) + sum_{r i} g_{r i} x_r n_i - sum_r s_r x_r
 *   + sum_r (deltaA_r x_r^2 + b_r x_r^4).
 *
 * With Psi ~ prod_k exp(-q_k^2/2) P_k(q_k) exp(A_k q_k), the oscillator part is
 *   omega_k/2 [ q^2 - 1 - A^2 - 2 A phi'/phi - phi''/phi ]
 *   = omega_k/2 [ -A^2 + 2 A q - 2 A P'/P - P''/P + 2 q P'/P ].
 * The energy is measured from the zero-point energy: a Gaussian without
 * coupling or potential corrections gives 0 at every coordinate.
 *
 * parts, if not NULL, receives {oscillator, coupling, shift}. */
double PhononLocalEnergy(const PhononModel *m, const int *eleNum,
                         const PhononState *s, double *parts) {
  const int nSite = m->nSite;
  const int nMode = m->nMode;
  double eOsc = 0.0, eCoupling = 0.0, eShift = 0.0;
  double a, q, d1, d2, r1, r2;
  int c, k, r, i, offset;

  for (k = 0; k < nMode; k++) {
    offset = m->coeffOffset[k];
    a = s->a[k];
    q = s->q[k];
    PhononPolyDerivatives(m->coeff + offset, s->herm + offset, m->nMax[k],
                          &d1, &d2);
    r1 = d1 / s->poly[k];
    r2 = d2 / s->poly[k];
    eOsc += 0.5 * m->omega[k] *
            (-a * a + 2.0 * a * q - 2.0 * a * r1 - r2 + 2.0 * q * r1);
  }
  /* A diagonal potential changes only the oscillator energy. Use the
   * displacement after the mode transformation, including its units. */
  for (c = 0; c < m->nAnharmonic; c++) {
    const PhononAnharmonicTerm *term = &m->anharmonic[c];
    if (term->deltaA != 0.0 || term->b != 0.0) {
      const double x = s->x[term->disp];
      const double x2 = x * x;
      eOsc += x2 * (term->deltaA + term->b * x2);
    }
  }
  for (c = 0; c < m->nCoupling; c++) {
    r = m->couplingDisp[c];
    i = m->couplingSite[c];
    eCoupling += m->couplingVal[c] * s->x[r] *
                 (double)(eleNum[i] + eleNum[i + nSite]);
  }
  for (r = 0; r < nMode; r++) eShift -= m->shift[r] * s->x[r];

  if (parts != NULL) {
    parts[0] = eOsc;
    parts[1] = eCoupling;
    parts[2] = eShift;
  }
  return eOsc + eCoupling + eShift;
}
