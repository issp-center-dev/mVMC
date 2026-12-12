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
 * Electron-phonon coupling: displacement observables
 *-------------------------------------------------------------*/
#include "phonon.h"

/* Add one sample of weight w to
 *   sumX[r]   : x_r                                  for every r
 *   sumXN[j]  : x_r n_i   with (r, i)  = xnIdx[2j], xnIdx[2j+1]
 *   sumXX[j]  : x_r x_r'  with (r, r') = xxIdx[2j], xxIdx[2j+1]
 * The same weight is used for all of them. */
void PhononMeasure(const PhononModel *m, const int *eleNum,
                   const PhononState *s, double w, double *sumX,
                   int nXN, const int *xnIdx, double *sumXN,
                   int nXX, const int *xxIdx, double *sumXX) {
  const int nSite = m->nSite;
  const int nMode = m->nMode;
  int j, r, i;

  for (r = 0; r < nMode; r++) sumX[r] += w * s->x[r];
  for (j = 0; j < nXN; j++) {
    r = xnIdx[2 * j];
    i = xnIdx[2 * j + 1];
    sumXN[j] += w * s->x[r] * (double)(eleNum[i] + eleNum[i + nSite]);
  }
  for (j = 0; j < nXX; j++) {
    sumXX[j] += w * s->x[xxIdx[2 * j]] * s->x[xxIdx[2 * j + 1]];
  }
}
