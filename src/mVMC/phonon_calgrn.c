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
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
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

/* Return the new total including both tails, or -1 before adding a row
 * that cannot fit. This also bounds all edge and weight array indices. */
int PhononHistogramSize(int length, int bins) {
  if (length < 0 || length > PHONON_HISTOGRAM_MAX ||
      bins < 1 || bins > PHONON_HISTOGRAM_MAX - length - 2) return -1;
  return length + bins + 2;
}

/* Passing NULL validates the same rounded edges without retaining them. */
int PhononHistogramEdges(int bins, double lo, double hi, double *edge) {
  const double span = hi - lo;
  double prev = lo;
  int j;
  if (PhononHistogramSize(0, bins) < 0 || !isfinite(span) || span <= 0.0) return 1;
  if (edge != NULL) edge[0] = lo;
  for (j = 1; j <= bins; j++) {
    double next = j == bins ? hi : lo + span * ((double)j / bins);
    double width = next - prev;
    if (!isfinite(width) || width <= 0.0 || !isfinite(1.0 / width)) return 1;
    if (edge != NULL) edge[j] = next;
    prev = next;
  }
  return 0;
}

void PhononHistogramFree(PhononHistogram *h) {
  free(h->offset);
  free(h->edge);
  free(h->sum);
  free(h->reduced);
  *h = (PhononHistogram){0};
}

/* idx: (displacement, bins), range: (lower, upper), both in input order.
 * Start with a zero-initialized histogram. */
int PhononHistogramAlloc(PhononHistogram *h, int rows, const int *idx, const double *range) {
  int i, length = 0;
  if (h->length != 0 || rows < 1 || rows > PHONON_HISTOGRAM_MAX / 3 ||
      (size_t)rows > SIZE_MAX / sizeof(int)) return 1;
  for (i = 0; i < rows; i++) {
    length = PhononHistogramSize(length, idx[2 * i + 1]);
    if (length < 0) return 1;
  }
  if ((size_t)length > SIZE_MAX / sizeof(double)) return 1;
  h->offset = (int *)calloc((size_t)rows, sizeof(int));
  h->edge = (double *)calloc((size_t)length, sizeof(double));
  h->sum = (double *)calloc((size_t)length, sizeof(double));
  h->reduced = (double *)calloc((size_t)length, sizeof(double));
  if (!h->offset || !h->edge || !h->sum || !h->reduced) {
    PhononHistogramFree(h);
    return 1;
  }
  for (i = 0; i < rows; i++) {
    int bins = idx[2 * i + 1];
    h->offset[i] = h->length;
    if (PhononHistogramEdges(bins, range[2 * i], range[2 * i + 1],
                             h->edge + h->length) != 0) {
      PhononHistogramFree(h);
      return 1;
    }
    h->length += bins + 2;
  }
  return 0;
}

/* Count edges <= x. The result is 0 for the left tail, 1..B for
 * [edge[j],edge[j+1]), and B+1 for the right tail (including Xmax). */
int PhononHistogramAdd(int bins, const double *edge, double x, double w, double *sum) {
  int left = 0, right;
  if (bins < 1 || bins > PHONON_HISTOGRAM_MAX - 2 ||
      !isfinite(x) || !isfinite(w) || w < 0.0) return 1;
  right = bins + 1;
  while (left < right) {
    int mid = left + (right - left) / 2;
    if (x < edge[mid]) right = mid;
    else left = mid + 1;
  }
  sum[left] += w;
  return !isfinite(sum[left]);
}
