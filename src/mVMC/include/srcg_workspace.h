#ifndef MVMC_SRCG_WORKSPACE_H
#define MVMC_SRCG_WORKSPACE_H

#include <limits.h>

/* Eight vectors of active parameters plus the per-sample columns and
 * one work vector per real component. The workspace API counts in int. */
static inline int SRCGWorkspaceSize(int active, int samples, int width) {
  if (active < 0 || samples < 0 || (width != 1 && width != 2)) return -1;
  if (active > INT_MAX / 8) return -1;
  const int vectors = 8 * active;
  const int perSample = width * (active + 1);
  if (samples > (INT_MAX - vectors) / perSample) return -1;
  return vectors + samples * perSample;
}

#endif
