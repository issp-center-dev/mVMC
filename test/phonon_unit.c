/*
 * Unit tests of the electron-phonon numerical functions (phonon*.c).
 * They do not depend on the mVMC global state.
 *
 * Exact comparisons use |a-b| <= 1e-11 (1+|b|). Comparisons with finite
 * differences use a looser bound that is fixed here in advance, and print
 * the errors for a sequence of step widths.
 */
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "phonon.h"
#include "srcg_workspace.h"

static int nFail = 0;
static int nCheck = 0;

static void check(int ok, const char *name, double got, double expected) {
  nCheck++;
  if (!ok) {
    nFail++;
    fprintf(stderr, "FAIL %s: got % .17e expected % .17e diff % .3e\n", name,
            got, expected, got - expected);
  }
}

static void checkClose(const char *name, double got, double expected, double tol) {
  check(fabs(got - expected) <= tol * (1.0 + fabs(expected)), name, got, expected);
}

#define TOL_EXACT 1.0e-11

/* deterministic pseudo random numbers in [0,1) */
static unsigned long long rngState = 88172645463325252ULL;
static double rnd(void) {
  rngState ^= rngState << 13;
  rngState ^= rngState >> 7;
  rngState ^= rngState << 17;
  return (double)(rngState >> 11) / 9007199254740992.0;
}
static double rndSym(double amp) { return amp * (2.0 * rnd() - 1.0); }

/* ---------------------------------------------------------------- */
/* T1: Hermite functions and derivatives of P                        */
/* ---------------------------------------------------------------- */
static double hermExplicit(int n, double q) {
  switch (n) {
    case 0: return 1.0;
    case 1: return 2.0 * q / sqrt(2.0);
    case 2: return (4.0 * q * q - 2.0) / sqrt(8.0);
    case 3: return (8.0 * q * q * q - 12.0 * q) / sqrt(48.0);
    case 4: return (16.0 * q * q * q * q - 48.0 * q * q + 12.0) / sqrt(384.0);
    default: return NAN;
  }
}

static void testHermite(void) {
  const double qs[] = {-3.7, -1.0, -0.2, 0.0, 0.3, 1.0, 2.5, 6.0};
  double herm[64], coeff[64], d1, d2, p;
  char name[64];
  int iq, n, nMax;

  for (iq = 0; iq < 8; iq++) {
    PhononHermite(qs[iq], 4, herm);
    for (n = 0; n <= 4; n++) {
      snprintf(name, sizeof(name), "hermite n=%d q=%g", n, qs[iq]);
      checkClose(name, herm[n], hermExplicit(n, qs[iq]), TOL_EXACT);
    }
  }

  /* Hermite equation P'' - 2 q P' + 2 n P = 0 for a single Ht_n, n up to 40.
   * This checks the derivative formulas with the recurrence. */
  for (nMax = 1; nMax <= 40; nMax += 3) {
    for (iq = 0; iq < 8; iq++) {
      double scale;
      PhononHermite(qs[iq], nMax, herm);
      memset(coeff, 0, sizeof(coeff));
      coeff[nMax] = 1.0;
      p = PhononPoly(coeff, herm, nMax);
      PhononPolyDerivatives(coeff, herm, nMax, &d1, &d2);
      scale = fabs(d2) + fabs(2.0 * qs[iq] * d1) + fabs(2.0 * nMax * p) + 1.0;
      snprintf(name, sizeof(name), "hermite ode n=%d q=%g", nMax, qs[iq]);
      check(fabs(d2 - 2.0 * qs[iq] * d1 + 2.0 * nMax * p) <= 1.0e-11 * scale,
            name, d2 - 2.0 * qs[iq] * d1 + 2.0 * nMax * p, 0.0);
    }
  }

  /* mixed coefficients: derivatives against central differences */
  {
    const double hs[] = {1.0e-2, 1.0e-3, 1.0e-4};
    double hp[64], hm[64], err1[3], err2[3];
    const double q = 0.83;
    int ih;
    nMax = 7;
    for (n = 0; n <= nMax; n++) coeff[n] = rndSym(1.0);
    PhononHermite(q, nMax, herm);
    p = PhononPoly(coeff, herm, nMax);
    PhononPolyDerivatives(coeff, herm, nMax, &d1, &d2);
    for (ih = 0; ih < 3; ih++) {
      double pp, pm;
      PhononHermite(q + hs[ih], nMax, hp);
      PhononHermite(q - hs[ih], nMax, hm);
      pp = PhononPoly(coeff, hp, nMax);
      pm = PhononPoly(coeff, hm, nMax);
      err1[ih] = fabs((pp - pm) / (2.0 * hs[ih]) - d1);
      err2[ih] = fabs((pp - 2.0 * p + pm) / (hs[ih] * hs[ih]) - d2);
    }
    printf("  P' finite-difference error  h=1e-2,1e-3,1e-4: %.2e %.2e %.2e\n",
           err1[0], err1[1], err1[2]);
    printf("  P'' finite-difference error h=1e-2,1e-3,1e-4: %.2e %.2e %.2e\n",
           err2[0], err2[1], err2[2]);
    /* second-order differences: the error falls by about 100 per decade */
    check(err1[1] < err1[0] * 0.02 && err1[2] < 1.0e-6, "P' converges", err1[2], 0.0);
    check(err2[1] < err2[0] * 0.02 && err2[1] < 1.0e-4, "P'' converges", err2[1], 0.0);
  }
}

/* ---------------------------------------------------------------- */
/* T2: analytic local energies                                       */
/* ---------------------------------------------------------------- */
static void testAnalyticEnergy(void) {
  const double qs[] = {-2.3, -0.4, 0.0, 0.9, 3.1};
  const int nMaxOne[1] = {3};
  PhononModel m;
  PhononState s;
  int eleNum[2];
  char name[96];
  int iq, n, ne, isign;
  double e, parts[3];

  /* one site, one mode, x = q */
  if (PhononModelAlloc(&m, 1, 1, nMaxOne, 1, 1, 1) != 0 ||
      PhononStateAlloc(&m, &s) != 0) {
    fprintf(stderr, "allocation failed\n");
    exit(2);
  }
  m.omega[0] = 0.7;
  m.ft[0] = 1.0;
  m.couplingDisp[0] = 0;
  m.couplingSite[0] = 0;
  m.alphaIdx[0] = 0;
  m.betaIdx[0] = 0;

  /* (a) Gaussian without coupling: 0 at every coordinate */
  m.couplingVal[0] = 0.0;
  m.shift[0] = 0.0;
  m.alpha[0] = 0.0;
  m.beta[0] = 0.0;
  PhononModelRefresh(&m);
  eleNum[0] = 1;
  eleNum[1] = 1;
  for (iq = 0; iq < 5; iq++) {
    s.q[0] = qs[iq];
    PhononStateRebuild(&m, eleNum, &s);
    e = PhononLocalEnergy(&m, eleNum, &s, parts);
    snprintf(name, sizeof(name), "uncoupled gaussian q=%g", qs[iq]);
    checkClose(name, e, 0.0, TOL_EXACT);
  }

  /* (b) single excited state n: n omega */
  for (n = 1; n <= 3; n++) {
    memset(m.coeff, 0, sizeof(double) * 4);
    m.coeff[n] = 1.3;
    for (iq = 0; iq < 5; iq++) {
      s.q[0] = qs[iq] + 0.137; /* stay off the nodes */
      PhononStateRebuild(&m, eleNum, &s);
      e = PhononLocalEnergy(&m, eleNum, &s, NULL);
      snprintf(name, sizeof(name), "excited n=%d q=%g", n, s.q[0]);
      checkClose(name, e, n * m.omega[0], 1.0e-10);
    }
  }

  /* (c) displaced oscillator, F = g n - s of both signs:
   *     beta = -F/omega gives -F^2/(2 omega) at every coordinate */
  memset(m.coeff, 0, sizeof(double) * 4);
  m.coeff[0] = 1.0;
  for (isign = 0; isign < 2; isign++) {
    for (ne = 0; ne <= 2; ne++) {
      const double g = isign == 0 ? 0.9 : -1.4;
      const double sh = isign == 0 ? 0.35 : -0.6;
      const double f = g * ne - sh;
      m.couplingVal[0] = g;
      m.shift[0] = sh;
      eleNum[0] = ne >= 1;
      eleNum[1] = ne >= 2;
      /* through the auxiliary factor only */
      m.alpha[0] = 0.0;
      m.beta[0] = -f / m.omega[0];
      PhononModelRefresh(&m);
      for (iq = 0; iq < 5; iq++) {
        s.q[0] = qs[iq];
        PhononStateRebuild(&m, eleNum, &s);
        e = PhononLocalEnergy(&m, eleNum, &s, NULL);
        snprintf(name, sizeof(name), "displaced(beta) F=%g q=%g", f, qs[iq]);
        checkClose(name, e, -f * f / (2.0 * m.omega[0]), TOL_EXACT);
      }
      /* through alpha n + beta */
      m.alpha[0] = -g / m.omega[0];
      m.beta[0] = sh / m.omega[0];
      PhononModelRefresh(&m);
      for (iq = 0; iq < 5; iq++) {
        s.q[0] = qs[iq];
        PhononStateRebuild(&m, eleNum, &s);
        e = PhononLocalEnergy(&m, eleNum, &s, NULL);
        snprintf(name, sizeof(name), "displaced(alpha) F=%g q=%g", f, qs[iq]);
        checkClose(name, e, -f * f / (2.0 * m.omega[0]), TOL_EXACT);
      }
    }
  }
  PhononStateFree(&s);
  PhononModelFree(&m);
}

/* ---------------------------------------------------------------- */
/* a random asymmetric model used by T3-T6                           */
/* ---------------------------------------------------------------- */
#define RS 3 /* sites */
#define RM 3 /* modes */

static void makeRandomModel(PhononModel *m) {
  const int nMax[RM] = {3, 1, 4};
  int i, k, r, c;

  /* 4 alpha parameters shared among the 9 (site, disp) pairs, 2 beta */
  if (PhononModelAlloc(m, RS, RM, nMax, 4, 2, 5) != 0) {
    fprintf(stderr, "allocation failed\n");
    exit(2);
  }
  for (k = 0; k < RM; k++) {
    m->omega[k] = 0.4 + 0.5 * k;
    for (r = 0; r < RM; r++) m->ft[k * RM + r] = rndSym(1.0);
    m->shift[k] = rndSym(0.5);
  }
  for (c = 0; c < m->nCoeff; c++) m->coeff[c] = rndSym(1.0);
  for (i = 0; i < RS; i++) {
    for (r = 0; r < RM; r++) m->alphaIdx[i * RM + r] = (2 * i + r) % 4;
  }
  m->betaIdx[0] = 1;
  m->betaIdx[1] = 0;
  m->betaIdx[2] = 1;
  for (i = 0; i < 4; i++) m->alpha[i] = rndSym(0.4);
  for (i = 0; i < 2; i++) m->beta[i] = rndSym(0.4);
  for (c = 0; c < 5; c++) {
    m->couplingDisp[c] = c % RM;
    m->couplingSite[c] = (2 * c + 1) % RS;
    m->couplingVal[c] = rndSym(1.0);
  }
  PhononModelRefresh(m);
}

/* ---------------------------------------------------------------- */
/* T3: update ratios against a full recomputation                    */
/* ---------------------------------------------------------------- */
static void testRatios(void) {
  PhononModel m;
  PhononState s, t;
  int eleNum[2 * RS] = {1, 0, 1, 0, 1, 1};
  int eleNew[2 * RS];
  double hermNew[16], polyNew, logRatio, lw0, lw1, lr;
  const double sigma = 1.7;
  char name[96];
  int i, k, trial, from, to, status;

  makeRandomModel(&m);
  PhononStateAlloc(&m, &s);
  PhononStateAlloc(&m, &t);

  for (trial = 0; trial < 20; trial++) {
    for (k = 0; k < RM; k++) s.q[k] = rndSym(2.0);
    PhononStateRebuild(&m, eleNum, &s);
    lw0 = PhononLogWave(&m, &s, NULL);

    /* electron hop of the up electron from site 0 to site 1, or 2 to 1 */
    from = trial % 2 == 0 ? 0 : 2;
    to = 1;
    memcpy(eleNew, eleNum, sizeof(eleNum));
    eleNew[from] = 0;
    eleNew[to] = 1;
    for (k = 0; k < RM; k++) t.q[k] = s.q[k];
    PhononStateRebuild(&m, eleNew, &t);
    lw1 = PhononLogWave(&m, &t, NULL);
    snprintf(name, sizeof(name), "electron hop ratio trial=%d", trial);
    checkClose(name, PhononEleHopLogRatio(&s, from, to), lw1 - lw0, TOL_EXACT);
    PhononEleHopCommit(&m, &s, from, to);
    for (k = 0; k < RM; k++) {
      snprintf(name, sizeof(name), "A after hop trial=%d k=%d", trial, k);
      checkClose(name, s.a[k], t.a[k], TOL_EXACT);
    }
    /* move it back so that s again belongs to eleNum */
    PhononEleHopCommit(&m, &s, to, from);

    /* phonon move of mode k */
    k = trial % RM;
    {
      const double qNew = rndSym(2.5);
      const double qOld = s.q[k];
      status = PhononProposeMode(&m, &s, k, qNew, sigma, &logRatio, &polyNew, hermNew);
      for (i = 0; i < RM; i++) t.q[i] = s.q[i];
      t.q[k] = qNew;
      PhononStateRebuild(&m, eleNum, &t);
      lw1 = PhononLogWave(&m, &t, NULL);
      /* proposal density centred at A_k (unchanged by the move) */
      lr = 2.0 * (lw1 - lw0) + ((qNew - s.a[k]) * (qNew - s.a[k]) -
                                (qOld - s.a[k]) * (qOld - s.a[k])) / (2.0 * sigma * sigma);
      snprintf(name, sizeof(name), "phonon move status trial=%d", trial);
      check(status == PHONON_PROPOSAL_OK, name, status, 0);
      snprintf(name, sizeof(name), "phonon move ratio trial=%d", trial);
      checkClose(name, logRatio, lr, 1.0e-10);

      /* a rejected proposal leaves the state untouched */
      for (i = 0; i < RM; i++) {
        snprintf(name, sizeof(name), "reject keeps q trial=%d", trial);
        check(s.q[i] == (i == k ? qOld : t.q[i]), name, s.q[i], t.q[i]);
      }

      PhononAcceptMode(&m, &s, k, qNew, polyNew, hermNew);
      PhononStateRefreshCoordinates(&m, &s);
      for (i = 0; i < RM; i++) {
        snprintf(name, sizeof(name), "accept x trial=%d r=%d", trial, i);
        checkClose(name, s.x[i], t.x[i], TOL_EXACT);
        snprintf(name, sizeof(name), "accept poly trial=%d k=%d", trial, i);
        checkClose(name, s.poly[i], t.poly[i], TOL_EXACT);
        snprintf(name, sizeof(name), "accept A trial=%d k=%d", trial, i);
        checkClose(name, s.a[i], t.a[i], TOL_EXACT);
      }
      for (i = 0; i < RS; i++) {
        snprintf(name, sizeof(name), "accept v trial=%d i=%d", trial, i);
        checkClose(name, s.v[i], t.v[i], TOL_EXACT);
      }
      for (i = 0; i < m.nCoeff; i++) {
        snprintf(name, sizeof(name), "accept herm trial=%d", trial);
        checkClose(name, s.herm[i], t.herm[i], TOL_EXACT);
      }
    }
  }

  /* a Gaussian mode proposed with sigma^2 = 1/2 from its centre is always
   * accepted: the proposal is the target */
  {
    const int nMaxOne[1] = {1};
    PhononModel mg;
    PhononState sg;
    int eleOne[2] = {1, 1};
    PhononModelAlloc(&mg, 1, 1, nMaxOne, 1, 1, 0);
    PhononStateAlloc(&mg, &sg);
    mg.omega[0] = 1.0;
    mg.ft[0] = 1.3;
    mg.alphaIdx[0] = 0;
    mg.betaIdx[0] = 0;
    mg.alpha[0] = 0.8;
    mg.beta[0] = -5.0;
    PhononModelRefresh(&mg);
    for (trial = 0; trial < 10; trial++) {
      sg.q[0] = rndSym(20.0);
      PhononStateRebuild(&mg, eleOne, &sg);
      status = PhononProposeMode(&mg, &sg, 0, sg.a[0] + rndSym(15.0), sqrt(0.5),
                                 &logRatio, &polyNew, hermNew);
      check(status == PHONON_PROPOSAL_OK, "gaussian proposal status", status, 0);
      check(fabs(logRatio) <= 1.0e-9, "gaussian proposal always accepted", logRatio, 0.0);
    }
    PhononStateFree(&sg);
    PhononModelFree(&mg);
  }

  /* an exchange of an up and a down electron keeps every site density:
   * the two hop ratios cancel */
  for (k = 0; k < RM; k++) s.q[k] = rndSym(2.0);
  PhononStateRebuild(&m, eleNum, &s);
  checkClose("exchange ratio", PhononEleHopLogRatio(&s, 0, 1) +
             PhononEleHopLogRatio(&s, 1, 0), 0.0, TOL_EXACT);

  /* node and non-finite proposals */
  {
    const int nMaxOne[1] = {1};
    PhononModel mn;
    PhononState sn;
    int eleOne[2] = {1, 0};
    PhononModelAlloc(&mn, 1, 1, nMaxOne, 0, 0, 0);
    PhononStateAlloc(&mn, &sn);
    mn.omega[0] = 1.0;
    mn.ft[0] = 1.0;
    mn.coeff[0] = 0.0;
    mn.coeff[1] = 1.0; /* odd state: node at q = 0 */
    PhononModelRefresh(&mn);
    sn.q[0] = 0.8;
    PhononStateRebuild(&mn, eleOne, &sn);
    check(PhononStateIsValid(&mn, &sn) == 1, "valid state", 0, 0);
    status = PhononProposeMode(&mn, &sn, 0, 0.0, sigma, &logRatio, &polyNew, hermNew);
    check(status == PHONON_PROPOSAL_NODE, "node proposal", status, PHONON_PROPOSAL_NODE);
    status = PhononProposeMode(&mn, &sn, 0, NAN, sigma, &logRatio, &polyNew, hermNew);
    check(status == PHONON_PROPOSAL_NONFINITE, "nan proposal", status, PHONON_PROPOSAL_NONFINITE);
    status = PhononProposeMode(&mn, &sn, 0, HUGE_VAL, sigma, &logRatio, &polyNew, hermNew);
    check(status == PHONON_PROPOSAL_NONFINITE, "inf proposal", status, PHONON_PROPOSAL_NONFINITE);
    /* a large finite positive log ratio is returned as it is (no overflow to a rejection) */
    sn.q[0] = 9.0;
    PhononStateRebuild(&mn, eleOne, &sn);
    status = PhononProposeMode(&mn, &sn, 0, 0.5, 0.05, &logRatio, &polyNew, hermNew);
    check(status == PHONON_PROPOSAL_OK && isfinite(logRatio), "finite ratio", logRatio, 0.0);
    /* the state at a node is reported as invalid */
    sn.q[0] = 0.0;
    PhononStateRebuild(&mn, eleOne, &sn);
    check(PhononStateIsValid(&mn, &sn) == 0, "node state invalid", 0, 0);
    PhononStateFree(&sn);
    PhononModelFree(&mn);
  }

  PhononStateFree(&s);
  PhononStateFree(&t);
  PhononModelFree(&m);
}

/* ---------------------------------------------------------------- */
/* T4: logarithmic derivatives against finite differences            */
/* ---------------------------------------------------------------- */
static double logWaveAt(PhononModel *m, const int *eleNum, const double *q) {
  PhononState t;
  double lw;
  int k;
  PhononStateAlloc(m, &t);
  PhononModelRefresh(m);
  for (k = 0; k < m->nMode; k++) t.q[k] = q[k];
  PhononStateRebuild(m, eleNum, &t);
  lw = PhononLogWave(m, &t, NULL);
  PhononStateFree(&t);
  return lw;
}

static void testDerivatives(void) {
  PhononModel m;
  PhononState s;
  const int eleNum[2 * RS] = {1, 1, 0, 0, 1, 1};
  const double hs[] = {1.0e-3, 1.0e-4, 1.0e-5};
  double o[32], q[RM], errMax[3] = {0.0, 0.0, 0.0};
  char name[96];
  int p, k, ih, nPara;

  makeRandomModel(&m);
  PhononStateAlloc(&m, &s);
  nPara = m.nCoeff + m.nAlpha + m.nBeta;
  for (k = 0; k < RM; k++) q[k] = s.q[k] = rndSym(1.5);
  PhononStateRebuild(&m, eleNum, &s);
  PhononDerivatives(&m, eleNum, &s, o);

  for (p = 0; p < nPara; p++) {
    double *para = p < m.nCoeff ? m.coeff + p
                 : p < m.nCoeff + m.nAlpha ? m.alpha + (p - m.nCoeff)
                 : m.beta + (p - m.nCoeff - m.nAlpha);
    const double saved = *para;
    for (ih = 0; ih < 3; ih++) {
      double lp, lm, err;
      *para = saved + hs[ih];
      lp = logWaveAt(&m, eleNum, q);
      *para = saved - hs[ih];
      lm = logWaveAt(&m, eleNum, q);
      *para = saved;
      err = fabs((lp - lm) / (2.0 * hs[ih]) - o[p]) / (1.0 + fabs(o[p]));
      if (err > errMax[ih]) errMax[ih] = err;
      if (ih == 1) {
        snprintf(name, sizeof(name), "derivative p=%d", p);
        check(err < 1.0e-6, name, (lp - lm) / (2.0 * hs[ih]), o[p]);
      }
    }
  }
  PhononModelRefresh(&m);
  printf("  d log Psi/dp finite-difference error h=1e-3,1e-4,1e-5: %.2e %.2e %.2e\n",
         errMax[0], errMax[1], errMax[2]);
  check(errMax[1] < errMax[0], "derivative converges", errMax[1], errMax[0]);

  PhononStateFree(&s);
  PhononModelFree(&m);
}

/* ---------------------------------------------------------------- */
/* T5: local energy against a finite-difference Laplacian of Psi     */
/* ---------------------------------------------------------------- */
static void testLocalEnergyFD(void) {
  PhononModel m;
  PhononState s;
  const int eleNum[2 * RS] = {0, 1, 1, 1, 1, 0};
  const double hs[] = {1.0e-2, 1.0e-3, 1.0e-4};
  double q[RM], qt[RM], err[3], e, parts[3], lw0;
  int k, ih, c, r, i;

  makeRandomModel(&m);
  PhononStateAlloc(&m, &s);
  for (k = 0; k < RM; k++) q[k] = s.q[k] = rndSym(1.2);
  PhononStateRebuild(&m, eleNum, &s);
  e = PhononLocalEnergy(&m, eleNum, &s, parts);
  lw0 = PhononLogWave(&m, &s, NULL);

  for (ih = 0; ih < 3; ih++) {
    double ref = 0.0;
    for (k = 0; k < RM; k++) {
      double rp, rm;
      memcpy(qt, q, sizeof(q));
      qt[k] = q[k] + hs[ih];
      rp = exp(logWaveAt(&m, eleNum, qt) - lw0);
      qt[k] = q[k] - hs[ih];
      rm = exp(logWaveAt(&m, eleNum, qt) - lw0);
      /* the sign of Psi does not change over these small steps */
      ref += 0.5 * m.omega[k] *
             (-(rp - 2.0 + rm) / (hs[ih] * hs[ih]) + q[k] * q[k] - 1.0);
    }
    for (c = 0; c < m.nCoupling; c++) {
      r = m.couplingDisp[c];
      i = m.couplingSite[c];
      ref += m.couplingVal[c] * s.x[r] * (eleNum[i] + eleNum[i + RS]);
    }
    for (r = 0; r < RM; r++) ref -= m.shift[r] * s.x[r];
    err[ih] = fabs(ref - e) / (1.0 + fabs(e));
  }
  printf("  local energy vs finite-difference Laplacian h=1e-2,1e-3,1e-4: %.2e %.2e %.2e\n",
         err[0], err[1], err[2]);
  check(err[1] < err[0] * 0.05 && err[1] < 1.0e-5, "local energy FD", err[1], 0.0);
  checkClose("local energy parts", parts[0] + parts[1] + parts[2], e, TOL_EXACT);

  PhononStateFree(&s);
  PhononModelFree(&m);
}

/* ---------------------------------------------------------------- */
/* Optional terms in displacement coordinates.                     */
/* ---------------------------------------------------------------- */
static void testBonds(void) {
  PhononModel m;
  const int nMax[] = {1, 1};
  if (PhononModelAlloc(&m, 2, 2, nMax, 0, 0, 0)) exit(1);
  check(PhononBondLimit(1, 2) == 0 && PhononBondLimit(4, 3) == 36 &&
        PhononBondLimit(INT_MAX, INT_MAX) == INT_MAX / 16, "bond dimensions", 0, 0);
  check(!PhononAllocBonds(&m, 0) && !m.bond, "no bonds", 0, 0);
  check(PhononAllocBonds(&m, -1) && PhononAllocBonds(&m, 5) &&
        PhononAllocBonds(&m, INT_MAX), "bond count", 0, 0);
  if (PhononAllocBonds(&m, 4)) exit(1);
  check(PhononAllocBonds(&m, 1) && m.nBond == 4, "repeat bond allocation", 0, 0);
  PhononModelFree(&m);
  check(!m.bond && !m.nBond, "reset bonds", 0, 0);
  PhononModelFree(&m);
}

static void testAnharmonic(void) {
  PhononModel m;
  PhononState s;
  const int nMax[] = {1, 1}, eleNum[] = {1, 1};
  const double expected[] = {-2., -1.25, 0., -1.25, -2.};
  double parts[3], base[3], e;
  int t;
  if (PhononModelAlloc(&m, 1, 2, nMax, 0, 0, 1) || PhononStateAlloc(&m, &s)) {
    fprintf(stderr, "allocation failed in testAnharmonic\n");
    exit(1);
  }
  m.omega[0] = m.omega[1] = 1.;
  m.ft[1] = 2.;  /* x[1] = 2 q[0], x[0] = -q[1] */
  m.ft[2] = -1.;
  m.couplingDisp[0] = 1;
  m.couplingVal[0] = 0.75;
  m.shift[0] = -0.5;
  PhononModelRefresh(&m);
  s.q[0] = 0.5;
  s.q[1] = 1.;
  PhononStateRebuild(&m, eleNum, &s);
  PhononLocalEnergy(&m, eleNum, &s, base);
  check(!PhononAllocAnharmonic(&m, 0) && !m.anharmonic, "no corrections", 0, 0);
  check(PhononAllocAnharmonic(&m, -1) && PhononAllocAnharmonic(&m, 3),
        "invalid row counts", 0, 0);
  if (PhononAllocAnharmonic(&m, 2)) exit(1);
  check(PhononAllocAnharmonic(&m, 1) && m.nAnharmonic == 2, "repeat allocation", 0, 0);
  m.anharmonic[0].disp = 1;
  m.anharmonic[1].disp = 0;
  PhononLocalEnergy(&m, eleNum, &s, parts);
  for (t = 0; t < 3; t++) checkClose("zero correction", parts[t], base[t], 0.);
  m.anharmonic[0].deltaA = -1.5;
  m.anharmonic[0].b = 0.25;
  for (t = -2; t <= 2; t++) {
    s.q[0] = 0.5 * t;
    PhononStateRebuild(&m, eleNum, &s);
    e = PhononLocalEnergy(&m, eleNum, &s, parts);
    checkClose("double well", parts[0], expected[t+2], TOL_EXACT);
    checkClose("density coupling", parts[1], 1.5 * t, TOL_EXACT);
    checkClose("shift", parts[2], -0.5, TOL_EXACT);
    checkClose("total potential", e, expected[t+2] + 1.5 * t - 0.5, TOL_EXACT);
  }
  m.anharmonic[1].deltaA = 3.;
  PhononLocalEnergy(&m, eleNum, &s, parts);
  checkClose("two rows", parts[0], 1., TOL_EXACT);
  s.x[0] = 1.e100;
  m.anharmonic[1].b = 1.;
  check(!isfinite(PhononLocalEnergy(&m, eleNum, &s, NULL)), "large x", 0, 0);
  m.anharmonic[1].deltaA = m.anharmonic[1].b = 0.;
  s.x[0] = 1.e200;
  PhononLocalEnergy(&m, eleNum, &s, parts);
  checkClose("zero coefficients skip powers", parts[0], -2., TOL_EXACT);
  PhononStateFree(&s);
  PhononModelFree(&m);
  check(!m.anharmonic && !m.nAnharmonic, "reset corrections", 0, 0);
  PhononModelFree(&m);
}

/* ---------------------------------------------------------------- */
/* T6: weighted accumulation of the observables                      */
/* ---------------------------------------------------------------- */
static void testMeasure(void) {
  PhononModel m;
  PhononState s;
  const int xnIdx[] = {0, 2, 2, 0, 1, 1};
  const int xxIdx[] = {0, 0, 0, 2, 2, 1};
  int eleNum[2 * RS];
  double sumX[RM] = {0.0, 0.0, 0.0}, sumXN[3] = {0.0, 0.0, 0.0}, sumXX[3] = {0.0, 0.0, 0.0};
  double refX[RM] = {0.0, 0.0, 0.0}, refXN[3] = {0.0, 0.0, 0.0}, refXX[3] = {0.0, 0.0, 0.0};
  double wSum = 0.0, w;
  char name[64];
  int smp, k, j;

  makeRandomModel(&m);
  PhononStateAlloc(&m, &s);
  for (smp = 0; smp < 7; smp++) {
    for (k = 0; k < 2 * RS; k++) eleNum[k] = rnd() < 0.5;
    for (k = 0; k < RM; k++) s.q[k] = rndSym(2.0);
    PhononStateRebuild(&m, eleNum, &s);
    w = 0.1 + 3.0 * rnd(); /* deliberately non-uniform */
    wSum += w;
    PhononMeasure(&m, eleNum, &s, w, sumX, 3, xnIdx, sumXN, 3, xxIdx, sumXX);
    for (k = 0; k < RM; k++) refX[k] += w * s.x[k];
    for (j = 0; j < 3; j++) {
      const int r = xnIdx[2 * j], i = xnIdx[2 * j + 1];
      refXN[j] += w * s.x[r] * (eleNum[i] + eleNum[i + RS]);
      refXX[j] += w * s.x[xxIdx[2 * j]] * s.x[xxIdx[2 * j + 1]];
    }
  }
  for (k = 0; k < RM; k++) {
    snprintf(name, sizeof(name), "weighted x r=%d", k);
    checkClose(name, sumX[k] / wSum, refX[k] / wSum, TOL_EXACT);
  }
  for (j = 0; j < 3; j++) {
    snprintf(name, sizeof(name), "weighted xn j=%d", j);
    checkClose(name, sumXN[j] / wSum, refXN[j] / wSum, TOL_EXACT);
    snprintf(name, sizeof(name), "weighted xx j=%d", j);
    checkClose(name, sumXX[j] / wSum, refXX[j] / wSum, TOL_EXACT);
  }
  PhononStateFree(&s);
  PhononModelFree(&m);
}

/* ---------------------------------------------------------------- */
/* T7: allocation guards                                             */
/* ---------------------------------------------------------------- */
static void testHistogram(void) {
  const int idx[] = {1, 2, 0, 1};
  const double x[] = {-2., -1., 0., 1.};
  const double expected[] = {0.1, 0.2, 0.3, 0.4};
  const double bad[] = {NAN, INFINITY, -INFINITY};
  const int cap = PHONON_HISTOGRAM_MAX;
  PhononHistogram h = {0};
  int i, k, status;

  check(PhononHistogramSize(0, cap - 3) == cap - 1, "below limit", 0, 0);
  check(PhononHistogramSize(3, cap - 5) == cap, "at limit", 0, 0);
  check(PhononHistogramSize(3, cap - 4) < 0, "above limit", 0, 0);
  check(PhononHistogramSize(1, INT_MAX) < 0, "large bin count", 0, 0);
  check(PhononHistogramSize(0, 0) < 0, "zero bins", 0, 0);
  check(PhononHistogramEdges(2, 1., nextafter(1., 2.), NULL) != 0,
        "rounded boundary", 0, 0);
  check(PhononHistogramEdges(1, 0., nextafter(0., 1.), NULL) != 0,
        "non-finite inverse width", 0, 0);
  check(PhononHistogramEdges(2, -DBL_MAX, DBL_MAX, NULL) != 0,
        "non-finite span", 0, 0);
  for (k = 0; k < 2; k++) {
    const double scale = k == 0 ? 1.0 : 0.5;
    const double range[] = {-scale, scale, 3., 4.};
    double other[4] = {0};
    status = PhononHistogramAlloc(&h, 2, idx, range);
    check(status == 0, "allocate histogram", status, 0);
    if (status != 0) return;
    status = PhononHistogramAlloc(&h, 2, idx, range);
    check(status != 0, "reject a second allocation before free", status, 1);
    check(h.length == 7 && h.offset[1] == 4, "row layout", h.length, 7);
    for (i = 0; i < 4; i++) {
      /* Split samples with unequal total weights 3 and 7. */
      status = PhononHistogramAdd(2, h.edge, scale * x[i], i + 1.,
                                   i < 2 ? h.sum : other);
      check(status == 0, "add to histogram", status, 0);
      PhononHistogramAdd(1, h.edge + h.offset[1], x[i], i + 1., h.sum + h.offset[1]);
    }
    for (i = 0; i < 4; i++) {
      double p = (h.sum[i] + other[i]) / 10.;
      checkClose("probability", p, expected[i], TOL_EXACT);
      if (i == 1 || i == 2)
        checkClose("density", p / (h.edge[i] - h.edge[i - 1]),
                   expected[i] / scale, TOL_EXACT);
    }
    checkClose("one bin left tail", h.sum[4], 10., TOL_EXACT);
    checkClose("empty bin", h.sum[5], 0., TOL_EXACT);
    memset(h.sum, 0, sizeof(double) * h.length);
    for (i = 0; i < 3; i++) {
      status = PhononHistogramAdd(2, h.edge, bad[i], 3., h.sum);
      check(status != 0, "non-finite displacement", status, 1);
    }
    PhononHistogramAdd(2, h.edge, 0., 0., h.sum);
    for (i = 0; i < 4; i++) checkClose("unchanged bin", h.sum[i], 0., TOL_EXACT);
    PhononHistogramAdd(2, h.edge, nextafter(scale, 0.), 7., h.sum);
    checkClose("just below upper edge", h.sum[2], 7., TOL_EXACT);
    PhononHistogramFree(&h);
    check(!h.edge && !h.sum && !h.reduced && !h.offset && !h.length,
          "histogram released", h.length, 0);
  }
  {
    const double invalid[] = {-1., 1., 4., 3.};
    status = PhononHistogramAlloc(&h, 2, idx, invalid);
    check(status != 0 && !h.edge && !h.sum && !h.reduced && !h.offset && !h.length,
          "failed allocation released", status, 1);
    PhononHistogramFree(&h);
  }
}

static void testAllocGuards(void) {
  PhononModel m;
  const int good[2] = {1, 2};
  const int zero[2] = {1, 0};
  check(PhononModelAlloc(&m, 0, 2, good, 0, 0, 0) != 0, "nSite=0 rejected", 0, 0);
  check(PhononModelAlloc(&m, 2, 0, good, 0, 0, 0) != 0, "nMode=0 rejected", 0, 0);
  check(PhononModelAlloc(&m, 2, -1, good, 0, 0, 0) != 0, "nMode<0 rejected", 0, 0);
  check(PhononModelAlloc(&m, 2, 2, zero, 0, 0, 0) != 0, "nMax=0 rejected", 0, 0);
  check(PhononModelAlloc(&m, 2, 2, good, -1, 0, 0) != 0, "nAlpha<0 rejected", 0, 0);
  check(PhononModelAlloc(&m, 2, 2, good, 0, 0, -3) != 0, "nCoupling<0 rejected", 0, 0);
  check(PhononModelAlloc(&m, 2, 2, good, 0, 0, 0) == 0, "minimal model", 0, 0);
  check(m.nCoeff == 5 && m.coeffOffset[1] == 2 && m.coeffOffset[2] == 5,
        "coefficient offsets", m.nCoeff, 5);
  check(m.coeff[0] == 1.0 && m.coeff[1] == 0.0 && m.coeff[2] == 1.0,
        "default gaussian", m.coeff[0], 1.0);
  /* minimum proposal width: reach = turning point of the highest order + 3 */
  checkClose("sigma min nMax=2", PhononSigmaMin(&m) * PHONON_PROPOSAL_REACH,
             sqrt(5.0) + 3.0, TOL_EXACT);
  checkClose("proposal reach", PHONON_PROPOSAL_REACH, sqrt(64.0 * log(2.0)), TOL_EXACT);
  check(PhononSigmaMinForOrder(1) > sqrt(0.5), "sigma min above the target width",
        PhononSigmaMinForOrder(1), sqrt(0.5));
  PhononModelFree(&m);
}

/* ---------------------------------------------------------------- */
/* T8: fixed configurations against the direct evaluation            */
/* ---------------------------------------------------------------- */
#include "phonon_reference_data.h"

static void testReferenceCases(void) {
  char name[128];
  int ic, ip, i, k, r, h;

  for (ic = 0; ic < REF_NCASE; ic++) {
    const RefCase *rc = &refCases[ic];
    const int nSite = rc->nSite, nMode = rc->nMode;
    PhononModel m;
    PhononState s;
    int nCoupling = 0, c = 0;
    double o[REF_MAXP], parts[3];

    for (i = 0; i < nMode * nSite; i++) nCoupling += rc->g[i] != 0.0;
    if (PhononModelAlloc(&m, nSite, nMode, rc->nMax, nSite * nMode, nMode,
                         nCoupling) != 0 || PhononStateAlloc(&m, &s) != 0) {
      fprintf(stderr, "allocation failed\n");
      exit(2);
    }
    check(m.nCoeff == rc->nCoeff, "reference nCoeff", m.nCoeff, rc->nCoeff);
    for (k = 0; k < nMode; k++) {
      m.omega[k] = rc->omega[k];
      m.shift[k] = rc->shift[k];
      m.betaIdx[k] = k;
      m.beta[k] = rc->beta[k];
      for (r = 0; r < nMode; r++) m.ft[k * nMode + r] = rc->ft[k * nMode + r];
    }
    for (i = 0; i < m.nCoeff; i++) m.coeff[i] = rc->coeff[i];
    for (i = 0; i < nSite * nMode; i++) {
      m.alphaIdx[i] = i;
      m.alpha[i] = rc->alpha[i];
    }
    for (r = 0; r < nMode; r++) {
      for (i = 0; i < nSite; i++) {
        if (rc->g[r * nSite + i] != 0.0) {
          m.couplingDisp[c] = r;
          m.couplingSite[c] = i;
          m.couplingVal[c] = rc->g[r * nSite + i];
          c++;
        }
      }
    }
    PhononModelRefresh(&m);

    for (ip = 0; ip < rc->nPoint; ip++) {
      const RefPoint *pt = &rc->point[ip];
      int eleNum[2 * REF_MAXS] = {0, 0, 0, 0};
      int sign = 0;
      double lw, fAmp;

      eleNum[pt->up] = 1;
      eleNum[nSite + pt->dn] = 1;
      for (k = 0; k < nMode; k++) s.q[k] = pt->q[k];
      PhononStateRebuild(&m, eleNum, &s);
      for (k = 0; k < nMode; k++) {
        const int off = m.coeffOffset[k];
        double d1, d2, r1, r2;
        PhononPolyDerivatives(m.coeff + off, s.herm + off, m.nMax[k], &d1, &d2);
        r1 = d1 / s.poly[k];
        r2 = d2 / s.poly[k];
        snprintf(name, sizeof(name), "%s point %d x[%d]", rc->name, ip, k);
        checkClose(name, s.x[k], pt->x[k], TOL_EXACT);
        snprintf(name, sizeof(name), "%s point %d P[%d]", rc->name, ip, k);
        checkClose(name, s.poly[k], pt->poly[k], TOL_EXACT);
        snprintf(name, sizeof(name), "%s point %d A[%d]", rc->name, ip, k);
        checkClose(name, s.a[k], pt->a[k], TOL_EXACT);
        snprintf(name, sizeof(name), "%s point %d phi'/phi[%d]", rc->name, ip, k);
        checkClose(name, r1 - s.q[k], pt->d1[k], TOL_EXACT);
        snprintf(name, sizeof(name), "%s point %d phi''/phi[%d]", rc->name, ip, k);
        checkClose(name, r2 - 2.0 * s.q[k] * r1 + s.q[k] * s.q[k] - 1.0,
                   pt->d2[k], TOL_EXACT);
      }
      PhononLocalEnergy(&m, eleNum, &s, parts);
      snprintf(name, sizeof(name), "%s point %d E oscillator", rc->name, ip);
      checkClose(name, parts[0], pt->ePh, TOL_EXACT);
      snprintf(name, sizeof(name), "%s point %d E coupling", rc->name, ip);
      checkClose(name, parts[1], pt->eG, TOL_EXACT);
      snprintf(name, sizeof(name), "%s point %d E shift", rc->name, ip);
      checkClose(name, parts[2], pt->eS, TOL_EXACT);

      PhononDerivatives(&m, eleNum, &s, o);
      for (i = 0; i < m.nCoeff + m.nAlpha + m.nBeta; i++) {
        snprintf(name, sizeof(name), "%s point %d O[%d]", rc->name, ip, i);
        checkClose(name, o[i], pt->o[i], TOL_EXACT);
      }

      fAmp = rc->f[pt->up * nSite + pt->dn];
      lw = PhononLogWave(&m, &s, &sign);
      snprintf(name, sizeof(name), "%s point %d log|Psi|", rc->name, ip);
      checkClose(name, lw + log(fabs(fAmp)), pt->logAbsPsi, TOL_EXACT);
      snprintf(name, sizeof(name), "%s point %d sign", rc->name, ip);
      check(sign * (fAmp < 0.0 ? -1 : 1) == pt->sign, name, sign, pt->sign);

      for (h = 0; h < pt->nHop; h++) {
        snprintf(name, sizeof(name), "%s point %d hop %d", rc->name, ip, h);
        checkClose(name, exp(PhononEleHopLogRatio(&s, pt->hopFrom[h], pt->hopTo[h])),
                   pt->hopRatio[h], TOL_EXACT);
      }
    }
    PhononStateFree(&s);
    PhononModelFree(&m);
  }
}

/* ---------------------------------------------------------------- */
/* T9: repeated allocation and release, smallest and large sizes     */
/* ---------------------------------------------------------------- */
/* Every array is filled to its last element and the state is rebuilt, so
 * that a memory checker reports an array that is too short or not released. */
static void testAllocRepeat(void) {
  enum { NS = 48, NM = 40, NMAX = 30, REPEAT = 50 };
  static int nMaxBig[NM], eleNum[2 * NS];
  const int nMaxOne[1] = {1};
  double sum = 0.0;
  int rep, i, k, ok = 1;

  for (k = 0; k < NM; k++) nMaxBig[k] = 1 + (k * 7) % NMAX;
  for (i = 0; i < 2 * NS; i++) eleNum[i] = ((i * 5) % 3 == 0);
  for (rep = 0; rep < REPEAT && ok; rep++) {
    const int big = rep % 2;
    const int nSite = big ? NS : 1, nMode = big ? NM : 1;
    const int nAlpha = big ? NS * NM : 0, nBeta = big ? NM : 0;
    const int nCoupling = big ? NS * NM : 0;
    PhononModel m;
    PhononState s, t;

    if (PhononModelAlloc(&m, nSite, nMode, big ? nMaxBig : nMaxOne, nAlpha,
                         nBeta, nCoupling) != 0) {
      ok = 0;
      break;
    }
    if (PhononStateAlloc(&m, &s) != 0) {
      PhononModelFree(&m);
      ok = 0;
      break;
    }
    if (PhononStateAlloc(&m, &t) != 0) {
      PhononStateFree(&s);
      PhononModelFree(&m);
      ok = 0;
      break;
    }
    for (k = 0; k < nMode; k++) {
      m.omega[k] = 1.0 + 0.01 * k;
      m.shift[k] = 0.001 * k;
      m.betaIdx[k] = big ? k : -1;
      for (i = 0; i < nMode; i++) {
        m.ft[k * nMode + i] = (i == k) ? 1.0 : 0.01 / (1 + i + k);
      }
    }
    for (i = 0; i < nSite * nMode; i++) m.alphaIdx[i] = big ? i : -1;
    for (i = 0; i < nAlpha; i++) m.alpha[i] = 1e-3 * ((i % 7) - 3);
    for (i = 0; i < nBeta; i++) m.beta[i] = 1e-3 * i;
    for (i = 0; i < nCoupling; i++) {
      m.couplingDisp[i] = i % nMode;
      m.couplingSite[i] = i / nMode;
      m.couplingVal[i] = 0.01;
    }
    for (i = 0; i < m.nCoeff; i++) m.coeff[i] = 1.0 / (1 + i % 5);
    PhononModelRefresh(&m);
    for (k = 0; k < nMode; k++) {
      s.q[k] = 0.1 * (k % 5) - 0.23;
      t.q[k] = -s.q[k];
    }
    PhononStateRebuild(&m, eleNum, &s);
    PhononStateRebuild(&m, eleNum, &t);
    sum += PhononLocalEnergy(&m, eleNum, &s, NULL) + t.x[nMode - 1] +
           t.herm[m.nCoeff - 1] + s.v[nSite - 1];
    PhononStateFree(&t);
    PhononStateFree(&s);
    PhononModelFree(&m);
  }
  check(ok && isfinite(sum), "repeated allocation and release", sum, sum);
}

/* Test both layouts at the last representable length without allocating
 * a large matrix. The eight vectors must be included in the bound. */
static void testSRCGWorkspace(void) {
  const int active = 20000;
  for (int width = 1; width <= 2; width++) {
    const int stride = width * (active + 1);
    const int limit = (INT_MAX - 8 * active) / stride;
    checkClose("CG last valid sample count", SRCGWorkspaceSize(active, limit, width),
               8 * active + limit * stride, 0.0);
    checkClose("CG first excess sample", SRCGWorkspaceSize(active, limit + 1, width), -1, 0.0);
    checkClose("CG large dimensions", SRCGWorkspaceSize(INT_MAX, INT_MAX, width), -1, 0.0);
    checkClose("CG no active column", SRCGWorkspaceSize(0, 10, width), 10 * width, 0.0);
  }
}

int main(void) {
  testSRCGWorkspace();
  printf("phonon unit tests\n");
  testReferenceCases();
  testHermite();
  testAnalyticEnergy();
  testRatios();
  testDerivatives();
  testLocalEnergyFD();
  testAnharmonic();
  testBonds();
  testMeasure();
  testHistogram();
  testAllocGuards();
  testAllocRepeat();
  printf("%d checks, %d failed\n", nCheck, nFail);
  return nFail == 0 ? 0 : 1;
}
