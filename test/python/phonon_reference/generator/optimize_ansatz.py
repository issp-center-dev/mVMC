#!/usr/bin/env python3
"""Minimum of the energy within the trial wave function of the tests.

The exact energy and gradient of direct_eval.py are minimized by L-BFGS with
all components of c, alpha, beta and F as independent variational parameters.
The result is the value that the SR optimization of vmc.out should reach.

Notes
- The result is a local minimum and therefore an upper bound of the true
  minimum of the trial function. The best of several starting points is taken.
  A VMC energy below it by more than the statistical error is not by itself an
  error (a better minimum may exist); an energy below the exact
  diagonalization is.
- T is fixed (the identity or the given matrix). When parameters are shared or
  fixed in vmc.out, the minimum is at or above the value found here.

    python optimize_ansatz.py            # writes ansatz_optimum.json
"""
from __future__ import annotations

import copy
import json
import math
import time

import numpy as np
from scipy.optimize import minimize

import direct_eval as de
import ed_holstein as ed


def pack(spec):
    m = de.Model(spec)
    vals = []
    for kind, idx in de.param_list(m):
        v = spec[kind]
        for i in idx:
            v = v[i]
        vals.append(float(v))
    return np.array(vals)


def unpack(spec, vec):
    out = copy.deepcopy(spec)
    m = de.Model(spec)
    for val, (kind, idx) in zip(vec, de.param_list(m)):
        v = out[kind]
        for i in idx[:-1]:
            v = v[i]
        v[idx[-1]] = float(val)
    return out


def energy_and_grad(vec, spec, nquad):
    sp_ = unpack(spec, vec)
    r = de.expectation(de.Model(sp_), nquad=nquad, want_OO=False)
    return float(r["E_total"]), np.asarray(r["grad"], dtype=float)


def optimize(spec, nquad, nstart=4, seed=1, verbose=False):
    rng = np.random.default_rng(seed)
    x0 = pack(spec)
    best = None
    for trial in range(nstart):
        x = x0.copy()
        if trial > 0:
            x = x + 0.15 * rng.standard_normal(len(x))
        res = minimize(energy_and_grad, x, args=(spec, nquad), jac=True, method="L-BFGS-B",
                       options={"maxiter": 3000, "ftol": 1e-15, "gtol": 1e-9, "maxcor": 30})
        if verbose:
            print("   start %d: E=%.10f nit=%d |g|max=%.1e" % (trial, res.fun, res.nit, np.max(np.abs(res.jac))), flush=True)
        if best is None or res.fun < best.fun:
            best = res
    return best


def holstein_spec(nsite, periodic, t, u, omega, gp, nmax, tmat=None):
    """Holstein-Hubbard model in the input convention of vmc.out, and a symmetric starting point."""
    g_in = -math.sqrt(2.0) * gp
    hop = []
    for (i, j) in ed.chain_bonds(nsite, periodic):
        hop += [[i, j, -t], [j, i, -t]]
    tmat = np.eye(nsite) if tmat is None else np.asarray(tmat)
    c0 = [1.0] + [0.0] * nmax
    f = np.ones((nsite, nsite)) - 0.3 * np.eye(nsite)
    alpha_local = -0.5 * g_in / omega
    return {
        "nsite": nsite, "hop": hop, "U": [u] * nsite, "omega": [omega] * nsite, "T": tmat.tolist(),
        "g": (g_in * np.eye(nsite)).tolist(), "s": [0.0] * nsite,
        "c": [list(c0) for _ in range(nsite)],
        "alpha": (alpha_local * np.eye(nsite)).tolist(), "beta": [0.0] * nsite, "F": f.tolist(),
    }


def main():
    out = {"two_site_open": [], "four_site_periodic": []}
    # --- two sites: the points of the exact-diagonalization table ---
    for (u, omega, gp) in ((0.0, 1.0, 0.5), (2.0, 1.0, 0.5), (1.0, 0.5, 0.6), (2.0, 2.0, 1.0)):
        e_ed = ed.ground_state(2, 1.0, u, omega, gp, 1, 1, 80, periodic=False, basis="normal")["E"]
        row = {"U": u, "omega": omega, "gp": gp, "E_ED": e_ed, "ansatz": []}
        for nmax in (1, 2, 4, 6, 8):
            spec = holstein_spec(2, False, 1.0, u, omega, gp, nmax)
            t0 = time.time()
            res = optimize(spec, nquad=40, nstart=6)
            e_check = energy_and_grad(res.x, spec, 80)[0]
            row["ansatz"].append({"Nmax": nmax, "E_min": float(res.fun), "E_min_minus_ED": float(res.fun - e_ed),
                                  "E_recomputed_nquad80": e_check, "max_abs_grad": float(np.max(np.abs(res.jac))),
                                  "spec_at_minimum": unpack(spec, res.x), "seconds": round(time.time() - t0, 1)})
            print("N=2 U=%.1f omega=%.1f gp=%.2f Nmax=%d: E_min=%.8f  (ED %.8f, diff %+.2e; nquad80 check %+.1e)" % (
                u, omega, gp, nmax, res.fun, e_ed, res.fun - e_ed, e_check - res.fun), flush=True)
        out["two_site_open"].append(row)
        with open("ansatz_optimum.json", "w") as f:
            json.dump(out, f, indent=1)
    # --- four-site ring: T = identity (local modes) ---
    for (omega, lam) in ((2.0, 0.5), (0.5, 0.25)):
        gp = math.sqrt(2.0 * omega * lam)
        e_ed = ed.ground_state(4, 1.0, 0.0, omega, gp, 1, 1, 50, basis="normal")["E"]
        row = {"U": 0.0, "omega": omega, "lambda": lam, "gp": gp, "E_ED": e_ed, "T": "identity", "ansatz": []}
        for nmax in (1, 3):
            spec = holstein_spec(4, True, 1.0, 0.0, omega, gp, nmax)
            t0 = time.time()
            res = optimize(spec, nquad=12, nstart=2, verbose=True)
            e_check = energy_and_grad(res.x, spec, 20)[0]
            row["ansatz"].append({"Nmax": nmax, "E_min": float(res.fun), "E_min_minus_ED": float(res.fun - e_ed),
                                  "E_recomputed_nquad20": e_check, "max_abs_grad": float(np.max(np.abs(res.jac))),
                                  "spec_at_minimum": unpack(spec, res.x), "seconds": round(time.time() - t0, 1)})
            print("N=4 omega=%.1f lam=%.2f Nmax=%d: E_min=%.8f  (ED %.8f, diff %+.2e; nquad20 check %+.1e)" % (
                omega, lam, nmax, res.fun, e_ed, res.fun - e_ed, e_check - res.fun), flush=True)
            with open("ansatz_optimum.json", "w") as f:
                json.dump(out | {"four_site_periodic": out["four_site_periodic"] + [row]}, f, indent=1)
        out["four_site_periodic"].append(row)
    with open("ansatz_optimum.json", "w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    main()
