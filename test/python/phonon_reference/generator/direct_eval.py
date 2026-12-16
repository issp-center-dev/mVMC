#!/usr/bin/env python3
"""Direct evaluation of the electron-phonon wave function of vmc.out.

The reference values of the electron-phonon tests are made with this program.
It is written from the definition of the model and of the wave function alone
and shares no code with vmc.out.

System: N sites, one up and one down electron. The electron configurations
(a, b) = (site of the up electron, site of the down electron) are enumerated,
and the normal coordinates q_k are integrated by Gauss-Hermite quadrature.

Wave function
    Psi(a,b,q) = F[a][b] * prod_k phi_k(q_k)
                 * exp[ sum_{i,r} alpha[i][r] n_i x_r + sum_r beta[r] x_r ]
    phi_k(q)   = exp(-q^2/2) * sum_n c[k][n] Ht_n(q),  Ht_n = H_n / sqrt(2^n n!)
    x_r        = sum_k T[k][r] q_k,   n_i = delta(i,a) + delta(i,b)

Hamiltonian (the zero-point energy of the oscillators is not included)
    H = sum_sigma sum_ij h_ij c+_{i sigma} c_{j sigma} + sum_i U_i n_iu n_id
        + sum_k omega_k/2 (-d^2/dq_k^2 + q_k^2 - 1)
        + sum_{r,i} g[r][i] x_r n_i - sum_r s[r] x_r
        + sum_r (delta_a[r] x_r^2 + b[r] x_r^4)
        + sum_{i<j,s,r} h_bond[i,j,s,r] x_r (c+_is c_js + c+_js c_is)

Method
    No division by the wave function. psit = Psi * exp(+sum q^2/2) is kept as
    an array on the quadrature grid; H psit and d psit/dp are built in the same
    form, and the expectation values are inner products:
        <E_loc>       = <Psi|H Psi>/<Psi|Psi>
        <E_loc^2>     = <H Psi|H Psi>/<Psi|Psi>
        <O_p>         = <Psi|d_p Psi>/<Psi|Psi>
        <E_loc O_p>   = <H Psi|d_p Psi>/<Psi|Psi>
        <O_p O_p'>    = <d_p Psi|d_p' Psi>/<Psi|Psi>
    The integrands are exp(-q^2) x (polynomial) x exp(c q), for which the
    Gauss-Hermite quadrature converges quickly.

Order of the parameters (index of O, EO, OO and grad)
    c[k][n] (k outer) -> alpha[i][r] (i outer) -> beta[r] -> F[i][j] (i outer)

Usage
    python direct_eval.py spec.json -o result.json [--nquad 80]
"""
from __future__ import annotations

import argparse
import json
import math
import sys

import numpy as np
from scipy.special import roots_hermite

__all__ = [
    "hermite_normalized", "poly_and_derivs", "Model", "Amplitudes",
    "gauss_hermite_grid", "expectation", "evaluate_points", "run", "param_list",
]


# ----------------------------------------------------------------------
# Hermite functions
# ----------------------------------------------------------------------
def hermite_normalized(nmax, x):
    """Ht_n(x) = H_n(x)/sqrt(2^n n!) for n = 0..nmax; H_n are the physicists' Hermite polynomials.

    Recurrence: Ht_{n+1} = sqrt(2/(n+1)) x Ht_n - sqrt(n/(n+1)) Ht_{n-1}.
    The result has the shape (nmax+1,) + x.shape.
    """
    x = np.asarray(x)
    out = np.empty((nmax + 1,) + x.shape, dtype=np.result_type(x.dtype, np.float64))
    out[0] = 1.0
    if nmax >= 1:
        out[1] = math.sqrt(2.0) * x
    for n in range(1, nmax):
        out[n + 1] = math.sqrt(2.0 / (n + 1)) * x * out[n] - math.sqrt(n / (n + 1.0)) * out[n - 1]
    return out


def poly_and_derivs(c, x):
    """Return P(x) = sum_n c[n] Ht_n(x), P', P'' and the table of Ht_n(x).

    Ht_n' = sqrt(2n) Ht_{n-1},  Ht_n'' = 2 sqrt(n(n-1)) Ht_{n-2}.
    """
    c = np.asarray(c)
    x = np.asarray(x)
    nmax = len(c) - 1
    hn = hermite_normalized(nmax, x)
    dtype = np.result_type(c.dtype, hn.dtype)
    p = np.zeros(x.shape, dtype=dtype)
    dp = np.zeros(x.shape, dtype=dtype)
    d2p = np.zeros(x.shape, dtype=dtype)
    for n in range(nmax + 1):
        p = p + c[n] * hn[n]
        if n >= 1:
            dp = dp + c[n] * math.sqrt(2.0 * n) * hn[n - 1]
        if n >= 2:
            d2p = d2p + c[n] * 2.0 * math.sqrt(n * (n - 1.0)) * hn[n - 2]
    return p, dp, d2p, hn


# ----------------------------------------------------------------------
# Parameters of the model and of the wave function
# ----------------------------------------------------------------------
class Model:
    """Turn a spec (dict) into arrays. Complex input is passed through (for complex-step derivatives)."""

    def __init__(self, spec):
        n = int(spec["nsite"])
        self.N = n
        self.omega = np.asarray(spec["omega"])
        self.K = len(self.omega)
        self.T = np.asarray(spec["T"])
        if self.T.ndim != 2 or self.T.shape[0] != self.K:
            raise ValueError("T must be a K x R matrix (T[k][r])")
        self.R = self.T.shape[1]

        hop = spec.get("hop", [])
        is_cplx = any(isinstance(v, complex) for (_, _, v) in hop)
        self.h = np.zeros((n, n), dtype=complex if is_cplx else float)
        for i, j, v in hop:
            self.h[int(i), int(j)] += v

        u = spec.get("U", 0.0)
        self.U = np.full(n, u) if np.ndim(u) == 0 else np.asarray(u)
        if self.U.shape != (n,):
            raise ValueError("U must be a scalar or a list of length nsite")

        self.g = np.asarray(spec["g"]) if "g" in spec else np.zeros((self.R, n))
        self.bonds = spec.get("bonds", [])  # i, j, spin, displacement, h
        self.anharmonic = spec.get("anharmonic", [])  # displacement, delta_a, b
        self.s = np.asarray(spec["s"]) if "s" in spec else np.zeros(self.R)
        self.c = [np.asarray(ck) for ck in spec["c"]]
        self.alpha = np.asarray(spec["alpha"]) if "alpha" in spec else np.zeros((n, self.R))
        self.beta = np.asarray(spec["beta"]) if "beta" in spec else np.zeros(self.R)
        self.F = np.asarray(spec["F"])

        if self.g.shape != (self.R, n):
            raise ValueError("g must be R x nsite (g[r][i])")
        if self.s.shape != (self.R,):
            raise ValueError("s must have length R")
        if len(self.c) != self.K:
            raise ValueError("c must have one coefficient list per mode")
        if self.alpha.shape != (n, self.R):
            raise ValueError("alpha must be nsite x R (alpha[i][r])")
        if self.beta.shape != (self.R,):
            raise ValueError("beta must have length R")
        if self.F.shape != (n, n):
            raise ValueError("F must be nsite x nsite (F[up][dn])")

        # occ[a,b,i] = n_i for the configuration (up at a, down at b)
        self.occ = np.zeros((n, n, n))
        for a in range(n):
            for b in range(n):
                self.occ[a, b, a] += 1.0
                self.occ[a, b, b] += 1.0
        # B[a,b,r] = sum_i alpha[i][r] n_i + beta[r]   (coefficient of x_r)
        self.B = np.einsum("abi,ir->abr", self.occ, self.alpha) + self.beta
        # A[a,b,k] = sum_r T[k][r] B[a,b,r]            (coefficient of q_k)
        self.A = np.einsum("kr,abr->abk", self.T, self.B)
        # gn[a,b,r] = sum_i g[r][i] n_i
        self.gn = np.einsum("ri,abi->abr", self.g, self.occ)


def param_list(model):
    """Order of the parameters. Each entry is (kind, tuple of indices)."""
    out = []
    for k in range(model.K):
        for n in range(len(model.c[k])):
            out.append(("c", (k, n)))
    for i in range(model.N):
        for r in range(model.R):
            out.append(("alpha", (i, r)))
    for r in range(model.R):
        out.append(("beta", (r,)))
    for i in range(model.N):
        for j in range(model.N):
            out.append(("F", (i, j)))
    return out


# ----------------------------------------------------------------------
# Amplitudes on the grid
# ----------------------------------------------------------------------
class _Grid:
    def __init__(self, nodes, weights):
        self.nodes = [np.atleast_1d(np.asarray(x)) for x in nodes]
        self.weights = [np.atleast_1d(np.asarray(w)) for w in weights]
        self.K = len(self.nodes)

    def bc(self, arr1d, k):
        """(n_k,) -> (1,1,1,..,n_k,..,1)"""
        shp = (1, 1) + tuple(len(self.nodes[kk]) if kk == k else 1 for kk in range(self.K))
        return np.asarray(arr1d).reshape(shp)

    def bcm(self, arr, k):
        """(N,N,n_k) -> (N,N,1,..,n_k,..,1)"""
        shp = arr.shape[:2] + tuple(arr.shape[2] if kk == k else 1 for kk in range(self.K))
        return arr.reshape(shp)

    def weight_tensor(self):
        out = 1.0
        for k in range(self.K):
            out = out * self.bc(self.weights[k], k)
        return out


def gauss_hermite_grid(nmode, nquad):
    """Tensor grid of Gauss-Hermite points for the weight exp(-q^2) (the same number for every mode)."""
    x, w = roots_hermite(nquad)
    return _Grid([x] * nmode, [w] * nmode)


class Amplitudes:
    """psit = Psi * exp(+sum_k q_k^2/2), and H and the derivatives applied to it, on the grid.

    The arrays have the shape (N, N, n_1, ..., n_K); the first two axes are (site of the up electron, site of the down electron).
    """

    def __init__(self, model, grid):
        m = model
        self.m = m
        self.grid = grid
        if grid.K != m.K:
            raise ValueError("grid and model have different numbers of modes")
        self.P, self.dP, self.d2P, self.Hn, self.E, self.M = [], [], [], [], [], []
        for k in range(m.K):
            x = grid.nodes[k]
            p, dp, d2p, hn = poly_and_derivs(m.c[k], x)
            e = np.exp(m.A[:, :, k][:, :, None] * x[None, None, :])  # (N,N,n_k)
            self.P.append(p)
            self.dP.append(dp)
            self.d2P.append(d2p)
            self.Hn.append(hn)
            self.E.append(e)
            self.M.append(p[None, None, :] * e)
        self.q = [grid.bc(grid.nodes[k], k) for k in range(m.K)]
        self.x = [sum(m.T[k, r] * self.q[k] for k in range(m.K)) for r in range(m.R)]
        self._tail = (1,) * m.K
        self.Fb = m.F.reshape(m.F.shape + self._tail)
        self.prodM = self._prod(self.M)
        self.psi = self.Fb * self.prodM

    def _prod(self, facs):
        out = 1.0
        for k, f in enumerate(facs):
            out = out * self.grid.bcm(f, k)
        return out

    def _ab(self, arr_ab):
        return arr_ab.reshape(arr_ab.shape + self._tail)

    # ---- the terms of the Hamiltonian applied to psit ----
    def H_osc(self):
        """Oscillator terms including the potential corrections, applied to Psi
        and multiplied by exp(+q^2/2).

        For f(q) = exp(-q^2/2 + A q) P(q),
        (-f'' + q^2 f - f) = exp(-q^2/2 + A q) [ (2 A q - A^2) P - 2 (A - q) P' - P'' ].
        """
        m = self.m
        out = 0.0
        for k in range(m.K):
            a = m.A[:, :, k][:, :, None]
            x = self.grid.nodes[k][None, None, :]
            qk = self.E[k] * ((2.0 * a * x - a * a) * self.P[k] - 2.0 * (a - x) * self.dP[k] - self.d2P[k])
            facs = list(self.M)
            facs[k] = qk
            out = out + 0.5 * m.omega[k] * self.Fb * self._prod(facs)
        for r, delta_a, b in m.anharmonic:
            out += (delta_a * self.x[r]**2 + b * self.x[r]**4) * self.psi
        return out

    def H_g(self):
        m = self.m
        coef = sum(self._ab(m.gn[:, :, r]) * self.x[r] for r in range(m.R))
        return coef * self.psi

    def H_s(self):
        m = self.m
        coef = sum(m.s[r] * self.x[r] for r in range(m.R))
        return -coef * self.psi

    def H_hop(self):
        """<a,b| sum_sigma sum_ij h_ij c+_i c_j |Psi> = sum_j h[a][j] Psi(j,b) + sum_j h[b][j] Psi(a,j)"""
        h = self.m.h
        out = np.einsum("ac,cb...->ab...", h, self.psi) + np.einsum("bc,ac...->ab...", h, self.psi)
        for i, j, spin, r, coeff in self.m.bonds:
            # Exchange the amplitudes on the two sites along the selected spin axis.
            dest = out.swapaxes(0, spin)
            psi = self.psi.swapaxes(0, spin)
            scale = coeff * self.x[r][0, 0]
            dest[i] += scale * psi[j]
            dest[j] += scale * psi[i]
        return out

    def H_U(self):
        m = self.m
        out = np.zeros_like(self.psi)
        for a in range(m.N):
            out[a, a] = m.U[a] * self.psi[a, a]
        return out

    def H_parts(self):
        return {"hop": self.H_hop(), "U": self.H_U(), "ph": self.H_osc(), "g": self.H_g(), "s": self.H_s()}

    # ---- derivatives with respect to the parameters ----
    def dpsi(self, kind, idx):
        m = self.m
        if kind == "c":
            k, n = idx
            facs = list(self.M)
            facs[k] = self.Hn[k][n][None, None, :] * self.E[k]
            return self.Fb * self._prod(facs)
        if kind == "alpha":
            i, r = idx
            return self._ab(m.occ[:, :, i]) * self.x[r] * self.psi
        if kind == "beta":
            (r,) = idx
            return self.x[r] * self.psi
        if kind == "F":
            i, j = idx
            out = np.zeros_like(self.psi)
            out[i, j] = np.broadcast_to(self.prodM, self.psi.shape)[i, j]
            return out
        raise ValueError(kind)


def apply_cdag_c(phi, i, j, s):
    """(c+_{i s} c_{j s} Phi)(a,b); s=0 is up, s=1 is down.

    <a,b| c+_{i up} c_{j up} |Phi> = delta(a,i) Phi(j,b), and likewise for down (no sign appears).
    """
    out = np.zeros_like(phi)
    if s == 0:
        out[i] = phi[j]
    elif s == 1:
        out[:, i] = phi[:, j]
    else:
        raise ValueError("spin index must be 0 (up) or 1 (down)")
    return out


# ----------------------------------------------------------------------
# Expectation values
# ----------------------------------------------------------------------
def expectation(model, nquad=80, green2=None, want_OO=True):
    m = model
    grid = gauss_hermite_grid(m.K, nquad)
    amp = Amplitudes(m, grid)
    w = grid.weight_tensor()

    def ip(x, y):
        return np.sum(x * y * w)

    psi = amp.psi
    norm = ip(psi, psi)
    parts = amp.H_parts()
    hpsi = sum(parts.values())

    res = {}
    res["norm"] = norm
    res["E_parts"] = {k: ip(psi, v) / norm for k, v in parts.items()}
    res["E_total"] = ip(psi, hpsi) / norm
    res["E2"] = ip(hpsi, hpsi) / norm
    res["var"] = res["E2"] - res["E_total"] ** 2

    psi2w = psi * psi * w
    cfg = np.sum(psi2w, axis=tuple(range(2, 2 + m.K)))  # (N,N) weight of each configuration
    res["config_weight"] = cfg / norm
    res["n"] = np.einsum("ab,abi->i", cfg, m.occ) / norm
    res["docc"] = np.array([cfg[a, a] for a in range(m.N)]) / norm
    res["docc_total"] = np.sum(res["docc"])

    occ_b = [amp._ab(m.occ[:, :, i]) for i in range(m.N)]
    res["x"] = np.array([np.sum(psi2w * amp.x[r]) for r in range(m.R)]) / norm
    res["xn"] = np.array([[np.sum(psi2w * amp.x[r] * occ_b[i]) for i in range(m.N)] for r in range(m.R)]) / norm
    res["xx"] = np.array([[np.sum(psi2w * amp.x[r] * amp.x[r2]) for r2 in range(m.R)] for r in range(m.R)]) / norm
    res["q"] = np.array([np.sum(psi2w * amp.q[k]) for k in range(m.K)]) / norm
    res["qq"] = np.array([[np.sum(psi2w * amp.q[k] * amp.q[k2]) for k2 in range(m.K)] for k in range(m.K)]) / norm

    g1 = np.zeros((2, m.N, m.N), dtype=psi.dtype)
    for s in range(2):
        for i in range(m.N):
            for j in range(m.N):
                g1[s, i, j] = ip(psi, apply_cdag_c(psi, i, j, s)) / norm
    res["green1"] = g1

    g2 = []
    for tup in (green2 or []):
        i, j, s, k, l, t = [int(v) for v in tup]
        val = ip(psi, apply_cdag_c(apply_cdag_c(psi, k, l, t), i, j, s)) / norm
        g2.append({"idx": [i, j, s, k, l, t], "value": val})
    res["green2"] = g2

    plist = param_list(m)
    res["params"] = [{"name": k, "idx": list(idx)} for k, idx in plist]
    # with want_OO=False the derivative arrays are not kept (so that four sites and four modes fit into memory)
    d = []
    o_list, eo_list = [], []
    for k, idx in plist:
        dp = amp.dpsi(k, idx)
        o_list.append(ip(psi, dp) / norm)
        eo_list.append(ip(hpsi, dp) / norm)
        if want_OO:
            d.append(dp)
    o = np.array(o_list)
    eo = np.array(eo_list)
    res["O"] = o
    res["EO"] = eo
    res["grad"] = 2.0 * (eo - res["E_total"] * o)
    if want_OO:
        npar = len(d)
        oo = np.zeros((npar, npar), dtype=psi.dtype)
        for p in range(npar):
            for p2 in range(p, npar):
                oo[p, p2] = oo[p2, p] = ip(d[p], d[p2]) / norm
        res["OO"] = oo
    res["nquad"] = nquad
    return res


# ----------------------------------------------------------------------
# Local quantities at given points
# ----------------------------------------------------------------------
def evaluate_points(model, points):
    m = model
    plist = param_list(m)
    out = []
    for pt in points:
        a, b = int(pt["up"]), int(pt["dn"])
        q = np.asarray(pt["q"], dtype=float)
        if q.shape != (m.K,):
            raise ValueError("eval point q must have one value per mode")
        grid = _Grid([np.array([qk]) for qk in q], [np.array([1.0])] * m.K)
        amp = Amplitudes(m, grid)
        zero = (0,) * m.K
        psi_all = amp.psi[(slice(None), slice(None)) + zero]  # (N,N) at this q
        psit = psi_all[a, b]
        x = np.array([m.T[:, r] @ q for r in range(m.R)])
        rec = {"up": a, "dn": b, "q": q.tolist(), "x": x}
        rec["psi_is_zero"] = bool(psit == 0)
        if psit != 0:
            rec["logabs_psi"] = math.log(abs(psit)) - 0.5 * float(q @ q)
            rec["sign"] = 1 if psit > 0 else -1
        else:
            rec["logabs_psi"] = None
            rec["sign"] = 0

        p = np.array([amp.P[k][0] for k in range(m.K)])
        dp = np.array([amp.dP[k][0] for k in range(m.K)])
        d2p = np.array([amp.d2P[k][0] for k in range(m.K)])
        rec["P"] = p
        rec["phi"] = np.exp(-0.5 * q * q) * p
        rec["A"] = m.A[a, b, :]
        with np.errstate(divide="ignore", invalid="ignore"):
            rec["dphi_over_phi"] = -q + dp / p
            rec["d2phi_over_phi"] = q * q - 1.0 - 2.0 * q * dp / p + d2p / p

        if psit != 0:
            parts = amp.H_parts()
            eparts = {k: v[(a, b) + zero] / psit for k, v in parts.items()}
            rec["E_loc_parts"] = eparts
            rec["E_loc"] = sum(eparts.values())
            rec["O"] = np.array([amp.dpsi(k, idx)[(a, b) + zero] / psit for k, idx in plist])
            hops = []
            for s in range(2):
                frm = a if s == 0 else b
                for to in range(m.N):
                    if to == frm:
                        continue
                    a2, b2 = (to, b) if s == 0 else (a, to)
                    dn = m.occ[a2, b2] - m.occ[a, b]
                    hops.append({
                        "spin": s, "from": frm, "to": to,
                        "ratio": psi_all[a2, b2] / psit,
                        "ratio_el": m.F[a2, b2] / m.F[a, b],
                        "ratio_eph": math.exp(float(np.real(np.einsum("i,ir,r->", dn, m.alpha, x)))),
                    })
            rec["hops"] = hops
        else:
            rec["E_loc_parts"] = None
            rec["E_loc"] = None
            rec["O"] = None
            rec["hops"] = None
        out.append(rec)
    return out


# ----------------------------------------------------------------------
# Input and output
# ----------------------------------------------------------------------
def _jsonable(v):
    if isinstance(v, dict):
        return {k: _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    if isinstance(v, np.ndarray):
        return _jsonable(v.tolist())
    if isinstance(v, (np.floating, float)):
        f = float(v)
        return f if math.isfinite(f) else None
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.bool_,)):
        return bool(v)
    if isinstance(v, (complex, np.complexfloating)):
        if abs(v.imag) > 0:
            raise ValueError("complex value in output")
        return float(v.real)
    return v


def run(spec, nquad=80, want_OO=True):
    """spec (dict) -> result (a dict that can be written as JSON)."""
    model = Model(spec)
    res = expectation(model, nquad=nquad, green2=spec.get("green2"), want_OO=want_OO)
    res["eval_points"] = evaluate_points(model, spec.get("eval_points", []))
    res["conventions"] = {
        "energy_origin": "zero-point energy excluded: omega/2(-d2/dq2 + q2 - 1) = omega b+b",
        "param_order": "c[k][n] (k outer), alpha[i][r] (i outer), beta[r], F[i][j] (i outer)",
        "green1": "green1[s][i][j] = <c+_{i s} c_{j s}>, s=0 up, s=1 down",
        "green2": "<c+_{i s} c_{j s} c+_{k t} c_{l t}> for idx=[i,j,s,k,l,t]",
        "O": "O_p = d log Psi / d p",
        "grad": "2(<E_loc O_p> - <E_loc><O_p>) = dE/dp",
        "hops.ratio": "Psi(nu',q)/Psi(nu,q) with one electron of the given spin moved from->to",
    }
    return _jsonable(res)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("spec", help="spec JSON")
    ap.add_argument("-o", "--output", help="result JSON (default: stdout)")
    ap.add_argument("--nquad", type=int, default=80, help="Gauss-Hermite points per mode (default 80)")
    ap.add_argument("--no-OO", action="store_true", help="skip the <O_p O_p'> matrix")
    args = ap.parse_args(argv)
    with open(args.spec) as f:
        spec = json.load(f)
    res = run(spec, nquad=args.nquad, want_OO=not args.no_OO)
    txt = json.dumps(res, indent=1)
    if args.output:
        with open(args.output, "w") as f:
            f.write(txt + "\n")
    else:
        sys.stdout.write(txt + "\n")


if __name__ == "__main__":
    main()
