#!/usr/bin/env python3
"""Exact diagonalization of the Holstein-Hubbard model.

    H = -t sum_{<ij> sigma} (c+_{i sigma} c_{j sigma} + h.c.) + U sum_i n_iu n_id
        + omega sum_i b+_i b_i - g_p sum_i (b+_i + b_i) n_i

The form is that of arXiv:1403.4150; the zero-point energy of the oscillators
is not included. There are zero or one electron of each spin (no fermion
signs). The phonons are truncated by the total phonon number <= M, and the
lowest eigenvalue of the sparse matrix is found by Lanczos (scipy eigsh).

Two phonon bases are available. Both span a subspace of the exact H, so both
energies are upper bounds of the ground-state energy and decrease
monotonically with M.
    basis="local"   b_i of every site; sum_i m_i <= M.
    basis="normal"  real orthogonal transformation b_mu = sum_i O[mu][i] b_i.
                    The uniform mode (mu=0) couples to the total electron
                    number only and is removed analytically:
                        E = E(other N-1 modes) - g_p^2 Ne^2 / (N omega)
                    with sum_mu m_mu <= M for the other modes. The basis does
                    not have to carry the uniform displacement, so the
                    convergence is much faster.

Conversion to the input convention of vmc.out
    x_i = q_i = (b_i + b+_i)/sqrt(2)  (T = identity),  s = 0
    -g_p (b+ + b) n = -sqrt(2) g_p x n   ->   g_input = -sqrt(2) g_p
    lambda = g_p^2/(2 t omega) = g_input^2/(4 t omega)
    omega b+b = omega/2 (-d^2/dq^2 + q^2 - 1)   (same energy origin)

Usage
    python ed_holstein.py --nsite 4 --periodic --t 1 --U 0 --omega 0.5 --gp 1 --nup 1 --ndn 1 --M 20 --basis normal
"""
from __future__ import annotations

import argparse
import json
import math

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

__all__ = ["chain_bonds", "phonon_states", "ground_state", "analytic_t0"]


def chain_bonds(nsite, periodic):
    """List of nearest-neighbour bonds. A two-site ring is refused, because it would count the same bond twice."""
    if nsite == 1:
        return []
    bonds = [(i, i + 1) for i in range(nsite - 1)]
    if periodic:
        if nsite == 2:
            raise ValueError("2-site periodic chain double counts the bond; use the open chain")
        bonds.append((nsite - 1, 0))
    return bonds


def phonon_states(nmode, mmax):
    """Enumerate the occupation numbers with sum m <= mmax. Shape (D, nmode)."""
    if nmode == 0:
        return np.zeros((1, 0), dtype=np.int64)
    states = np.arange(mmax + 1, dtype=np.int64).reshape(-1, 1)
    for _ in range(1, nmode):
        left = mmax - states.sum(axis=1)
        counts = left + 1
        rep = np.repeat(states, counts, axis=0)
        new = np.concatenate([np.arange(c, dtype=np.int64) for c in counts])
        states = np.concatenate([rep, new.reshape(-1, 1)], axis=1)
    return states


def _phonon_ops(states, mmax):
    """Annihilation operator of every mode (CSR) and the total phonon number. Creation out of the truncated space is dropped."""
    d, nmode = states.shape
    base = mmax + 1
    powers = base ** np.arange(nmode, dtype=np.int64)
    codes = states @ powers if nmode else np.zeros(d, dtype=np.int64)
    order = np.argsort(codes)
    sorted_codes = codes[order]
    ops = []
    for mu in range(nmode):
        src = np.nonzero(states[:, mu] > 0)[0]
        tgt_codes = codes[src] - powers[mu]
        pos = np.searchsorted(sorted_codes, tgt_codes)
        assert np.all(sorted_codes[pos] == tgt_codes)
        tgt = order[pos]
        data = np.sqrt(states[src, mu].astype(float))
        ops.append(sp.csr_matrix((data, (tgt, src)), shape=(d, d)))
    nph = states.sum(axis=1).astype(float)
    return ops, nph


def _electron_sector(nsite, bonds, t, u, nup, ndn):
    """Matrix of the electron part and the site occupations of every configuration. A configuration is (position of the up electron, position of the down electron)."""
    if nup not in (0, 1) or ndn not in (0, 1):
        raise ValueError("only nup, ndn in {0, 1} are supported (no fermion signs)")
    ups = list(range(nsite)) if nup else [None]
    dns = list(range(nsite)) if ndn else [None]
    cfgs = [(a, b) for a in ups for b in dns]
    index = {c: k for k, c in enumerate(cfgs)}
    ne = len(cfgs)
    h = np.zeros((ne, ne))
    occ = np.zeros((ne, nsite))
    for k, (a, b) in enumerate(cfgs):
        if a is not None:
            occ[k, a] += 1
        if b is not None:
            occ[k, b] += 1
        if a is not None and a == b:
            h[k, k] += u
        for (i, j) in bonds:
            for (p, q) in ((i, j), (j, i)):
                if a == p:
                    h[index[(q, b)], k] += -t
                if b == p:
                    h[index[(a, q)], k] += -t
    return h, occ, cfgs


def _orthogonal_with_uniform_row(nsite):
    """Real orthogonal matrix whose first row is uniform (1/sqrt(N))."""
    m = np.eye(nsite)
    m[:, 0] = 1.0
    qmat, _ = np.linalg.qr(m)
    o = qmat.T
    if o[0, 0] < 0:
        o[0] = -o[0]
    assert np.allclose(o[0], 1.0 / math.sqrt(nsite))
    assert np.allclose(o @ o.T, np.eye(nsite))
    return o


def ground_state(nsite, t, u, omega, gp, nup, ndn, mmax, periodic=True, basis="local",
                 observables=False, tol=1e-12, seed=20261212):
    """Return the lowest eigenvalue and related information.

    Keys of the returned dict: E, dim, basis, M, shift (the part removed analytically in the normal basis);
    with observables=True and basis="local" also the ground-state expectation values
    (with x_i = (b_i + b+_i)/sqrt(2)): x[i], xn[i][j], xx[i][j], n[i], docc, nph.
    """
    bonds = chain_bonds(nsite, periodic)
    h_el, occ, cfgs = _electron_sector(nsite, bonds, t, u, nup, ndn)
    ne = len(cfgs)
    nelec = nup + ndn

    if basis == "local":
        gamma = -gp * np.eye(nsite)          # gamma[mu][i]: coefficient of (b_mu + b+_mu) n_i
        shift = 0.0
    elif basis == "normal":
        o = _orthogonal_with_uniform_row(nsite)
        gamma = -gp * o[1:]
        shift = -gp * gp * nelec * nelec / (nsite * omega)
    else:
        raise ValueError("basis must be 'local' or 'normal'")
    nmode = gamma.shape[0]

    states = phonon_states(nmode, mmax)
    d_ph = states.shape[0]
    ops, nph = _phonon_ops(states, mmax)
    eye_p = sp.identity(d_ph, format="csr")
    eye_e = sp.identity(ne, format="csr")
    h = sp.kron(sp.csr_matrix(h_el), eye_p, format="csr") + sp.kron(eye_e, sp.diags(omega * nph), format="csr")
    for mu in range(nmode):
        diag = occ @ gamma[mu]
        if np.any(diag != 0):
            h = h + sp.kron(sp.diags(diag), ops[mu] + ops[mu].T, format="csr")
    dim = h.shape[0]

    if dim <= 400:
        w, v = np.linalg.eigh(h.toarray())
        e0, vec = float(w[0]), v[:, 0]
    else:
        rng = np.random.default_rng(seed)
        ncv = min(dim - 1, 40)
        w, v = eigsh(h, k=1, which="SA", tol=tol, ncv=ncv, v0=rng.standard_normal(dim), maxiter=200000)
        e0, vec = float(w[0]), v[:, 0]
    resid = float(np.linalg.norm(h @ vec - e0 * vec))

    out = {"E": e0 + shift, "E_reduced": e0, "shift": shift, "dim": dim, "nnz": int(h.nnz), "basis": basis,
           "M": mmax, "residual": resid,
           "params": {"nsite": nsite, "periodic": bool(periodic), "t": t, "U": u, "omega": omega, "gp": gp,
                      "nup": nup, "ndn": ndn}}

    if observables and basis == "local":
        psi = vec.reshape(ne, d_ph)
        wcfg = np.sum(psi * psi, axis=1)
        out["n"] = (wcfg @ occ).tolist()
        out["docc"] = float(sum(wcfg[k] for k, (a, b) in enumerate(cfgs) if a is not None and a == b))
        out["nph"] = float(np.sum(psi * psi * nph[None, :]))
        # The state is truncated at M, but x_i|psi> can reach M+1.
        # Keep this shell when forming inner products, including i != j.
        extended = phonon_states(nmode, mmax + 1)
        xops, total = _phonon_ops(extended, mmax + 1)
        inside = total <= mmax
        assert np.array_equal(extended[inside], states)
        xpsi = [((op + op.T)[:, inside] @ psi.T).T / math.sqrt(2.0) for op in xops]
        out["x"] = [float(np.sum(psi * x[:, inside])) for x in xpsi]
        out["xn"] = [((psi * x[:, inside]).sum(axis=1) @ occ).tolist() for x in xpsi]
        out["xx"] = [[float(np.sum(x * y)) for y in xpsi] for x in xpsi]
        out["top_shell_weight"] = float(np.sum(psi[:, nph == mmax] ** 2))
    return out


def analytic_t0(nsite, u, omega, gp, nup, ndn):
    """Ground-state energy at t = 0: -g_p^2 n_i^2/omega (+U) for n_i electrons on site i."""
    e_pol = -gp * gp / omega
    if nup + ndn == 0:
        return 0.0
    if nup + ndn == 1:
        return e_pol
    same = 4.0 * e_pol + u
    diff = 2.0 * e_pol
    return min(same, diff) if nsite >= 2 else same


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nsite", type=int, default=4)
    ap.add_argument("--periodic", action="store_true")
    ap.add_argument("--t", type=float, default=1.0)
    ap.add_argument("--U", type=float, default=0.0)
    ap.add_argument("--omega", type=float, required=True)
    ap.add_argument("--gp", type=float, default=None, help="g_p (paper convention)")
    ap.add_argument("--lam", type=float, default=None, help="lambda = g_p^2/(2 t omega); alternative to --gp")
    ap.add_argument("--nup", type=int, default=1)
    ap.add_argument("--ndn", type=int, default=1)
    ap.add_argument("--M", type=int, default=20)
    ap.add_argument("--basis", choices=["local", "normal"], default="normal")
    ap.add_argument("--observables", action="store_true")
    args = ap.parse_args(argv)
    if (args.gp is None) == (args.lam is None):
        ap.error("give exactly one of --gp and --lam")
    gp = args.gp if args.gp is not None else math.sqrt(2.0 * args.t * args.omega * args.lam)
    res = ground_state(args.nsite, args.t, args.U, args.omega, gp, args.nup, args.ndn, args.M,
                       periodic=args.periodic, basis=args.basis, observables=args.observables)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
