#!/usr/bin/env python3
"""Reference values of the electron-phonon test case with four electrons (case4e).

Four sites on a ring, two up and two down electrons, two phonon modes with a
non-orthogonal mode transformation, site-dependent U, a real pair amplitude,
one Gutzwiller and two Jastrow factors.

The values are computed without vmc.out and without the phonon code of mVMC:

  - the 36 electron configurations are enumerated; the electron part of the
    amplitude is det F[up sites, down sites] times the Gutzwiller-Jastrow factor
  - each oscillator is represented in the number basis |0> ... |cut-1>.
    The eigenvectors of (a + a^dagger)/sqrt(2) give the coordinate grid, on
    which the correlation factor exp[...] is diagonal. The oscillator energy
    is the number operator itself, so no derivative with respect to a
    coordinate and no local ratio is used.

Three checks are made before the values are written:

  1. the two-site references case2a/case2b (Gauss-Hermite quadrature, made by
     make_cases.py) are reproduced
  2. the result does not change with the size of the number basis
  3. grad = dE/dp agrees with a finite difference of the energy

usage: make_case4e.py OUTPUT_DIR [--reference-dir DIR_WITH_case2a_spec.json]
"""
import argparse
import json
import os
from itertools import combinations, product

import numpy as np

CUT = 32


def case4e():
    ns = 4
    bonds = [(i, (i + 1) % ns) for i in range(ns)]
    hop = [[i, j, -1.0] for i, j in bonds] + [[j, i, -1.0] for i, j in bonds]
    quads = [(0, 1, 2, 3), (1, 0, 3, 2), (3, 1, 0, 2), (1, 2, 3, 0), (0, 0, 2, 3),
             (0, 1, 1, 2), (0, 1, 2, 0), (0, 1, 1, 0), (2, 3, 2, 3), (2, 3, 3, 3)]
    green2 = [[i, j, s, k, l, t] for (i, j, k, l) in quads
              for s, t in product(range(2), repeat=2)]
    # Jastrow index of the pair (i, j): 0 nearest neighbours, 1 opposite sites
    jidx = [[-1 if i == j else int(abs(i - j) == 2) for j in range(ns)] for i in range(ns)]
    return dict(
        name="case4e", nsite=ns, nup=2, hop=hop, U=[1.3, 0.7, 1.2, 1.8],
        omega=[1.0, 1.7], T=[[0.9, 0.4], [-0.3, 1.1]],
        g=[[0.5, -0.2, 0.1, -0.3], [0.15, 0.6, -0.35, 0.2]], s=[0.1, -0.25],
        c=[[1.0, 0.14], [1.0, -0.12, 0.03]],
        alpha=[[-0.25, 0.08], [0.05, -0.3], [0.18, 0.07], [-0.12, 0.28]],
        beta=[0.07, -0.12],
        F=[[1.0, -0.6, 0.3, 0.7], [0.4, 1.2, -0.8, 0.5],
           [0.6, 0.25, 1.3, -0.4], [-0.55, 0.8, 0.5, 1.1]],
        gutzwiller=dict(idx=[0, 0, 0, 0], value=[-0.32]),
        jastrow=dict(idx=jidx, value=[0.19, -0.11]),
        green2=green2)


def parameter_names(spec):
    ns, nm = spec["nsite"], len(spec["omega"])
    names = [dict(name="c", idx=[k, n]) for k in range(nm) for n in range(len(spec["c"][k]))]
    names += [dict(name="alpha", idx=[i, r]) for i in range(ns) for r in range(nm)]
    names += [dict(name="beta", idx=[r]) for r in range(nm)]
    names += [dict(name="F", idx=[i, j]) for i in range(ns) for j in range(ns)]
    names += [dict(name="gutzwiller", idx=[a]) for a in range(len(gutzwiller(spec)[1]))]
    names += [dict(name="jastrow", idx=[a]) for a in range(len(jastrow(spec)[1]))]
    return names


def gutzwiller(spec):
    g = spec.get("gutzwiller")
    return (g["idx"], g["value"]) if g else ([], [])


def jastrow(spec):
    j = spec.get("jastrow")
    return (j["idx"], j["value"]) if j else ([], [])


def expectation(spec, cut=CUT, products=False):
    """Exact expectation values. With products=True the result also holds
    green1_product[a][b] = <G_a G_b>, the average of the product of two local
    one-body Green functions in the form vmc.out evaluates them,
    G_a(x) = <Psi|c+_{i s} c_{j s}|x>/<Psi|x> = Psi(x with the electron moved
    from j to i)/Psi(x), with a = (s*nsite + i)*nsite + j. With the matrix A of
    c+_{i s} c_{j s} it equals sum_x (A^T Psi)(x) (B^T Psi)(x) / norm. (The
    other form, <x|c+ c|Psi>/<x|Psi>, has the same average but other products.)"""
    ns, nup, nm = spec["nsite"], spec.get("nup", 1), len(spec["omega"])
    alpha = np.array(spec["alpha"]) if spec.get("alpha") is not None else np.zeros((ns, nm))
    beta = np.array(spec["beta"]) if spec.get("beta") is not None else np.zeros(nm)
    gcoup, shift = np.array(spec["g"]), np.array(spec["s"])
    gidx, gval = gutzwiller(spec)
    jidx, jval = jastrow(spec)

    # one oscillator: number basis -> coordinate grid
    a = np.diag(np.sqrt(np.arange(1, cut) / 2.0), 1)
    grid, vec = np.linalg.eigh(a + a.T)
    vec = vec * np.sign(vec[0])             # vec[n, m] = <n | grid point m>
    number = (vec.T * np.arange(cut)) @ vec  # number operator on the grid

    index = np.array(list(product(range(cut), repeat=nm)))   # [point, mode]
    q = grid[index]                                           # [point, mode]
    x = q @ np.array(spec["T"])                               # [point, disp]
    basis = [vec[:len(spec["c"][k])][:, index[:, k]] for k in range(nm)]  # [n, point]
    mode_amp = [np.array(spec["c"][k]) @ basis[k] for k in range(nm)]
    osc = np.prod(mode_amp, axis=0)
    dcoeff = []
    for k in range(nm):
        others = np.prod([mode_amp[m] for m in range(nm) if m != k], axis=0) \
            if nm > 1 else np.ones_like(osc)
        dcoeff.append(basis[k] * others)
    dcoeff = np.vstack(dcoeff)

    configs = list(product(combinations(range(ns), nup), repeat=2))
    bits = [sum(1 << i for i in u) + sum(1 << (i + ns) for i in d) for u, d in configs]

    def hop_operator(i, j, spin):
        """c^dagger_{i spin} c_{j spin} in the configuration basis; the orbitals
        are ordered by bit (all up sites, then all down sites)."""
        mat = np.zeros((len(bits), len(bits)))
        src, dst = 1 << (j + spin * ns), 1 << (i + spin * ns)
        for col, z in enumerate(bits):
            if z & src and not (z ^ src) & dst:
                mid = z ^ src
                sign = (-1) ** (bin(z & (src - 1)).count("1") + bin(mid & (dst - 1)).count("1"))
                mat[bits.index(mid | dst), col] = sign
        return mat

    ops = {(i, j, t): hop_operator(i, j, t)
           for i, j, t in product(range(ns), range(ns), range(2))}
    hkin = sum(val * ops[i, j, t] for i, j, val in spec["hop"] for t in (0, 1))
    F = np.array(spec["F"])

    wave, der, den, doub = [], [], [], []
    for u, d in configs:
        n = np.bincount(u + d, minlength=ns)
        db = (n == 2).astype(float)
        den.append(n)
        doub.append(db)
        sub = F[np.ix_(u, d)]
        det = np.linalg.det(sub)
        cofactor = np.zeros_like(F)
        cofactor[np.ix_(u, d)] = det * np.linalg.inv(sub).T
        pg = [sum(db[i] for i in range(ns) if gidx[i] == t) for t in range(len(gval))]
        pj = [sum((n[i] - 1) * (n[j] - 1) for i in range(ns) for j in range(i + 1, ns)
                  if jidx[i][j] == t) for t in range(len(jval))]
        proj = np.array(pg + pj, dtype=float)
        logfac = x @ (n @ alpha + beta) + float(np.dot(list(gval) + list(jval), proj))
        w = np.exp(logfac)
        psi = det * osc * w
        wave.append(psi)
        blocks = [dcoeff * det * w,
                  np.vstack([ni * x.T for ni in n]) * psi,
                  x.T * psi,
                  cofactor.reshape(-1, 1) * osc * w]
        if len(proj):
            blocks.append(np.outer(proj, psi))
        der.append(np.vstack(blocks))
    wave = np.array(wave)                       # [config, point]
    den, doub = np.array(den), np.array(doub)
    deriv = np.array(der).transpose(1, 0, 2).reshape(len(der[0]), -1)
    norm = (wave ** 2).sum()
    weights = wave ** 2 / norm
    overlap = wave @ wave.T / norm

    shape = (len(configs),) + (cut,) * nm
    tensor = wave.reshape(shape)
    hph = np.zeros(shape)
    for k in range(nm):
        hph += spec["omega"][k] * np.moveaxis(
            np.tensordot(number, tensor, axes=([1], [k + 1])), 0, k + 1)
    terms = dict(
        hop=hkin @ wave,
        U=(doub @ np.array(spec["U"]))[:, None] * wave,
        ph=hph.reshape(wave.shape),
        g=wave * (den @ gcoup.T @ x.T),
        s=-wave * (x @ shift))
    hpsi = sum(terms.values())
    E = float(np.sum(wave * hpsi) / norm)
    E2 = float(np.sum(hpsi ** 2) / norm)
    O = deriv @ wave.ravel() / norm
    EO = deriv @ hpsi.ravel() / norm
    OO = deriv @ deriv.T / norm
    green1 = np.array([np.sum(ops[i, j, t] * overlap)
                       for t, i, j in product(range(2), range(ns), range(ns))]).reshape(2, ns, ns)
    green2 = [dict(idx=list(e), value=float(np.sum((ops[e[0], e[1], e[2]] @ ops[e[3], e[4], e[5]])
                                                   * overlap)))
              for e in spec.get("green2", [])]
    wq = weights.sum(0)
    extra = {}
    if products:
        applied = np.array([(ops[i, j, t].T @ wave).ravel()
                            for t, i, j in product(range(2), range(ns), range(ns))])
        extra["green1_product"] = (applied @ applied.T / norm).tolist()
    return dict(extra,
        E_total=E, E2=E2, var=E2 - E * E,
        E_parts={k: float(np.sum(v * wave) / norm) for k, v in terms.items()},
        n=(weights.sum(1) @ den).tolist(), docc=(weights.sum(1) @ doub).tolist(),
        config_weight=weights.sum(1).tolist(),
        x=(wq @ x).tolist(), q=(wq @ q).tolist(),
        xx=((x.T * wq) @ x).tolist(), qq=((q.T * wq) @ q).tolist(),
        xn=(x.T @ weights.T @ den).tolist(),
        green1=green1.tolist(), green2=green2,
        O=O.tolist(), EO=EO.tolist(), OO=OO.tolist(), grad=(2 * (EO - E * O)).tolist())


def flat(result, keys=("E_total", "E2", "x", "q", "xx", "qq", "xn", "green1", "O", "EO",
                       "OO", "grad")):
    out = [np.ravel(result[k]) for k in keys]
    out.append(np.array([e["value"] for e in result["green2"]]))
    return np.concatenate(out)


def set_parameter(spec, entry, delta):
    name, idx = entry["name"], entry["idx"]
    s = json.loads(json.dumps(spec))
    if name == "c":
        s["c"][idx[0]][idx[1]] += delta
    elif name == "alpha":
        s["alpha"][idx[0]][idx[1]] += delta
    elif name == "beta":
        s["beta"][idx[0]] += delta
    elif name == "F":
        s["F"][idx[0]][idx[1]] += delta
    elif name == "gutzwiller":
        s["gutzwiller"]["value"][idx[0]] += delta
    elif name == "jastrow":
        s["jastrow"]["value"][idx[0]] += delta
    return s


def check_two_site(reference_dir, report):
    """Reproduce the two-site references, which were made by Gauss-Hermite
    quadrature in another script."""
    worst = 0.0
    for case in ("case2a", "case2b"):
        with open(os.path.join(reference_dir, case + "_spec.json")) as f:
            spec = json.load(f)
        with open(os.path.join(reference_dir, case + "_result.json")) as f:
            ref = json.load(f)
        wanted = {tuple(e) for e in map(tuple, spec["green2"])}
        ref["green2"] = [e for e in ref["green2"] if tuple(e["idx"]) in wanted]
        res = expectation(spec)
        # reference order of the parameters is the same: c, alpha, beta, F
        diff = float(np.max(np.abs(flat(res) - flat(ref))))
        report.append("two-site {}: {} numbers, max |difference| = {:.2e}".format(
            case, flat(res).size, diff))
        worst = max(worst, diff)
    return worst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("output_dir")
    ap.add_argument("--reference-dir", help="directory with case2a/case2b JSON for check 1")
    args = ap.parse_args()
    report = []
    ok = True

    if args.reference_dir:
        worst = check_two_site(args.reference_dir, report)
        ok &= worst < 1e-10

    spec = case4e()
    result = expectation(spec)
    names = parameter_names(spec)
    assert len(names) == len(result["O"])

    conv = {}
    for cut in (26, 40):
        other = expectation(spec, cut)
        conv[cut] = float(np.max(np.abs(flat(other) - flat(result))))
        report.append("case4e: cut {} against {}: max |difference| = {:.2e}".format(
            cut, CUT, conv[cut]))
    ok &= conv[40] < 1e-10

    h = 1e-5
    fd = np.array([(expectation(set_parameter(spec, e, h))["E_total"] -
                    expectation(set_parameter(spec, e, -h))["E_total"]) / (2 * h)
                   for e in names])
    fd_diff = float(np.max(np.abs(fd - np.array(result["grad"]))))
    report.append("case4e: grad against the central difference of E (h = {:g}): "
                  "max |difference| = {:.2e}".format(h, fd_diff))
    ok &= fd_diff < 1e-7

    result.update(
        case="case4e", cut=CUT, params=names,
        conventions=dict(
            energy_origin="zero-point energy excluded: omega/2(-d2/dq2 + q2 - 1) = omega b+b",
            param_order="c[k][n] (k outer), alpha[i][r] (i outer), beta[r], F[i][j] (i outer), "
                        "gutzwiller[a], jastrow[a]",
            electrons="det F[up sites, down sites] for sorted sites; Gutzwiller "
                      "exp(sum_i g n_iu n_id); Jastrow exp(sum_{i<j} v (n_i-1)(n_j-1))",
            green1="green1[s][i][j] = <c+_{i s} c_{j s}>, s=0 up, s=1 down",
            green2="<c+_{i s} c_{j s} c+_{k t} c_{l t}> for idx=[i,j,s,k,l,t]",
            O="O_p = d log Psi / d p",
            grad="2(<E_loc O_p> - <E_loc><O_p>) = dE/dp"),
        checks=dict(cut_convergence={str(k): v for k, v in conv.items()},
                    grad_finite_difference=fd_diff))
    os.makedirs(args.output_dir, exist_ok=True)
    with open(os.path.join(args.output_dir, "case4e_spec.json"), "w") as f:
        json.dump(spec, f, indent=1)
        f.write("\n")
    with open(os.path.join(args.output_dir, "case4e_result.json"), "w") as f:
        json.dump(result, f, indent=1)
        f.write("\n")
    report.append("case4e: E = {:.12f}, <E^2> = {:.12f}, {} parameters, {} two-body "
                  "Green functions".format(result["E_total"], result["E2"], len(names),
                                           len(result["green2"])))
    report.append("ALL CHECKS PASSED" if ok else "CHECK FAILED")
    print("\n".join(report))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
