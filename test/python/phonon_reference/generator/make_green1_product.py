#!/usr/bin/env python3
"""Reference values for TwoBodyGEx with phonons: averages of the product of two
local one-body Green functions,

    P[a][b] = < G_a(x) G_b(x) >,   G_a(x) = <Psi| c+_{i s} c_{j s} |x> / <Psi|x>,
    a = (s*nsite + i)*nsite + j,

for the reference cases of the electron-phonon tests. vmc.out measures
TwoBodyGEx as the average of G_first * conj(G_second) (calgrn.c).

The values come from expectation() of make_case4e.py (electron configurations
enumerated, oscillators in the number basis). For the projected two-site cases
the projected pair amplitude is used: swap adds the amplitude with both sites
exchanged, singlet adds its transpose. Before the products are written, each
case is checked against the existing reference JSON of that case.

usage: make_green1_product.py REFERENCE_DIR OUTPUT_JSON
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_case4e as mk  # noqa: E402

CASES = (("case2a", None), ("case2b", None), ("case2a", "swap"), ("case2a", "singlet"),
         ("case2a", "both"), ("case4e", None))
CHECKED = ("E_total", "x", "xx", "xn", "green1")


def projected_amplitude(F, projection):
    F = np.array(F, dtype=float)
    if projection in ("swap", "both"):
        F = F + F[::-1, ::-1]
    if projection in ("singlet", "both"):
        F = F + F.T
    return F.tolist()


def main():
    reference_dir, output = sys.argv[1:3]
    out, ok = {}, True
    for case, projection in CASES:
        with open(os.path.join(reference_dir, case + "_spec.json")) as f:
            spec = json.load(f)
        name = case if projection is None else "{}_{}".format(case, projection)
        with open(os.path.join(reference_dir, name + "_result.json")) as f:
            ref = json.load(f)
        spec["F"] = projected_amplitude(spec["F"], projection)
        res = mk.expectation(spec, products=True)
        diff = max(float(np.max(np.abs(np.ravel(res[k]) - np.ravel(ref[k])))) for k in CHECKED)
        wanted = {tuple(e["idx"]): e["value"] for e in ref["green2"]}
        g2 = {tuple(e["idx"]): e["value"] for e in res["green2"]}
        diff = max([diff] + [abs(g2[k] - wanted[k]) for k in g2])
        product = np.array(res["green1_product"])
        # <G_a G_a> >= <G_a>^2 and the matrix is symmetric and positive semidefinite
        g1 = np.ravel(res["green1"])
        sane = (np.allclose(product, product.T, atol=1e-13) and
                np.linalg.eigvalsh(product).min() > -1e-12 and
                np.all(np.diag(product) - g1 ** 2 > -1e-12))
        print("{:16s} against the existing reference: max |difference| = {:.2e}; "
              "{} x {} products, sanity {}".format(name, diff, *product.shape,
                                                   "ok" if sane else "FAILED"))
        ok &= diff < 1e-10 and bool(sane)
        out[name] = product.tolist()
    if not ok:
        print("CHECK FAILED")
        return 1
    with open(output, "w") as f:
        json.dump(dict(
            convention="P[a][b] = <G_a G_b>, G_a(x) = <Psi|c+_{i s} c_{j s}|x>/<Psi|x> "
                       "(the electron moves from j to i in x), a = (s*nsite + i)*nsite + j",
            cases=out), f, indent=1)
        f.write("\n")
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
