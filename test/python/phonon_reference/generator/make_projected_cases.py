#!/usr/bin/env python3
"""make_projected_cases.py -- reference values for quantum-number projected pair states.

vmc.out projects the electron pair state |phi> = sum_ij F[i][j] c+_{i up} c+_{j dn}|0>
before the correlation factors are applied. For one up and one down electron
the projected state is again a pair state with another amplitude F':
  swap     sum over the site permutations {identity, 0<->1}   F' = F + P F P
  singlet  total spin S = 0                                    F' = F + F^T
  both     both projections                                    F' = G + P G P, G = F + F^T
The phonon factors are not transformed. The exact expectation values of the
projected state are those of direct_eval.py with F' in place of F.

Writes case2a_<name>_result.json (Gauss-Hermite 100 points, checked against 200).
"""
import json

import numpy as np

import direct_eval as de
from make_cases import _flat


def swap(F):
    return [[F[i][j] + F[1 - i][1 - j] for j in range(2)] for i in range(2)]


def singlet(F):
    return [[F[i][j] + F[j][i] for j in range(2)] for i in range(2)]


def main():
    spec = json.load(open("case2a_spec.json"))
    variants = {"swap": swap(spec["F"]), "singlet": singlet(spec["F"]),
                "both": swap(singlet(spec["F"]))}
    for name, F in variants.items():
        s = dict(spec, F=F, name="case2a_" + name)
        res = de.run(s, nquad=100)
        ref = de.run(s, nquad=200)
        a, b = _flat(res), _flat(ref)
        res["quadrature_check"] = {
            "nquad": 100, "nquad_ref": 200,
            "max_abs_diff_all_expectations": float(np.max(np.abs(a - b))),
            "max_rel_diff_all_expectations": float(np.max(np.abs(a - b) / (1.0 + np.abs(b)))),
        }
        res["case"] = "case2a_" + name
        res["projected_F"] = F
        with open("case2a_{}_result.json".format(name), "w") as f:
            json.dump(res, f, indent=1)
            f.write("\n")
        print(name, "F' =", F, "E_total = %.12f" % res["E_total"], res["quadrature_check"])


if __name__ == "__main__":
    main()
