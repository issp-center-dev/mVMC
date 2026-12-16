#!/usr/bin/env python3
"""Write the specs and the results of the reference cases as JSON.

    python make_cases.py     # writes case2a_spec.json, case2a_result.json, case2b_...
The results use 100 Gauss-Hermite points per mode; the largest difference to
200 points is stored in the result as "quadrature_check".
"""
from __future__ import annotations

import json

import numpy as np

import direct_eval as de
from cases import CASES


def _flat(res):
    vals = []
    for k in ("E_total", "E2", "n", "docc", "x", "xn", "xx", "q", "qq", "green1", "O", "EO", "grad", "OO", "config_weight"):
        vals.append(np.asarray(res[k], dtype=float).reshape(-1))
    vals.append(np.array(list(res["E_parts"].values()), dtype=float))
    vals.append(np.array([g["value"] for g in res["green2"]], dtype=float))
    return np.concatenate(vals)


def main():
    for name, fn in CASES.items():
        spec = fn()
        res = de.run(spec, nquad=100)
        ref = de.run(spec, nquad=200)
        a, b = _flat(res), _flat(ref)
        res["quadrature_check"] = {
            "nquad": 100, "nquad_ref": 200,
            "max_abs_diff_all_expectations": float(np.max(np.abs(a - b))),
            "max_rel_diff_all_expectations": float(np.max(np.abs(a - b) / (1.0 + np.abs(b)))),
        }
        res["case"] = name
        with open(name + "_spec.json", "w") as f:
            json.dump(spec, f, indent=1)
            f.write("\n")
        with open(name + "_result.json", "w") as f:
            json.dump(res, f, indent=1)
            f.write("\n")
        print(name, "E_total=%.15f" % res["E_total"], "var=%.6f" % res["var"], res["quadrature_check"])
        print("  E_parts", {k: round(v, 12) for k, v in res["E_parts"].items()})
        print("  n", res["n"], "docc", res["docc"])
        print("  config_weight", res["config_weight"])
        print("  x", res["x"])
        print("  xn", res["xn"])
        print("  xx", res["xx"])


if __name__ == "__main__":
    main()
