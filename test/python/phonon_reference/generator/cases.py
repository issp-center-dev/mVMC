#!/usr/bin/env python3
"""Specs of the reference cases case2a and case2b (used by make_cases.py)."""
from __future__ import annotations

import itertools


def _all_green2(nsite):
    return [list(t) for t in itertools.product(range(nsite), range(nsite), (0, 1), range(nsite), range(nsite), (0, 1))]


def case2a():
    """Two sites, one open bond. Asymmetric two-mode transformation, Hermite mixtures with nodes, all parameters asymmetric."""
    return {
        "name": "case2a",
        "nsite": 2,
        "hop": [[0, 1, -1.0], [1, 0, -1.0]],          # t = 1 (the matrix element of H_el is -t)
        "U": [2.0, 1.2],
        "omega": [1.0, 1.7],
        "T": [[0.9, 0.4], [-0.3, 1.1]],                # T[k][r]: neither the identity nor orthogonal
        "g": [[0.5, -0.2], [0.15, 0.6]],               # g[r][i]
        "s": [0.1, -0.25],
        "c": [[1.0, 0.3, -0.2], [1.0, -0.25, 0.15, 0.1]],   # Nmax = 2, 3
        "alpha": [[-0.25, 0.08], [0.05, -0.3]],        # alpha[i][r]
        "beta": [0.07, -0.12],
        "F": [[0.9, 0.5], [-0.4, 0.7]],                # F[up][dn]
        "eval_points": [
            {"up": 0, "dn": 0, "q": [0.3, -0.4]},
            {"up": 0, "dn": 1, "q": [0.3, -0.4]},
            {"up": 1, "dn": 0, "q": [0.3, -0.4]},
            {"up": 1, "dn": 1, "q": [0.3, -0.4]},
            {"up": 0, "dn": 1, "q": [-0.85, 1.15]},
            {"up": 1, "dn": 0, "q": [1.6, 0.2]},
            {"up": 1, "dn": 1, "q": [2.2, -1.9]},       # large |q|
            {"up": 0, "dn": 0, "q": [-1.36, 0.5]},      # close to a node of mode 0 (q = -1.3943...)
            {"up": 1, "dn": 1, "q": [3.0, 0.9]},        # beyond the other node of mode 0 (q = 2.8943...)
            {"up": 0, "dn": 1, "q": [0.0, 0.0]},
        ],
        "green2": _all_green2(2),
    }


def case2b():
    """The same two sites with T = identity, pure Gaussians (Nmax = 1, c1 = 0), alpha and beta. The simplest setting."""
    return {
        "name": "case2b",
        "nsite": 2,
        "hop": [[0, 1, -1.0], [1, 0, -1.0]],
        "U": [2.0, 2.0],
        "omega": [1.0, 1.0],
        "T": [[1.0, 0.0], [0.0, 1.0]],
        "g": [[0.5, 0.0], [0.0, 0.5]],
        "s": [0.0, 0.0],
        "c": [[1.0, 0.0], [1.0, 0.0]],
        "alpha": [[-0.3, 0.0], [0.0, -0.3]],
        "beta": [0.1, 0.1],
        "F": [[0.6, 1.0], [1.0, 0.6]],
        "eval_points": [
            {"up": 0, "dn": 0, "q": [0.3, -0.4]},
            {"up": 0, "dn": 1, "q": [0.3, -0.4]},
            {"up": 1, "dn": 0, "q": [0.3, -0.4]},
            {"up": 1, "dn": 1, "q": [0.3, -0.4]},
            {"up": 0, "dn": 1, "q": [-1.1, 0.7]},
            {"up": 0, "dn": 0, "q": [0.0, 0.0]},
        ],
        "green2": _all_green2(2),
    }


CASES = {"case2a": case2a, "case2b": case2b}
