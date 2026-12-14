# Reference values for the electron-phonon tests

`case2a` and `case2b` describe a wave function of one up and one down electron
on two sites coupled to two phonon modes (`*_spec.json`) and list its exact
expectation values (`*_result.json`).

The values were obtained independently of vmc.out: the four electron
configurations are enumerated and the normal coordinates are integrated by
Gauss-Hermite quadrature (100 points per mode; 200 points change nothing above
1e-14). The same numbers were reproduced without derivatives or quadrature in
the oscillator number basis. The generator is not part of this repository yet.

- `case2a`: non-orthogonal mode transformation, different frequencies, Hermite
  expansions with nodes, asymmetric couplings and correlation factors, and a
  pair amplitude with one negative element.
- `case2b`: identity transformation and pure Gaussians; the simplest setting.

Keys of `*_result.json` used by the tests:

| key | meaning |
|---|---|
| `E_total` | energy, measured from the zero-point energy of the oscillators |
| `x[r]`, `xn[r][i]`, `xx[r][r']` | displacement and its correlations |
| `green1[s][i][j]` | `<c+_{i s} c_{j s}>` |
| `green2[...]` | `<c+_{i s} c_{j s} c+_{k t} c_{l t}>` for `idx = [i, j, s, k, l, t]` |
| `O`, `EO`, `OO`, `grad` | SR averages and `dE/dp` in the order c, alpha, beta, F |
| `eval_points` | local quantities at fixed configurations (used by `test/phonon_unit.c`) |

`test/phonon_reference_data.h` was generated from `eval_points`.
