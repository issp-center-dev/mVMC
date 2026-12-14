# Reference values for the electron-phonon tests

`case2a` and `case2b` describe a wave function of one up and one down electron
on two sites coupled to two phonon modes (`*_spec.json`) and list its exact
expectation values (`*_result.json`). `case4e` does the same for two up and two
down electrons on a ring of four sites.

The values were obtained independently of vmc.out: the four electron
configurations are enumerated and the normal coordinates are integrated by
Gauss-Hermite quadrature (100 points per mode; 200 points change nothing above
1e-14). The same numbers were reproduced without derivatives or quadrature in
the oscillator number basis. The programs are in `generator/` (see its README).

- `case2a`: non-orthogonal mode transformation, different frequencies, Hermite
  expansions with nodes, asymmetric couplings and correlation factors, and a
  pair amplitude with one negative element.
- `case2b`: identity transformation and pure Gaussians; the simplest setting.
- `case4e`: four electrons, so that the pair amplitude enters through 2x2
  determinants and the electrons can exchange; site-dependent U, one Gutzwiller
  and two Jastrow factors, a non-orthogonal mode transformation and Hermite
  expansions with nodes. The 36 electron configurations are enumerated and the
  oscillators are treated in the number basis (32 levels per mode; 26 and 40
  levels agree to 2e-14). The same program reproduces `case2a` and `case2b` to
  1e-14, and its `grad` agrees with a finite difference of the energy.
  Additional keys of the spec: `nup` (electrons per spin), `gutzwiller` and
  `jastrow` (`idx` and `value`). The parameter order of `O`, `EO`, `OO` and
  `grad` is c, alpha, beta, F, Gutzwiller, Jastrow. There are no `eval_points`.

Keys of `*_result.json` used by the tests:

| key | meaning |
|---|---|
| `E_total` | energy, measured from the zero-point energy of the oscillators |
| `x[r]`, `xn[r][i]`, `xx[r][r']` | displacement and its correlations |
| `green1[s][i][j]` | `<c+_{i s} c_{j s}>` |
| `green2[...]` | `<c+_{i s} c_{j s} c+_{k t} c_{l t}>` for `idx = [i, j, s, k, l, t]` |
| `O`, `EO`, `OO`, `grad` | SR averages and `dE/dp` in the order c, alpha, beta, F |
| `eval_points` | local quantities at fixed configurations (used by `test/phonon_unit.c`) |

`test/phonon_reference_data.h` was generated from `eval_points`. See the
[regeneration instructions](generator/README.md#running-them-again).

`green1_product.json` holds, for every case and every projected variant, the
averages of the product of two local one-body Green functions,
`P[a][b] = <G_a G_b>` with `G_a(x) = <Psi|c+_{i s} c_{j s}|x>/<Psi|x>` (the
electron of spin `s` moves from `j` to `i` in the sampled configuration `x`)
and `a = (s*nsite + i)*nsite + j`. This is what `TwoBodyGEx` measures:
the input row `i s j s k t l t` gives `P[a(s,i,j)][a(t,l,k)]`. The values were
computed with the program of `case4e`, after it had reproduced the existing
reference values of each case.
