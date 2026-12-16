---
date: 2026-12-16
datetime: 2026-12-16 11:06 JST
model: Claude Fable 5.2 (Claude Code), OpenAI Codex (GPT-6)
summary: |
  Expert-mode input for the Holstein model on a four-site ring with two
  electrons: an optimization of the electron-phonon wave function and a
  measurement at the optimized parameters. The same files are checked by
  the Phonon_Sample test.
---

# Holstein model on a four-site ring

A complete expert-mode input for a calculation with electron-phonon coupling
(see the chapter "Electron-phonon coupling (Holstein and SSH types)" of the manual).

    H = -t sum_{<ij> s} (c+_{is} c_{js} + h.c.) + omega sum_i b+_i b_i
        - g_p sum_i (b+_i + b_i) n_i

with `t = 1`, `omega = 2`, `g_p = sqrt(2)` (`lambda = g_p^2/(2 t omega) = 0.5`),
four sites with periodic boundary conditions, one up and one down electron and
`U = 0`. In the input the displacement is `x_i = (b_i + b+_i)/sqrt(2)`
(`PhononFT` is the unit matrix), so the coupling in `epcoupling.def` is
`g = -sqrt(2) g_p = -2`. Energies do not include the zero-point energy of the
oscillators.

The wave function has all sixteen pair amplitudes, the Hermite coefficients
up to order 3 for each of the four modes (`phononcoeff.def`; the coefficient of
order 0 is fixed to 1), the electron-displacement factor `alpha` for every
(site, displacement) pair (`elephproj.def`) and the factor `beta`
(`elephprojaux.def`).

Build mVMC with `-DPFAFFIAN_BLOCKED=OFF` (the default).

## Optimization

```
vmc.out -e namelist.def initial.def
```

600 SR steps of 4000 samples; about half a minute on one core. The energy of
every step is the first column of `output/zvo_out_001.dat`. It starts at about
-2.8 and reaches about -5.83. The optimized parameters, averaged over the last
100 steps, are written to `output/zqp_opt.dat`, and by block to
`output/zqp_orbital_opt.dat`, `output/zqp_phonon_coeff_opt.dat` and
`output/zqp_eleph_proj_opt.dat`.

## Measurement

```
vmc.out -e namelist_measure.def output/zqp_opt.dat
```

The run uses four bins of 20000 samples each. `modpara_measure.def` sets `NVMCCalMode 1` and the
file head `zvo_measure`, so the files of the optimization are kept.

| file | content |
|---|---|
| `output/zvo_measure_out_00N.dat` | columns 1–2 give the mean energy (real and imaginary parts), 3 the second moment and 4 the relative variance |
| `output/zvo_measure_phonon_x_00N.dat` | `r  <x_r>` |
| `output/zvo_measure_xinj_00N.dat` | `r  i  <x_r n_i>` (`xinj.def`) |
| `output/zvo_measure_xixj_00N.dat` | `r  r'  <x_r x_r'>` (`xixj.def`) |
| `output/zvo_measure_cisajs_00N.dat` | one-body Green functions (`greenone.def`) |

## Expected results

| quantity | value |
|---|---|
| energy after the optimization | -5.831(1) |
| lowest variational energy found for this trial wave function | -5.8323 |
| exact ground-state energy | -5.8607 |
| `<x_r>` | 0.50(1) on every site (`-g <n_i>/omega = 0.5`) |

The numbers in parentheses are statistical errors of the measurement. The
result of an optimization also varies from run to run by a few times 0.001.
The energy stays above the exact value because the trial wave function is
restricted to Hermite order 3 and to a product over the modes.

No warning of the electron-phonon code appears in this calculation. For
stronger couplings see the practical notes in the manual (a smaller
`DSROptRedCut`, and a start from the parameters optimized at a weaker
coupling).
