---
date: 2026-12-15
datetime: 2026-12-15 22:35 JST
model: OpenAI Codex (GPT-6)
summary: |
  Measure a two-peaked displacement distribution in a symmetric double well.
  Optimize the second Hermite coefficient and measure the new state.
---

# A single oscillator in a double well

Two electrons occupy the bonding orbital of a two-site system with hopping
amplitude 1. The oscillator is independent of the electrons. Its mass,
reference frequency and coordinate transformation are all 1, so `X = q`.
The row `0 -1.5 0.25` in [anh.def](anh.def) adds
`-1.5 X² + 0.25 X⁴` to the reference potential `0.5 X²`. The resulting
potential has minima at `X = ±sqrt(2)`.

Run the following command here with `vmc.out` on your search path.

```sh
vmc.out -e namelist.def initial.def
```

The initial coefficients `(3/2, 0, 1/sqrt(2))` give a wave function
proportional to `(1 + X²) exp(-X²/2)`. Its density peaks at `X = ±1`.
Each of the two blocks contains 4096 samples. The block averages fluctuate
around the following exact values for this trial state.

| Quantity | First block in `output/` | Exact mean |
| --- | --- | --- |
| Total energy | First column of `zvo_out_001.dat` | −2 − 131/176 |
| Mean squared displacement | `zvo_xixj_001.dat` for (0, 0) | 31/22 |
| Probability of −0.5 ≤ X < 0.5 | Sum of column 5 for bins 3 and 4 of `zvo_phonon_hist_001.dat` | 0.220914907721 |

To obtain the oscillator energy including the reference zero-point energy,
add 2.5 to the reported total energy. This removes the electronic energy
of −2 and restores the omitted 0.5.

Save the first measurement elsewhere before running the next commands,
which reuse the output names.

```sh
vmc.out -e namelist_opt.def initial.def
vmc.out -e namelist.def output/zqp_opt.dat
```

The first command optimizes only the second-order coefficient for 40 SR
steps. The second measures the state averaged over the last five steps.
Both input lists specify the same potential. The parameter file stores
the wave function coefficients only. To check convergence of the energy,
increase the highest even order and vary the reference frequency, adjusting
the quadratic correction and the coordinate transformation to keep the
physical potential fixed.

When optimizing several coefficients together, check the energy and
the number of active parameters in column 2 of `output/zvo_SRinfo.dat`.
If the updates grow, restart with a smaller `DSROptStepDt`.
