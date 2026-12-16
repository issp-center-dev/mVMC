---
date: 2026-12-15
datetime: 2026-12-15 23:20 JST
model: OpenAI Codex (GPT-6)
summary: |
  Set a hopping amplitude that depends on a difference of displacements.
  Check its sign and normalization with an exact two-site eigenstate.
---

# Hopping modulated by a displacement difference

Run this command here with `vmc.out` on your search path.

```sh
vmc.out -e namelist.def initial.def
```

Two electrons occupy the bonding orbital. The static hopping parameter
in [trans.def](trans.def) is 1. Each row in [bond.def](bond.def) includes
both directions for one spin. For each spin, the two rows together add
`0.2 (x1 − x0)` to the Hamiltonian matrix element. The resulting hopping
parameter is `t_eff = 1 − 0.2 (x1 − x0)`.

The normal frequencies are 1 and 2. The transformation in
[phononft.def](phononft.def) gives `x0 = q0 − 0.5 q1` and
`x1 = 0.5 q0 + 1.5 q1`. Both spins have bond eigenvalue 1, so the
additional potential is `−0.2 q0 + 0.8 q1`. The displacement factor
with coefficients `(2/7, −6/35)` shifts the Gaussian centers to
`(0.2, −0.4)` in normal coordinates.

The first column of each `output/zvo_out_*.dat` should be −2.18
and the third should be its square, up to rounding. This energy excludes
the oscillator zero points. The two displacement means in
`output/zvo_phonon_x_*.dat` fluctuate around 0.4 and −0.5.
