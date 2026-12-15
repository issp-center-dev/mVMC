---
date: 2026-12-15
datetime: 2026-12-15 13:50 JST
model: OpenAI Codex (GPT-6)
summary: |
  Expert-mode example for two Gaussian normal coordinates.
  Check the normalization of the displacement distribution including its tails.
---

# Two Gaussian displacement distributions

Run the following command here with `vmc.out` on your search path.

```sh
vmc.out -e namelist.def initial.def
```

The electronic state has two electrons on two sites. The oscillator state
has only the lowest Hermite coefficient in each mode, a linear factor
with coefficients `beta = (0.4, -0.2)` and no density correlation factor.
The two normal coordinates are independent. The displacements are
`x0 = q0 - 0.5 q1` and `x1 = 0.5 q0 + 1.5 q1`.
The exact means of the displacements are 0.55 and -0.60 and their variances
are 0.625 and 1.25. The sampled values fluctuate around these results.

The two rows of [hist.def](hist.def) request eight intervals from -2 to 2
for each displacement. For each of two blocks of 4096 samples, the files in
`output/` give the following quantities.

| File for the first block | Columns in order |
| --- | --- |
| `zvo_phonon_hist_001.dat` | displacement, bin, lower edge, upper edge, probability, probability density |
| `zvo_phonon_hist_tail_001.dat` | displacement, probability below -2, probability at or above 2, total sample weight |
| `zvo_phonon_x_001.dat` | displacement, mean |

Use the interval midpoint and column 6 to plot the density. Each interval
includes its lower edge. The two tails count towards normalization. For
example, the exact probability that `x1 < -2` is about 0.10525.

To check the first block, integrate the density and add the two tails.
Each line should give a displacement index and a sum close to one.

```sh
awk 'NF == 6 {area[$1] += ($4 - $3) * $6}
     NF == 4 {print $1, area[$1] + $2 + $3}' \
    output/zvo_phonon_hist_001.dat output/zvo_phonon_hist_tail_001.dat
```

Use the weight in the last column of the tail file for a weighted average
of the block probabilities when combining blocks with identical intervals.
