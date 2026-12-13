---
date: 2026-12-13
datetime: 2026-12-13 12:11 JST
model: OpenAI Codex (GPT-6)
summary: |
  The two-site HubbardGC test checks Python exact diagonalization against
  fixed HPhi FullDiag results. Regeneration requires the pinned HPhi build.
---

# Two-site HubbardGC reference

`GC_HPhi_CrossCheck` reads the three data files in this directory. It
requires NumPy and runs without an HPhi executable. Run the test from a
configured build with `ctest -R '^GC_HPhi_CrossCheck$' --output-on-failure`.

HPhi commit `481ac1075c7caebbf0173a77723f611a3252bcae` produced the
reference with a single process and one thread, `CalcModel 3` (HubbardGC)
and `CalcType 2` (FullDiag). The [input generator](../../compare_hphi_anomalous.py)
uses the same [Hamiltonian and anomalous input writers](../../runtest_gc.py)
as the mVMC tests. The two-site model uses chemical potential 0.4, hopping
0.37 + 0.19i, on-site interactions 0.73 and −0.28 and pair field
Δ = 0.35 − 0.20i. The complex field tests the conjugation convention.
[The manifest](manifest.json) records the parameters, HPhi revision and
SHA-256 digests of the 14 generated inputs and three reference outputs.

- `Eigenvalue.dat` contains all 16 energies. Each of the eight even-parity
  eigenvalues from Python must match a distinct entry within 1e−8.
- `zvo_phys.dat` checks energy ordering at its six-decimal precision.
- `zvo_AnomalousG_eigen0.dat` contains four complex expectation values for
  the nondegenerate even ground state. The ground-state energy and each
  expectation value must agree with Python to absolute tolerance 1e−8.

## Regenerate and compare

From the repository root, point `MVMC_HPHI_BINARY` at a clean build of
the pinned revision. The script uses the CMake cache and Git to identify
the source commit. For a verified source archive without Git metadata,
set `MVMC_HPHI_COMMIT` to its full commit hash. Use a new working directory.

```sh
workdir="<new-workdir>"
export MVMC_HPHI_BINARY="<HPhi-binary>"
python3 test/python/compare_hphi_anomalous.py --regenerate "$workdir"
diff -ru -x README.md test/python/data/GC_HPhi_CrossCheck "$workdir/reference"
```

Regeneration keeps the generated inputs, `hphi.log` and raw `output/` in
the new directory. It strips trailing whitespace from the three output
files in `reference/` and runs the numerical checks on that copy. Review
any differences, including possible last-digit or signed-zero changes
between LAPACK builds, before updating the tracked files.
