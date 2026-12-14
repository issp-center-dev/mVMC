# Programs that made the reference values

The JSON files in the parent directory were written by these programs. They
are independent of vmc.out: none of them uses the phonon code of mVMC. They
are not run by CTest; they need NumPy and SciPy.

| program | output | method |
|---|---|---|
| `cases.py`, `make_cases.py`, `direct_eval.py` | `case2a_*.json`, `case2b_*.json` | the four electron configurations are enumerated and the normal coordinates are integrated by Gauss-Hermite quadrature (100 points per mode; 200 points are used as a check) |
| `make_projected_cases.py` | `case2a_swap_result.json`, `case2a_singlet_result.json`, `case2a_both_result.json` | the same evaluation with the projected pair amplitude |
| `make_case4e.py` | `case4e_spec.json`, `case4e_result.json` | the 36 electron configurations are enumerated and every oscillator is treated in the number basis (32 levels); no derivative and no quadrature |
| `make_green1_product.py` | `green1_product.json` | averages of products of two local one-body Green functions, from `make_case4e.py` |
| `ed_holstein.py` | exact ground-state energies quoted in `runtest_phonon.py` (`OPTIMIZE_CASES`) | exact diagonalization of the Holstein-Hubbard model with a truncated phonon number |
| `make_unit_reference.py` | `test/phonon_reference_data.h` | conversion of the fixed evaluation points in the two-site JSON files |
| `optimize_ansatz.py` | lowest variational energies found quoted in `runtest_phonon.py` (`OPTIMIZE_CASES`) | minimization of the exact energy of `direct_eval.py` over all variational parameters |

`make_case4e.py` reproduces `case2a` and `case2b` (made by quadrature) to
1e-14 before it writes its own case, checks that the result does not depend on
the number of oscillator levels, and compares the gradient with a finite
difference of the energy.

## Running them again

Run in an empty directory outside the source tree. Set `GEN` to the absolute path
of this directory and `REF` to its parent.

```
python $GEN/make_cases.py                       # case2a_*.json, case2b_*.json
python $GEN/make_projected_cases.py             # case2a_{swap,singlet,both}_result.json
python $GEN/make_case4e.py four --reference-dir $REF
python $GEN/make_green1_product.py $REF green1_product.json
python $GEN/ed_holstein.py --nsite 4 --periodic --t 1 --U 0 --omega 2 --gp 1.4142135623730951 \
    --nup 1 --ndn 1 --M 40 --basis normal       # -5.8606830776
```

The first four commands take about a minute in total and wrote files identical
to the stored ones when these programs were added (NumPy 2.3, SciPy 1.18, macOS
on arm64). On another platform the last digits may differ.


To regenerate the header from the checked-in JSON files and compare it with
the table used by the C tests, run the following commands. Use
`--reference-dir .` to read a fresh set of JSON files from `make_cases.py`.

```sh
python "$GEN/make_unit_reference.py" --reference-dir "$REF" phonon_reference_data.h
cmp phonon_reference_data.h "$REF/../../phonon_reference_data.h"
```

For the local basis in `ed_holstein.py`, the eigenvector contains at most
`M` phonons in total. The calculation of `xx` includes intermediate states
with `M+1` phonons. This gives the vacuum value 1/2 on the diagonal even at
`M=0`.
