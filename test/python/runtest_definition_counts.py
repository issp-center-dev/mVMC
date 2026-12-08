"""Exercise declared definition and initial-parameter counts through vmc.out."""
from pathlib import Path
import subprocess
import sys
import tempfile

from runtest_varbin import prepare_case, write_def


def definition(work, key, count, rows):
    filename = key.lower() + ".def"
    write_def(work, filename, "N" + key, count, rows)
    names = work / "namelist.def"
    if key not in [line.split()[0] for line in names.read_text().splitlines()]:
        with names.open("a") as stream:
            stream.write(f"{key} {filename}\n")


def run(work, command, error=None):
    result = subprocess.run(command, cwd=work, capture_output=True, text=True, timeout=45)
    if "AddressSanitizer" in result.stderr or "runtime error:" in result.stderr:
        raise AssertionError(f"{work.name}: {result.stderr}")
    output = work / "output/zvo_var_007.dat"
    if error is None:
        if result.returncode == 0 and output.is_file():
            return output.read_text().split()[6:]  # variational parameter triplets
    elif result.returncode == 1 and error in result.stderr and not output.exists():
        return
    raise AssertionError(f"{work.name}: exit {result.returncode}, expected {error or 'success'}\n"
                         f"{result.stdout}\n{result.stderr}")


def check(root, command):
    transfer = "0 0 1 0 1 0"
    pair = "0 0 0 0"
    product = "0 0 0 0 1 1 1 1"
    reference = None
    for case in ("restart", "named"):
        work = root / case
        prepare_case(work, complex_type=0, gutz_count=1, mode=1)
        # Three input rows map to one pair. TwoBodyGEx contributes another.
        definition(work, "OneBodyG", 3, [pair] * 3)
        definition(work, "TwoBodyGEx", 1, [pair + " 1 1 2 1"])
        definition(work, "CoulombInter", 0, [])
        if case == "named":
            initial = work / "initial.def"
            fields = initial.read_text().split()
            # InOrbital must restore every original value over a different restart.
            rows = [f"{i} {fields[9 + 3*i]} 0" for i in range(16)]
            definition(work, "InOrbital", len(rows), rows)
            fields[9] = "-0.75"
            initial.write_text(" ".join(fields) + "\n")
        values = run(work, command)
        green = (work / "output/zvo_cisajs_007.dat").read_text().strip().splitlines()
        if [row.split()[:4] for row in green] != [pair.split(), "2 1 1 1".split()]:
            raise AssertionError("indirect Green pairs were not deduplicated and mapped in order")
        if case == "restart":
            reference = values
        elif values != reference:
            raise AssertionError("valid InOrbital failed to restore the reference parameters")

    extra = "more than the declared"
    bad_row = "missing or malformed data row"
    bad_count = "expected initial-parameter header count {}, got {}"
    cases = [
        ("trailing-blank", "Trans", 1, [transfer, ""], extra),
        ("short-row", "Trans", 1, ["0 0 1 0 1"], bad_row),
        ("zero-with-data", "CoulombIntra", 0, ["0 1"], extra),
        ("extra-pair", "PairHop", 1, ["0 1 1"] * 2, extra),
        ("missing-pair", "CoulombInter", 1, [], bad_row),
        ("extra-interaction", "InterAll", 1, [product + " 1 0"] * 2, extra),
        ("extra-one-body", "OneBodyG", 1, [pair] * 2, extra),
        ("extra-two-body", "TwoBodyG", 1, [product] * 2, extra),
        ("extra-indirect", "TwoBodyGEx", 1, [product] * 2, extra),
        ("extra-ls-transfer", "LsTrans", 1, [transfer] * 2, extra),
        ("extra-ls-interaction", "LsInterAll", 1, [product + " 1 0", ""], extra),
        ("negative-orbital", "InOrbital", -1, [], bad_count.format(16, -1)),
        ("empty-orbital", "InOrbital", 0, [], bad_count.format(16, 0)),
        ("extra-orbital", "InOrbital", 17, [], bad_count.format(16, 17)),
        ("odd-parallel", "InOrbitalParallel", 1, [], bad_count.format(0, 1)),
        ("unexpected-rbm", "InSpinRBM_PhysLayer", 1, [], bad_count.format(0, 1)),
        ("unexpected-dh", "InDH2", 1, [], bad_count.format(0, 1)),
    ]
    for case, key, count, rows, error in cases:
        work = root / case
        prepare_case(work, complex_type=0, gutz_count=1, mode=1)
        if key.startswith("Ls"):
            names = work / "namelist.def"
            names.write_text(names.read_text().replace("CoulombIntra coulombintra.def\n", ""))
            mod = work / "modpara.def"
            mod.write_text(mod.read_text().replace("NLanczosMode 0",
                           "NLanczosMode 1\nNLanczosStep 1\nNLanczosEstimatorMode 1"))
        else:
            # OneBodyG follows the named initializers in the keyword loop.
            definition(work, "OneBodyG", 1, [pair])
        definition(work, key, count, rows)
        run(work, command, f"Error in {key.lower()}.def: {error}")


if __name__ == "__main__":
    command = sys.argv[2:] + [str(Path(sys.argv[1]).resolve()), "-e", "namelist.def", "initial.def"]
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
        check(Path(tmp), command)
