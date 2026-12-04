"""Restart parsing, row boundaries and last-record precedence."""
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from runtest_varbin import prepare_case


def check(root, command):
    reference = None
    for case in ("single", "multiple", "unspecified", "absent", "empty", "v14-short",
                 "short-header", "short-parameter", "bad-number", "wrapped", "broken-rows", "extra", "binary"):
        work = root / case
        prepare_case(work, complex_type=1, gutz_count=1, mode=1)
        path = work / "initial.def"
        fields = path.read_text().split()
        if case == "multiple":
            first = fields[:]
            first[-3] = "-0.5"
            path.write_text(" ".join(first) + "\n\n" + "\t".join(fields))
        elif case == "absent":
            path.unlink()
        elif case == "empty":
            path.write_text(" \n\t")
        elif case == "v14-short":
            # v1.4 single-sample output emitted two fields per triplet.
            path.write_text(" ".join(v for i,v in enumerate(fields) if i%3 != 1))
        elif case == "short-header":
            path.write_text("1 2")
        elif case == "short-parameter":
            path.write_text(" ".join(fields[:-1]))
        elif case == "bad-number":
            fields[-2] += "x"
            path.write_text(" ".join(fields))
        elif case == "wrapped":
            path.write_text(" ".join(fields[:9]) + "\n" + " ".join(fields[9:]))
        elif case == "broken-rows":
            path.write_text(" ".join(fields[:-3]) + "\n" + " ".join(fields))
        elif case == "extra":
            path.write_text(" ".join(fields) + " 42")
        elif case == "binary":
            path.write_bytes(path.read_bytes() + b"\0\0")
        args = command + ([] if case == "unspecified" else ["initial.def"])
        result = subprocess.run(args, cwd=work, capture_output=True, text=True, timeout=45)
        output = work / "output/zvo_var_007.dat"
        if case in ("single", "multiple", "wrapped", "unspecified"):
            if result.returncode != 0 or not output.is_file():
                raise AssertionError(f"{case}: {result.stderr}")
            fields_out = output.read_text().split()
            if len(fields_out) != len(fields):
                raise AssertionError(f"{case}: incomplete output record")
            if case == "single":
                reference = fields_out
            elif case in ("multiple", "wrapped"):
                # Parallel sums can round the six energy fields differently.
                # The restored parameter triplets must agree exactly.
                if fields_out[6:] != reference[6:]:
                    raise AssertionError(f"{case}: the last parameter vector was not restored")
                for actual, expected in zip(fields_out[:6], reference[:6]):
                    if not math.isclose(float(actual), float(expected), rel_tol=1e-14, abs_tol=1e-14):
                        raise AssertionError(f"{case}: energy field {actual} differs from {expected}")
        elif result.returncode == 0 or "initial.def" not in result.stderr or output.exists():
            raise AssertionError(f"{case}: expected restart rejection, got {result.returncode}\n{result.stderr}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
        check(Path(tmp), sys.argv[2:] + [sys.argv[1], "-e", "namelist.def"])
