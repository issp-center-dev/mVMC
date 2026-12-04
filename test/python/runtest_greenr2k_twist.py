"""Exact structure factors of diagonal four-site mixtures and a one-body phase probe."""
import cmath
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from runtest_varbin import write_def


def check(green, directory, cdw, degrees, positions, probe=False):
    directory.mkdir()
    output = directory / "output"
    output.mkdir()
    (directory / "namelist.def").write_text(
        "ModPara modpara.def\nOneBodyG greenone.def\nTwoBodyG greentwo.def\n")
    (directory / "modpara.def").write_text("CDataFileHead zvo\nNsite 4\nNDataIdxStart 1\nNDataQtySmp 1\n")
    geometry = ["1 0 0", "0 1 0", "0 0 1", f"0 {degrees} 0", "1 0 0", "0 4 0", "0 0 1"]
    geometry.extend(f"0 {r} 0 0" for r in positions)
    geometry.extend(["2 2", "G 0 0 0", "Y 0 0.5 0", "1 4 1"])
    (directory / "geometry.dat").write_text("\n".join(geometry) + "\n")
    origin = positions.index(0)
    one, two = {}, {}
    for j, r in enumerate(positions):
        for s in (0, 1):
            one[origin, s, j, s] = 0.5 if r == 0 else 0.0
            if probe and r == 3 and s == 0:
                one[origin, s, j, s] = 0.125
            for t in (0, 1):
                # Average over a configuration and its one-site translation.
                density = 0.5 if r % 2 == (0 if cdw else s ^ t) else 0.0
                two[origin, s, origin, s, j, t, j, t] = density
                if s != t:
                    two[origin, s, j, s, j, t, origin, t] = density if r == 0 else 0.0
    for name, keyword, suffix, rows in (("greenone", "NCisAjs", "cisajs", one),
                                         ("greentwo", "NCisAjsCktAltDC", "cisajscktalt", two)):
        indices = [" ".join(map(str, idx)) for idx in rows]
        write_def(directory, name + ".def", keyword, len(rows), indices)
        (output / f"zvo_{suffix}_001.dat").write_text(
            "".join(f"{idx} {value} 0\n" for idx, value in zip(indices, rows.values())))
    run = subprocess.run([green, "namelist.def", "geometry.dat"], cwd=directory,
                         capture_output=True, text=True, timeout=30)
    if run.returncode:
        raise AssertionError(run.stdout + run.stderr)
    rows = [row.split() for row in (output / "zvo_corr.dat").read_text().splitlines()
            if row.strip() and not row.lstrip().startswith("#")]
    # The written path runs from 0 to pi, where exp(-ikR) equals (-1)**R.
    for row, k in ((rows[0], 0.0), (rows[-1], math.pi)):
        values = [complex(float(row[i]), float(row[i+1])) for i in range(1, 13, 2)]
        staggered = sum((-1)**r * cmath.exp(-1j*k*r) for r in positions) / 4
        density = staggered if cdw else 0.0
        sz = 0.0 if cdw else staggered/4
        transverse = 0.0 if cdw else 0.125
        # R=3 has the unique shortest representative -1, one cell to the left.
        spin_up = 0.5 + (0.125*cmath.exp(1j*(k-math.radians(degrees))) if probe else 0.0)
        expected = [spin_up, 0.5, density, sz, transverse, sz + transverse]
        for actual, exact in zip(values, expected):
            if not cmath.isclose(actual, exact, rel_tol=0, abs_tol=6e-6):  # corr.dat is formatted with E15.5
                raise AssertionError(f"{directory.name}: k={k}, got {values}, expected {expected}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as work:
        for cdw in (False, True):
            for angle in (0, 180):
                check(sys.argv[1], Path(work)/f"mix-{cdw}-{angle}", cdw, angle, [0, 1, 2, 3])
        check(sys.argv[1], Path(work)/"relabelled", False, 180, [3, 0, 1, 2])
        check(sys.argv[1], Path(work)/"one-body", False, 70, [0, 1, 2, 3], probe=True)
