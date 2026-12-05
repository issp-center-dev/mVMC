"""Check the requested conduction count by summing the measured site densities."""
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from runtest_varbin import write_def


def check(work, dry, command, sites, ncond):
    work.mkdir()
    (work / "stan.in").write_text(
        f'model="Kondo"\nlattice="chain"\nL={sites}\nLsub={sites}\n'
        f't=1\nJ=1\nncond={ncond}\n2Sz=0\nNMPTrans=1\nNSPGaussLeg=1\n'
        'NVMCCalMode=1\nNVMCWarmUp=8\nNVMCSample=32\nComplexType=1\nRndSeed=67\n')
    subprocess.run([dry, "stan.in"], cwd=work, check=True, stdout=subprocess.DEVNULL)
    files = dict(row.split() for row in (work / "namelist.def").read_text().splitlines() if row.strip())
    rows = [f"{i} {s} {i} {s}" for i in range(2*sites) for s in (0, 1)]
    write_def(work, files["OneBodyG"], "NCisAjs", len(rows), rows)
    result = subprocess.run(command, cwd=work, capture_output=True, text=True, timeout=60)
    if (sites+ncond) % 2:
        if result.returncode == 0 or "NLocalSpin + NCond must be even" not in result.stderr:
            raise AssertionError(result.stdout + result.stderr)
        return
    if result.returncode:
        raise AssertionError(result.stderr)
    local = dict(map(int, row.split()) for row in
                 (work / files["LocSpin"]).read_text().splitlines()[5:] if row.strip())
    density = [0.0, 0.0]
    for line in (work / "output/zvo_cisajs_001.dat").read_text().splitlines():
        if line.strip():
            i, _, _, _, re, _ = line.split()
            density[local[int(i)]] += float(re)
    if not (math.isclose(density[0], ncond, rel_tol=0, abs_tol=1e-10) and
            math.isclose(density[1], sites, rel_tol=0, abs_tol=1e-10)):
        raise AssertionError(f"requested {ncond} conduction electrons, {sites} local spins: {density}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
        for sites, ncond in ((2, 2), (3, 2), (3, 3), (3, 4), (3, 6), (4, 4)):
            check(Path(tmp)/f"L{sites}-N{ncond}", sys.argv[2],
                  sys.argv[3:] + [sys.argv[1], "-e", "namelist.def"], sites, ncond)
