"""Exercise both regression drivers with controlled solver output."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    drivers = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        root = Path(tmp).resolve()
        wd = root / "test/python"
        refs = wd / "data/probe/ref"
        refs.mkdir(parents=True)
        row = " ".join(["1"] * 10) + "\n"
        (refs / "ref_mean.dat").write_text(row)
        (refs / "ref_std.dat").write_text(" ".join(["0.01"] * 10) + "\n")
        (root / "equal.dat").write_text(row)
        solver = root / "src/mVMC/vmc.out"
        solver.parent.mkdir(parents=True)
        solver.write_text(
            '#!/bin/sh\n'
            'mkdir -p output || exit 1\n'
            'cp "$PROBE_DATA" output/zqp_opt.dat || exit 1\n'
            'case "$2" in\n'
            '  */StdFace_CG.def) cp "$PROBE_CONTROL" output/zqp_opt.dat ;;\n'
            'esac\n'
        )
        solver.chmod(0o755)
        env = dict(os.environ, PROBE_DATA=str(root / "probe.dat"),
                   PROBE_CONTROL=str(root / "equal.dat"))
        for value, should_pass in [("1", True), ("3", False), ("nan", False), ("inf", False)]:
            (root / "probe.dat").write_text(" ".join([value] * 10) + "\n")
            for name in ("runtest.py", "runtest_sr.py"):
                run = subprocess.run([sys.executable, str(drivers / name), "probe"],
                                     cwd=str(wd), env=env)
                if (run.returncode == 0) != should_pass:
                    raise AssertionError("{} with {} returned {}".format(name, value, run.returncode))


if __name__ == "__main__":
    main()
