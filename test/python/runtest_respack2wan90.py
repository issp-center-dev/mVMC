"""Check the RESPACK converter through its command-line entry point."""
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


def matrix_input(scale, ending):
    blocks = []
    expected = {}
    for x in (0, 1):
        rows = ["{} 0 0".format(x)]
        for i in (1, 2):
            for j in (1, 2):
                real = scale * (100 * x + 10 * i + j)
                imag = scale * (i - j)
                rows.append("{} {} {} {}".format(i, j, real, imag))
                expected[x, 0, 0, i, j] = complex(real, imag)
        blocks.append("\n".join(rows))
    return "header\nheader\nheader\n" + "\n\n".join(blocks) + ending, expected


def check_matrix(path, expected):
    lines = path.read_text().splitlines()
    assert [int(s) for s in lines[1:3]] == [2, 2]
    assert lines[3].split() == ["1", "1"]
    assert len(lines[4:]) == len(expected)
    actual = {}
    for line in lines[4:]:
        x, y, z, i, j, real, imag = line.split()
        actual[int(x), int(y), int(z), int(i), int(j)] = complex(float(real), float(imag))
    assert actual == expected


def main(converter):
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        work = Path(tmp)
        for directory in ("dir-wan", "dir-intW", "dir-intJ", "dir-wfn"):
            (work / directory).mkdir()
        (work / "dir-wfn/dat.lattice").write_text("2 0 0\n0 2 0\n0 0 2\n")
        (work / "dir-wan/dat.wan-center").write_text("header\nheader\n0 0 0\n1 0 0\n")
        matrices = [("dir-wan/dat.h_mat_r", "hr", 1),
                    ("dir-intW/dat.Wmat", "ur", 2), ("dir-intJ/dat.Jmat", "jr", 3)]
        for index, ending in enumerate(("\n\n", "\n", "", "\n \t\n\n")):
            seed = "probe{}".format(index)
            expected = {}
            for source, suffix, scale in matrices:
                content, expected[suffix] = matrix_input(scale, ending)
                (work / source).write_text(content)
            subprocess.run([sys.executable, str(converter), seed], cwd=str(work), check=True)
            for suffix, values in expected.items():
                check_matrix(work / ("{}_{}.dat".format(seed, suffix)), values)
            geom = (work / (seed + "_geom.dat")).read_text().splitlines()
            assert geom[3] == "2"
            np.testing.assert_allclose(np.loadtxt(geom[:3]), 1.058354498 * np.eye(3), atol=1e-6)
            np.testing.assert_allclose(np.loadtxt(geom[4:]), [[0, 0, 0], [0.5, 0, 0]])


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
