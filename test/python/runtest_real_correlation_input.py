"""Check real correlation factors with genuinely complex pair orbitals."""
from pathlib import Path
import subprocess
import sys
import tempfile

from runtest_varbin import prepare_case, write_def


FACTORS = ("Gutzwiller", "Jastrow", "SpinJastrow")


def prepare(directory, route, factor):
    prepare_case(directory, complex_type=1, gutz_count=1, mode=1)
    pairs = [f"{i} {j} 0" for i in range(4) for j in range(4) if i != j]
    restart = directory / "initial.def"
    fields = restart.read_text().split()
    # Insert one Jastrow and one SpinJastrow triplet before the pair orbitals.
    fields[9:9] = ["0.1", "0", "0", "-0.2", "0", "0"]
    with (directory / "namelist.def").open("a") as names:
        for i, name in enumerate(FACTORS):
            definition = "gutzwilleridx.def" if i == 0 else f"{name}.def"
            if i > 0:
                write_def(directory, definition, f"N{name}Idx", 1, pairs + ["0 1"], 0)
                names.write(f"{name} {definition}\n")
            if name == factor and route == "definition":
                path = directory / definition
                path.write_text(path.read_text().replace("ComplexType 0", "ComplexType 1"))
            imag_column = 7 + 3*i
            if name == factor and route == "restart":
                fields[imag_column] = "1e-15"
            if route != "restart-only":
                imag = "-1e-15" if name == factor and route == "named" else "0"
                initial = f"In{name}.def"
                write_def(directory, initial, f"N{name}Idx", 1,
                          [f"0 {fields[imag_column - 1]} {imag}"])
                names.write(f"In{name} {initial}\n")
    restart.write_text(" ".join(fields) + "\n")


def main():
    # CTest optionally appends the MPI launcher, its count flag and the rank count.
    command = sys.argv[2:] + [str(Path(sys.argv[1]).resolve()), "-e", "namelist.def", "initial.def"]
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
        root = Path(tmp)
        reference = None
        cases = [("restart-only", None), ("valid", None)]
        cases.extend((route, name) for name in FACTORS for route in ("definition", "named", "restart"))
        for route, factor in cases:
            directory = root / f"{route}-{factor}"
            prepare(directory, route, factor)
            run = subprocess.run(command, cwd=directory, stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, text=True, timeout=45)
            output = directory / "output/zvo_out_007.dat"
            if factor is None:
                if run.returncode or not output.is_file():
                    raise AssertionError(f"{route}: valid complex orbitals rejected\n{run.stdout}")
                measured = output.read_bytes()
                if reference is not None and measured != reference:
                    raise AssertionError("valid named values changed the restart result")
                reference = measured
            else:
                expected = (f"{factor} requires ComplexType 0" if route == "definition"
                            else f"{factor}[0] requires a zero imaginary part")
                if run.returncode == 0 or expected not in run.stdout or output.exists():
                    raise AssertionError(f"{route}/{factor}: expected input failure '{expected}'\n{run.stdout}")
            print(route, factor or "", "PASS", flush=True)


if __name__ == "__main__":
    main()
