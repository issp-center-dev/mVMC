"""Two decoupled dimers with one electron per spin and uniform pair amplitudes."""
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from backflow_def_helper import build_chain_nn_backflow, write_chain_nn_backflow
from runtest_bf_fsz import write_orbital_general
from runtest_varbin import prepare_case, write_def


def check(root, command, term, orbital_type, b, general=False, backflow=False, mpi=False):
    case = root / f"{term}-{orbital_type}-{b}-{general}-{backflow}"
    prepare_case(case, 0, 1, 1)
    mod = case / "modpara.def"
    mod.write_text(mod.read_text().replace("Ncond 4", "Ncond 2"))
    names = case / "namelist.def"
    names.write_text("ModPara modpara.def\nLocSpin locspn.def\nTrans trans.def\n"
                     "Orbital orbitalidx.def\nTransSym qptransidx.def\n")
    write_def(case, "orbitalidx.def", "NOrbitalIdx", 1,
              [f"{i} {j} 0" for i in range(4) for j in range(4)] + ["0 1"], orbital_type)
    parameters = []
    if backflow:
        write_chain_nn_backflow(case, length=4)
        count = build_chain_nn_backflow(length=4).n_proj_bf
        parameters = [1] + [0]*(count-1)
        with names.open("a") as f:
            f.write("BF bf.def\nBFRange rangebf.def\n")
    if general:
        write_orbital_general(case, 4, complex_type=orbital_type)
        names.write_text(names.read_text().replace("Orbital orbitalidx.def", "OrbitalGeneral orbitalidxgen.def"))
        parameters.extend(int(i < 4 <= j) for i in range(8) for j in range(i+1, 8))
    else:
        parameters.append(1)
    fields = ["0"]*6 + [str(x) for value in parameters for x in (value, 0, 0)]
    (case / "initial.def").write_text(" ".join(fields) + "\n")
    hopping, interactions = [], []
    for i in range(4):
        j = i ^ 1
        imag = b if i < j else -b
        hopping += [f"{i} 0 {j} 0 1 {imag if term == 'Trans' else 0}", f"{i} 1 {j} 1 1 0"]
        if term == "InterAll":
            # The sum over the down-spin densities is exactly one.
            interactions.extend(f"{i} 0 {j} 0 {k} 1 {k} 1 0 {-imag}" for k in range(4))
    write_def(case, "trans.def", "NTransfer", len(hopping), hopping)
    if interactions:
        write_def(case, "interall.def", "NInterAll", len(interactions), interactions)
        with names.open("a") as f:
            f.write("InterAll interall.def\n")
    run = subprocess.run(command, cwd=case, capture_output=True, text=True, timeout=60)
    output = case / "output/zvo_out_007.dat"
    if b and orbital_type == 0 and not (general and backflow):
        diagnostic = (f"Error: {term} row 0 has an imaginary coefficient. "
                      "Use ComplexType = 1 (Standard) or ComplexType 1 (Expert orbital).")
        # Some launchers forward application stderr on stdout. Require one
        # complete diagnostic on either stream for MPI, and on stderr directly.
        streams = (run.stderr, run.stdout) if mpi else (run.stderr,)
        if run.returncode != 1 or not any(diagnostic in s for s in streams) or output.exists():
            raise AssertionError(f"{case.name}: expected input rejection\n{run.stdout}\n{run.stderr}")
    else:
        if run.returncode != 0:
            raise AssertionError(run.stderr)
        e, _, h2 = map(float, output.read_text().split()[:3])
        if not (math.isclose(e, -2, rel_tol=0, abs_tol=1e-10) and
                math.isclose(h2, 4 + b*b, rel_tol=0, abs_tol=1e-10)):
            raise AssertionError(f"{case.name}: E={e}, H²={h2}")


if __name__ == "__main__":
    mpi = bool(sys.argv[2:])
    command = sys.argv[2:] + [sys.argv[1], "-e", "namelist.def", "initial.def"]
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
        for term in ("Trans", "InterAll"):
            for orbital_type in (0, 1):
                for b in (0, 1):
                    check(Path(temp), command, term, orbital_type, b, mpi=mpi)
            for general, backflow in ((True, False), (False, True), (True, True)):
                check(Path(temp), command, term, 0, 1, general, backflow, mpi=mpi)
