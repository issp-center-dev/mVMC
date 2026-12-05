"""An unsuccessful direct SR solve must reach the caller and preserve a prior checkpoint."""
from pathlib import Path
import subprocess
import sys
import tempfile

from runtest_varbin import prepare_case


def set_solver_parameters(modpara, original, singular):
    samples, shift = (2, "0") if singular else (60, "0.02")
    modpara.write_text(original.replace("NSROptItrStep 3", "NSROptItrStep 4")
                       .replace("NVMCSample 32", f"NVMCSample {samples}")
                       .replace("DSROptStaDel 0.01", f"DSROptStaDel {shift}"))


def check(directory, command):
    prepare_case(directory, 0, 1, 0)
    modpara = directory / "modpara.def"
    original = modpara.read_text()
    checkpoint = directory / "output/zqp_opt.dat"
    previous = None
    for singular in (True, False, True):
        set_solver_parameters(modpara, original, singular)
        run = subprocess.run(command, cwd=directory, capture_output=True, text=True, timeout=60)
        current = ((checkpoint.read_bytes(), checkpoint.stat().st_mtime_ns)
                   if checkpoint.exists() else None)
        if singular:
            if run.returncode == 0 or "StcOpt info=" not in run.stderr or current != previous:
                raise AssertionError(f"singular solve: exit={run.returncode}\n{run.stderr}")
        else:
            steps = (directory / "output/zvo_out_007.dat").read_text().splitlines()
            if run.returncode != 0 or current is None or len(steps) != 4:
                raise AssertionError(f"regularized solve: exit={run.returncode}, steps={len(steps)}\n{run.stderr}")
            previous = current


def check_multidef(directory, binary, launcher):
    for name in ("good", "bad"):
        group = directory / name
        prepare_case(group, 0, 1, 0)
        modpara = group / "modpara.def"
        set_solver_parameters(modpara, modpara.read_text(), singular=(name == "bad"))
    # World rank zero belongs to the successful group.
    (directory / "dirs").write_text("good\nbad\n")
    # Each group has one rank. Its SR diagnostic identifies the failing
    # group without relying on launcher-specific rank environment variables.
    wrapper = directory / "rank-exit.sh"
    wrapper.write_text(
        'output=$("$@" 2>&1)\n'
        'status=$?\n'
        'printf "%s\\n" "$output" >&2\n'
        'case "$output" in\n'
        '  *"StcOpt info="*) group=bad ;;\n'
        '  *) group=good ;;\n'
        'esac\n'
        'printf "vmc-exit %s %d\\n" "$group" "$status"\n'
    )
    command = launcher + ["sh", str(wrapper), binary, "-m", "2", "dirs", "namelist.def", "initial.def"]
    run = subprocess.run(command, cwd=directory, capture_output=True, text=True, timeout=60)
    exits = sorted(line for line in run.stdout.splitlines() if line.startswith("vmc-exit "))
    if run.returncode != 0 or exits != ["vmc-exit bad 0", "vmc-exit good 1"]:
        raise AssertionError(f"MultiDef rank exits: {exits}\n{run.stderr}")
    if not (directory / "good/output/zqp_opt.dat").is_file() or (directory / "bad/output/zqp_opt.dat").exists():
        raise AssertionError("expected a checkpoint only from the successful group")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
        if sys.argv[1] == "--multidef":
            check_multidef(Path(tmp), sys.argv[2], sys.argv[3:])
        else:
            check(Path(tmp)/"sr", sys.argv[2:] + [sys.argv[1], "-e", "namelist.def", "initial.def"])
