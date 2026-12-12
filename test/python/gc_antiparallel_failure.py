"""Reject crashes and sanitizer reports even when an expected error appears."""
import re

SIGNAL_MARKERS = ("Segmentation fault", "Sanitizer", "runtime error:",
                  "Abort trap", "Bus error", "core dumped")

# Intel MPI's Hydra launcher may kill the remaining ranks after MPI_Abort(1)
# and return 255. Only recognize the complete launcher report for signal 9.
HYDRA_ABORT = re.compile(
    r"application called MPI_Abort\((?:comm=0x[0-9a-fA-F]+|MPI_COMM_WORLD), 1\)")
HYDRA_CLEANUP = re.compile(
    r"^=+\n"
    r"= +BAD TERMINATION OF ONE OF YOUR APPLICATION PROCESSES\n"
    r"= +RANK \d+ PID \d+ RUNNING AT \S+\n"
    r"= +KILLED BY SIGNAL: 9 \(Killed\)\n"
    r"=+$", re.MULTILINE)


def reject_signal_reports(output):
    reports = [marker for marker in SIGNAL_MARKERS
               if marker.lower() in output.lower()]
    reports.extend(re.findall(r"\bsignal\s*:?\s*\d+\b|"
                              r"\bSIG(?:SEGV|ABRT|BUS|FPE|ILL|KILL|TERM)\b",
                              output, re.IGNORECASE))
    if reports:
        raise AssertionError("signal/sanitizer report {}:\n{}".format(
            reports, output[-4000:]))


def require_expected_failure(returncode, output, expected, *, mpi=False, stdout=""):
    # Death tests require the diagnostic on stderr, even when the launcher
    # writes its own messages to stdout. Inspect both streams for crashes.
    missing = [message for message in expected if message not in output]
    reports = output + "\n" + stdout
    cleanup = 0
    if mpi and returncode in (1, 255) and HYDRA_ABORT.search(reports):
        reports, cleanup = HYDRA_CLEANUP.subn("", reports)
    reject_signal_reports(reports)
    if missing or not (0 < returncode < 128 or (returncode == 255 and cleanup)):
        raise AssertionError("unexpected failure: exit={} missing={}:\n{}".format(
            returncode, missing, output[-4000:]))
