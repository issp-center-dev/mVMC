"""Tests of the Holstein-type electron-phonon coupling with vmc.out.

  exact     eigenstates: the energy of every bin is exact and has no variance
  input     unsupported settings and malformed files are rejected with a message
  measure   measurement at fixed parameters against exact expectation values
  sr        SR averages <O>, <HO>, <OO> and the energy gradient against exact values
  single    optimizing one parameter moves that entry of the parameters only
  optimize  SR optimization, then a measurement started from the written file
  omp       the same samples evaluated with 1 and 4 OpenMP threads agree
  width     a strongly displaced oscillator is sampled correctly for several
            proposal widths, and a width that cannot reach it is rejected

The exact values of "measure" and "sr" come from an independent evaluation of
the same wave function (phonon_reference/). The statistical tests use many
bins or independent runs and accept deviations below --zmax standard errors.
"sr" needs a Testing=ON build (MVMC_PHONON_SR_DUMP).
"""
import argparse
import math
import os
import re
import shutil
import sys
import tempfile

import numpy as np

import phonon_case as pc

SQRT2 = math.sqrt(2.0)
OPEN2 = [[0, 1, -1.0], [1, 0, -1.0]]
BAD_OUTPUT = ("Segmentation fault", "Floating point exception", "AddressSanitizer",
              "runtime error:", "SIGSEGV", "SIGFPE", "SIGABRT")


class Context:
    def __init__(self, args):
        self.binary = os.path.abspath(args.binary)
        self.mpi = args.mpi
        self.ranks = args.ranks if args.mpi else 1
        self.zmax = args.zmax
        self.seed = args.seed
        self.keep = args.keep
        self.root = tempfile.mkdtemp(prefix="phonon_{}_".format(args.test), dir=os.getcwd())

    def workdir(self, name):
        return os.path.join(self.root, name)

    def run(self, workdir, **kwargs):
        return pc.run_vmc(self.binary, workdir, ranks=self.ranks, mpi=self.mpi, **kwargs)

    def run_ok(self, workdir, **kwargs):
        code, output = self.run(workdir, **kwargs)
        if code != 0 or any(marker in output for marker in BAD_OUTPUT):
            raise AssertionError("vmc.out failed (exit {}) in {}:\n{}".format(
                code, workdir, output[-3000:]))
        return output

    def finish(self):
        if not self.keep:
            shutil.rmtree(self.root, ignore_errors=True)


def require_finite(label, values):
    """Comparisons with NaN are false, so a non-finite value has to be an error
    before any criterion is applied."""
    values = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(values)):
        raise AssertionError("{}: non-finite value(s) {}".format(
            label, values[~np.isfinite(values)][:5]))


def read_finite_measurement(workdir, nbin):
    m = pc.read_measurement(workdir, nbin)
    for key, values in m.items():
        require_finite("{} in {}".format(key, workdir), values)
    return m


# ----------------------------------------------------------------------
# exact
# ----------------------------------------------------------------------
def check_exact(ctx, name, spec, energy, x_ref=None):
    nsample, nbin, warmup, interval = 400, 3, 40, 1
    nm = len(spec["omega"])
    wd = ctx.workdir(name)
    pc.write_input(spec, wd, mode=1, nsample=nsample, nbin=nbin, warmup=warmup,
                   interval=interval, seed=ctx.seed)
    ctx.run_ok(wd)
    m = read_finite_measurement(wd, nbin)
    dev = np.abs(m["E"] - energy).max()
    var = np.abs(m["E2"] - m["E"] ** 2).max()
    print("  {:22s} max |E - {:+.7f}| = {:.1e}, max |<E^2> - <E>^2| = {:.1e}".format(
        name, energy, dev, var))
    if not (dev < 1e-9 and var < 1e-8):
        raise AssertionError("{}: the energy is not the exact eigenvalue".format(name))
    if x_ref is not None:
        x = m["x"].mean(axis=0)
        if np.abs(x - np.asarray(x_ref)).max() > 0.1:
            raise AssertionError("{}: <x> = {} differs from {}".format(name, x, x_ref))
    # proposals summed over the chains: interval * modes per sweep and chain
    counters = pc.read_phonon_counters(wd)
    expected = [ctx.ranks * interval * nm * (warmup + nsample)] + \
               [ctx.ranks * interval * nm * (nsample + 1)] * (nbin - 1)
    got = [row[1] for row in counters]
    if got != expected:
        raise AssertionError("{}: phonon proposals {} != {}".format(name, got, expected))
    if any(row[3] != 0 for row in counters):
        raise AssertionError("{}: non-finite phonon proposals were counted".format(name))


def test_exact(ctx):
    ones = [[1.0, 1.0], [1.0, 1.0]]
    # uniform pair state on the ring without coupling: E = -4t
    check_exact(ctx, "ring4_uncoupled", pc.chain_spec(4, True, 0.0, 2.0, 0.0, 1), -4.0)
    # both electrons in the bonding orbital (-2t); the modes are in the first
    # and the second excited state. q = 0 is a node of mode 0, so the initial
    # coordinate has to be drawn again.
    spec = dict(nsite=2, hop=OPEN2, U=[0.0, 0.0], omega=[0.7, 1.3],
                T=[[0.8, -0.5], [0.3, 1.1]], g=[[0.0, 0.0], [0.0, 0.0]], s=[0.0, 0.0],
                c=[[0.0, 1.0], [0.0, 0.0, 1.0]], alpha=None, beta=None, F=ones)
    check_exact(ctx, "excited_oscillators", spec, -2.0 + 0.7 + 2.0 * 1.3)
    # one mode with x = 1.5 q, coupled to the total density and shifted.
    # Force on x: 2 g - s = 0.1, on q: 0.15. With T (2 alpha + beta) = -0.15/omega
    # the state is an eigenstate with E = -2 - 0.15^2/(2 omega), <x> = -1.5*0.15/omega.
    spec = dict(nsite=2, hop=OPEN2, U=[0.0, 0.0], omega=[0.8], T=[[1.5]],
                g=[[0.3, 0.3]], s=[0.5], c=[[1.0, 0.0]], alpha=[[-0.2], [-0.2]],
                beta=[0.275], F=ones)
    check_exact(ctx, "displaced_oscillator", spec, -2.0 - 0.15 ** 2 / 1.6,
                x_ref=[-1.5 * 0.15 / 0.8])


# ----------------------------------------------------------------------
# input
# ----------------------------------------------------------------------
def sub(filename, pattern, replacement):
    def mutate(wd):
        path = os.path.join(wd, filename)
        with open(path) as f:
            text = f.read()
        new, count = re.subn(pattern, replacement, text, count=1, flags=re.M)
        if count != 1:
            raise RuntimeError("pattern {!r} not found in {}".format(pattern, filename))
        with open(path, "w") as f:
            f.write(new)
    return mutate


def drop_keyword(keyword):
    return sub("namelist.def", r"^\s*{}\s+\S+\n".format(keyword), "")


def add_file(keyword, filename, label, count, rows, third_line=None):
    def mutate(wd):
        pc._write(os.path.join(wd, filename), label, count, rows, third_line)
        with open(os.path.join(wd, "namelist.def"), "a") as f:
            f.write("{:>16}  {}\n".format(keyword, filename))
    return mutate


def both(*mutators):
    def mutate(wd):
        for m in mutators:
            m(wd)
    return mutate


UNSUPPORTED = "electron-phonon coupling does not support"

# (name, mutation, expected text[, command-line options]).
INPUT_CASES = [
    # One spin per pair, including the contractions added for TwoBodyGEx.
    ("spin_one", sub("greenone.def", r"^0 0 1 0$", "0 0 1 1"),
     "greenone.def at data row 2: electron-phonon coupling requires equal spins"),
    ("spin_two", add_file("TwoBodyG", "two.def", "NCisAjsCktAltDC", 1,
                           [(0, 0, 0, 1, 1, 1, 1, 0)]),
     "two.def at data row 1: electron-phonon coupling requires equal spins"),
    ("spin_two_ex", add_file("TwoBodyGEx", "twoex.def", "NCisAjsCktAlt", 1,
                              [(0, 0, 0, 0, 1, 1, 1, 0)]),
     "twoex.def at data row 1: electron-phonon coupling requires equal spins"),
    ("complex_weight", sub("qptransidx.def", r"^0 1\.0$", "0 1 1"),
     "requires a real TransSym weight"),
    ("complex_restart", sub("initial.def", r"^((?:\S+ +){7})\S+", r"\g<1>1.0"),
     "finite real initial value for electronic parameter 0"),
    ("complex_in_orbital", add_file("InOrbital", "inorb.def", "NOrbitalIdx", 4,
                                    [(i, 1, int(i == 3)) for i in range(4)]),
     "finite real initial value for electronic parameter 3"),
    ("complex_in_anti", add_file("InOrbitalAntiParallel", "inanti.def", "NOrbitalIdx", 4,
                                 [(i, 1, int(i == 1)) for i in range(4)]),
     "finite real initial value for electronic parameter 1"),
    ("in_orbital_index", add_file("InOrbital", "inorb.def", "NOrbitalIdx", 4,
                                   [(i, 1, 0) for i in range(1, 5)]),
     "inorb.def at data row 4: expected an orbital index"),
    # settings that are not connected to the phonon code
    ("sr_cg", sub("modpara.def", r"NSRCG\s+0", "NSRCG 1"), UNSUPPORTED + " NSRCG"),
    ("split", sub("modpara.def", r"NSplitSize\s+1", "NSplitSize 2"), UNSUPPORTED + " NSplitSize"),
    ("update_path_2", sub("modpara.def", r"NExUpdatePath\s+0", "NExUpdatePath 2"),
     UNSUPPORTED + " NExUpdatePath"),
    ("lanczos", sub("modpara.def", r"NLanczosMode\s+0", "NLanczosMode 1"),
     UNSUPPORTED + " the Lanczos step"),
    ("complex_orbital", sub("orbitalidx.def", r"ComplexType 0", "ComplexType 1"),
     UNSUPPORTED + " complex variational parameters"),
    ("exchange", add_file("Exchange", "exchange.def", "NExchange", 1, [(0, 1, 0.5)]),
     UNSUPPORTED + " Exchange"),
    ("pair_hop", add_file("PairHop", "pairhop.def", "NPairHop", 1, [(0, 1, 0.5)]),
     UNSUPPORTED + " Exchange"),
    ("inter_all", add_file("InterAll", "interall.def", "NInterAll", 1,
                           [(0, 0, 0, 0, 1, 1, 1, 1, 0.5, 0.0)]), UNSUPPORTED + " Exchange"),
    ("spin_flip_trans", sub("trans.def", r"^0 0 1 0 ", "0 0 1 1 "), "flips the spin"),
    ("reweight", sub("modpara.def", r"NStore", "reweight 1\nNStore"), UNSUPPORTED + " reweight"),
    ("orbital_general", sub("namelist.def", r"Orbital  orbitalidx.def",
                            "OrbitalGeneral  orbitalidx.def"), UNSUPPORTED + " OrbitalGeneral"),
    ("rbm", add_file("ChargeRBM_HiddenLayer", "rbm.def", "NChargeRBM_HiddenLayer", 1,
                     [(0, 0), (0, 1)], "ComplexType 0"), UNSUPPORTED + " RBM"),
    ("backflow", both(add_file("BF", "bf.def", "NBF", 1, []),
                      add_file("BFRange", "bfrange.def", "NBFRange 1", 1, [])),
     UNSUPPORTED + " BackFlow"),
    ("opttrans", add_file("OptTrans", "opttrans.def", "NQPOptTrans", 1, []),
     UNSUPPORTED + " OptTrans", ["-o"]),
    # combinations that the existing input checks already exclude
    ("local_spin", both(sub("locspn.def", r"NlocalSpin 0", "NlocalSpin 1"),
                        sub("locspn.def", r"^0 0$", "0 1")), "NLocalSpin + NCond must be even"),
    ("grand_canonical", sub("modpara.def", r"NLanczosMode   0",
                            "NLanczosMode   0\nNGrandCanonical 1"),
     "NGrandCanonical=1 requires complex variational parameters"),
    ("ls_trans", add_file("LsTrans", "lstrans.def", "NLsTrans", 1, [(0, 0, 1, 0, 1.0, 0.0)]),
     "LsTrans/LsInterAll requires"),
    # required files and ModPara
    ("no_omega", drop_keyword("PhononOmega"), "is given without PhononOmega"),
    ("no_ft", drop_keyword("PhononFT"), "PhononOmega requires PhononFT and PhononCoeff"),
    ("no_coeff", drop_keyword("PhononCoeff"), "PhononOmega requires PhononFT and PhononCoeff"),
    ("sigma_negative", sub("modpara.def", r"DPhononSigma\s+\S+", "DPhononSigma -1.0"),
     "DPhononSigma must be finite, positive"),
    ("sigma_zero", sub("modpara.def", r"DPhononSigma\s+\S+", "DPhononSigma 0.0"),
     "DPhononSigma must be finite, positive"),
    ("sigma_huge", sub("modpara.def", r"DPhononSigma\s+\S+", "DPhononSigma 1e200"),
     "DPhononSigma must be finite, positive and at most"),
    ("sigma_tiny", sub("modpara.def", r"DPhononSigma\s+\S+", "DPhononSigma 1e-200"),
     "is too small"),
    # the proposals of width 0.1 reach 0.67 from their centre: not the whole Gaussian
    ("sigma_too_narrow", sub("modpara.def", r"DPhononSigma\s+\S+", "DPhononSigma 0.1"),
     "is too small"),
    # the whole token must be a number
    ("sigma_trailing_text", sub("modpara.def", r"DPhononSigma\s+\S+", "DPhononSigma 1.5oops"),
     "DPhononSigma has an invalid value"),
    ("sigma_fortran_exponent", sub("modpara.def", r"DPhononSigma\s+\S+", "DPhononSigma 1.5D-1"),
     "DPhononSigma has an invalid value"),
    # PhononOmega
    ("omega_zero", sub("phononomega.def", r"^0 \S+", "0 0.0"), "the frequency must be positive"),
    ("omega_negative", sub("phononomega.def", r"^1 \S+", "1 -1.0"),
     "the frequency must be positive"),
    ("omega_duplicate", sub("phononomega.def", r"^1 (\S+)", r"0 \1"), "the mode is given twice"),
    ("omega_missing_row", sub("phononomega.def", r"^1 \S+\n", ""), "the file ended before this row"),
    ("omega_extra_row", sub("phononomega.def", r"\Z", "0 1.0\n"), "rows after the last expected one"),
    ("omega_count_negative", sub("phononomega.def", r"NPhononMode 2", "NPhononMode -2"),
     "must not be negative"),
    ("omega_count_zero", sub("phononomega.def", r"NPhononMode 2", "NPhononMode 0"),
     "the number of phonon modes"),
    ("omega_not_a_number", sub("phononomega.def", r"^0 \S+", "0 abc"), "expected 1 integer and 1 real"),
    ("omega_infinite", sub("phononomega.def", r"^0 \S+", "0 inf"), "expected 1 integer and 1 real"),
    ("omega_fractional_index", sub("phononomega.def", r"^0 (\S+)", r"0.5 \1"),
     "expected 1 integer and 1 real"),
    ("omega_extra_column", sub("phononomega.def", r"^0 (\S+)", r"0 \1 7"),
     "expected 1 integer and 1 real"),
    # PhononFT
    ("ft_duplicate", sub("phononft.def", r"^0 1 \S+", "0 0 0.5"), "the (mode, disp) pair is given twice"),
    ("ft_out_of_range", sub("phononft.def", r"^0 1 (\S+)", r"0 5 \1"), "is out of range"),
    ("ft_count", sub("phononft.def", r"NPhononFT 4", "NPhononFT 3"), "PhononFT must list all 4"),
    ("ft_nan", sub("phononft.def", r"^0 1 \S+", "0 1 nan"), "expected 2 integer and 1 real"),
    # PhononCoeff
    ("coeff_gap", sub("phononcoeff.def", r"^0 1 1$", "0 2 1"), "Every n from 0 to the highest order"),
    ("coeff_index_twice", sub("phononcoeff.def", r"^0 1 1$", "0 1 0"),
     "the coefficient index is given twice"),
    ("coeff_wrong_index", both(sub("phononcoeff.def", r"^0 0 0$", "0 0 1"),
                               sub("phononcoeff.def", r"^0 1 1$", "0 1 0")),
     "the index of that pair must be"),
    ("coeff_mode_range", sub("phononcoeff.def", r"^1 1 3$", "7 1 3"), "the mode index is out of range"),
    ("coeff_too_few", sub("phononcoeff.def", r"NPhononCoeff 4", "NPhononCoeff 3"),
     "PhononCoeff must give n=0 and n=1"),
    ("optflag_value", sub("phononcoeff.def", r"^3 0$", "3 7"), "the optimization flag must be 0 or 1"),
    ("optflag_twice", sub("phononcoeff.def", r"^3 0$", "2 0"), "is given twice"),
    ("optflag_missing", sub("phononcoeff.def", r"^3 0\n", ""), "the file ended before this row"),
    # EPCoupling and PhononShift
    ("coupling_nan", sub("epcoupling.def", r"^0 0 \S+", "0 0 nan"), "expected 2 integer and 1 real"),
    ("coupling_duplicate", sub("epcoupling.def", r"^1 1 (\S+)", r"0 0 \1"),
     "the (disp, site) pair is given twice"),
    ("coupling_site_range", sub("epcoupling.def", r"^1 1 (\S+)", r"1 9 \1"),
     "the site index is out of range"),
    ("coupling_too_many", sub("epcoupling.def", r"NEPCoupling 2", "NEPCoupling 9"),
     "EPCoupling has more rows"),
    ("shift_count", sub("phononshift.def", r"NPhononShift 2", "NPhononShift 1"),
     "PhononShift must list all 2"),
    ("shift_duplicate", sub("phononshift.def", r"^1 (\S+)", r"0 \1"), "the displacement is given twice"),
    # ElePhProj and ElePhProjAux
    ("alpha_index_range", sub("elephproj.def", r"^0 0 0$", "0 0 99"),
     "the parameter index is out of range"),
    ("alpha_pair_twice", sub("elephproj.def", r"^0 1 1$", "0 0 1"),
     "the (site, disp) pair is given twice"),
    ("alpha_unused", sub("elephproj.def", r"^0 1 1$", "0 1 0"), "is not used by any (site, disp) pair"),
    ("alpha_count_zero", sub("elephproj.def", r"NElePhProj 4", "NElePhProj 0"),
     "the number of ElePhProj parameters"),
    ("beta_index_range", sub("elephprojaux.def", r"^1 1$", "1 5"), "the parameter index is out of range"),
    ("beta_unused", sub("elephprojaux.def", r"^1 1$", "1 0"), "is not used by any displacement"),
    # XiNj and XiXj
    ("xinj_site_range", sub("xinj.def", r"^0 0 0$", "0 0 9"), "the site index is out of range"),
    ("xinj_index_twice", sub("xinj.def", r"^1 0 1$", "0 0 1"), "the output index is given twice"),
    ("xixj_disp_range", sub("xixj.def", r"^0 0 0$", "0 0 9"), "the displacement index is out of range"),
    # initial parameters
    ("initial_imaginary", sub("initial.def", r"0\.0 0\.0\n\Z", "0.5 0.0\n"),
     "is not a finite real number"),
    ("initial_truncated", sub("initial.def", r" \S+ 0\.0 0\.0\n\Z", "\n"),
     "incomplete restart record"),
]


def test_input(ctx):
    spec, _ = pc.load_reference("case2b")
    wd = ctx.workdir("baseline")
    pc.write_input(spec, wd, mode=1, nsample=100, nbin=1, warmup=10, seed=ctx.seed)
    ctx.run_ok(wd, timeout=120)
    # An InOrbital override can restore real values. A negative real
    # projection weight is allowed, as is an unused complex weight.
    wd = ctx.workdir("real_overrides")
    pc.write_input(spec, wd, nsample=100, warmup=10, seed=ctx.seed, trans_sym=[[0, 1], [1, 0]])
    sub("modpara.def", r"NMPTrans\s+2", "NMPTrans 1")(wd)
    sub("qptransidx.def", r"^0 1\.0\n1 1\.0$", "0 -1 0\n1 0 1")(wd)
    sub("initial.def", r"^((?:\S+ +){7})\S+", r"\g<1>1.0")(wd)
    add_file("InOrbital", "inorb.def", "NOrbitalIdx", 4, [(i, 1, 0) for i in range(4)])(wd)
    ctx.run_ok(wd, timeout=120)

    # The minimum printed for a high Hermite order must work verbatim.
    wd = ctx.workdir("sigma_threshold")
    high = pc.chain_spec(2, False, 0., 1., 0., 40)
    pc.write_input(high, wd, nsample=100, warmup=10, seed=ctx.seed, sigma=1.8)
    code, output = ctx.run(wd, timeout=60)
    match = re.search(r"Set DPhononSigma >= (\S+) ", output)
    if not match or code is None or code <= 0 or any(marker in output for marker in BAD_OUTPUT):
        raise AssertionError("missing minimum proposal width:\n" + output[-1000:])
    sub("modpara.def", r"DPhononSigma\s+\S+", "DPhononSigma " + match.group(1))(wd)
    ctx.run_ok(wd, timeout=120)

    failures = []
    for case in INPUT_CASES:
        name, mutate, expected = case[:3]
        options = case[3] if len(case) > 3 else ()
        wd = ctx.workdir(name)
        pc.write_input(spec, wd, mode=1, nsample=100, nbin=1, warmup=10, seed=ctx.seed)
        mutate(wd)
        code, output = ctx.run(wd, timeout=60, options=options)
        texts = (expected,)
        problem = None
        if code is None:
            problem = "did not terminate"
        elif code == 0:
            problem = "was accepted"
        elif code < 0 or any(marker in output for marker in BAD_OUTPUT):
            problem = "ended with a signal or a sanitizer report"
        elif not any(text in output for text in texts):
            problem = "was rejected without the expected message {!r}".format(texts[0])
        print("  {:24s} exit {}  {}".format(name, code, "ok" if problem is None else problem))
        if problem is not None:
            failures.append((name, problem, output[-800:]))
    # all Hermite coefficients of a mode are zero: caught when the parameters are loaded
    wd = ctx.workdir("zero_coefficients")
    zero = dict(spec, c=[[0.0, 0.0], spec["c"][1]])
    pc.write_input(zero, wd, mode=1, nsample=100, nbin=1, warmup=10, seed=ctx.seed)
    code, output = ctx.run(wd, timeout=60)
    ok = code not in (0, None) and "all Hermite coefficients of mode 0 are zero" in output
    print("  {:24s} exit {}  {}".format("zero_coefficients", code, "ok" if ok else "FAILED"))
    if not ok:
        failures.append(("zero_coefficients", "not rejected as expected", output[-800:]))
    # a displacement scale so large that the sum of x^2 overflows: the run
    # must stop instead of writing "inf"
    wd = ctx.workdir("observable_overflow")
    huge = pc.chain_spec(2, False, 0.0, 1.0, 0.0, 1)
    huge.update(alpha=None, beta=None, T=[[1e153, 0.0], [0.0, 1e153]])
    pc.write_input(huge, wd, mode=1, nsample=4000, nbin=1, warmup=10, seed=ctx.seed)
    code, output = ctx.run(wd, timeout=120)
    ok = code not in (0, None) and "is not finite" in output
    print("  {:24s} exit {}  {}".format("observable_overflow", code, "ok" if ok else "FAILED"))
    if not ok:
        failures.append(("observable_overflow", "not rejected as expected", output[-800:]))
    # Every individual local energy is finite. Its squared magnitude
    # has a finite mean, but the unnormalized sum can exceed DBL_MAX.
    huge = pc.chain_spec(2, False, 0., 1., 0., 1)
    huge.update(T=[[1.]], omega=[1.], c=[[1., 0.]], alpha=None, beta=None,
                g=[[5.e152, 5.e152]], s=[0.])
    wd = ctx.workdir("finite_moment")
    pc.write_input(huge, wd, nsample=100, warmup=10, seed=ctx.seed)
    ctx.run_ok(wd)
    require_finite("energy and second moment",
                   np.loadtxt(os.path.join(wd, "output", "zvo_out_001.dat"))[:3])
    wd = ctx.workdir("moment_overflow")
    pc.write_input(huge, wd, nsample=4000, warmup=10, seed=ctx.seed)
    code, output = ctx.run(wd, timeout=120)
    if (code is None or code <= 0 or "second energy moment is not finite" not in output or
            any(marker in output for marker in BAD_OUTPUT)):
        failures.append(("moment_overflow", "missing second moment diagnostic", output[-800:]))
    # optimization: the SR buffers are sized with int arithmetic, so a number
    # of parameters or of samples whose product does not fit must be rejected
    # before any memory is allocated
    for name, mutate in (
            ("sr_buffer_parameters",
             sub("phononcoeff.def", r"NPhononCoeff\s+\d+", "NPhononCoeff 30000")),
            ("sr_buffer_samples",
             sub("modpara.def", r"NVMCSample\s+\d+", "NVMCSample 200000000"))):
        wd = ctx.workdir(name)
        pc.write_input(spec, wd, mode=0, nsample=100, warmup=10, seed=ctx.seed)
        mutate(wd)
        code, output = ctx.run(wd, timeout=60)
        ok = (code not in (0, None) and code > 0 and
              not any(marker in output for marker in BAD_OUTPUT) and
              "the size of an SR buffer does not fit in an int" in output)
        print("  {:24s} exit {}  {}".format(name, code, "ok" if ok else "FAILED"))
        if not ok:
            failures.append((name, "not rejected as expected", output[-800:]))
    if failures:
        for name, problem, tail in failures:
            sys.stderr.write("--- {}: {}\n{}\n".format(name, problem, tail))
        raise AssertionError("{} input case(s) failed".format(len(failures)))
    print("  {} cases rejected as expected".format(len(INPUT_CASES) + 6))


# ----------------------------------------------------------------------
# statistics helpers
# ----------------------------------------------------------------------
class Rows:
    def __init__(self):
        self.rows = []

    def add(self, name, data, ref):
        require_finite(name, data)
        mean, se = pc.mean_se(data)
        if se > 0:
            z = (mean - ref) / se
        else:
            z = 0.0 if abs(mean - ref) <= 1e-10 * (1 + abs(ref)) else float("inf")
        self.rows.append((name, float(mean), float(se), float(ref), float(z)))

    def judge(self, label, zmax, show=()):
        zs = np.array([r[4] for r in self.rows if r[2] > 0])
        exact = [r for r in self.rows if r[2] == 0]
        bad = [r for r in self.rows if not abs(r[4]) < zmax]
        print("  {}: {} quantities ({} without noise), max |z| = {:.2f}, rms z = {:.2f}".format(
            label, len(self.rows), len(exact), np.abs(zs).max(), math.sqrt((zs ** 2).mean())))
        for r in self.rows:
            if r[0] in show:
                print("    {:16s} {: .6f} +- {:.6f}   exact {: .6f}   z {: .2f}".format(*r))
        for r in bad:
            print("    OUTSIDE {} standard errors: {}".format(zmax, r))
        if bad:
            raise AssertionError("{}: {} quantities deviate".format(label, len(bad)))


# ----------------------------------------------------------------------
# measure
# ----------------------------------------------------------------------
def add_measurement_rows(rows, m, ref, spec):
    ns, nm = spec["nsite"], len(spec["omega"])
    rows.add("E", m["E"], ref["E_total"])
    for r in range(nm):
        rows.add("x[{}]".format(r), m["x"][:, r], ref["x"][r])
    for r in range(nm):
        for i in range(ns):
            rows.add("xn[{}][{}]".format(r, i), m["xn"][:, r * ns + i], ref["xn"][r][i])
    for r in range(nm):
        for q in range(nm):
            rows.add("xx[{}][{}]".format(r, q), m["xx"][:, r * nm + q], ref["xx"][r][q])
    k = 0
    for s in (0, 1):
        for i in range(ns):
            for j in range(ns):
                rows.add("G1[{}][{}][{}]".format(s, i, j), m["g1"][:, k], ref["green1"][s][i][j])
                k += 1
    for k, entry in enumerate(ref["green2"]):
        rows.add("G2" + str(entry["idx"]), m["g2"][:, k], entry["value"])


def test_measure(ctx, case, expath, sigma, projection, nbin=64, nsample=20000):
    spec, ref = pc.load_reference(case, projection)
    wd = ctx.workdir("measure")
    pc.write_input(spec, wd, mode=1, nsample=nsample, nbin=nbin, warmup=500, seed=ctx.seed,
                   sigma=sigma, expath=expath, green2=[tuple(e["idx"]) for e in ref["green2"]],
                   **pc.PROJECTIONS.get(projection, {}))
    ctx.run_ok(wd)
    m = read_finite_measurement(wd, nbin)
    rows = Rows()
    add_measurement_rows(rows, m, ref, spec)
    label = case if projection is None else "{} with projection {}".format(case, projection)
    rows.judge("{} measurement, {} bins".format(label, nbin), ctx.zmax, show=("E", "x[0]", "x[1]"))


# ----------------------------------------------------------------------
# sr
# ----------------------------------------------------------------------
def read_sr_dump(path):
    e, o, ho, oo, npara = None, {}, {}, {}, 0
    with open(path) as f:
        for line in f:
            t = line.split()
            if t[0] == "STEP":
                if int(t[1]) != 0:
                    break
                npara = int(t[3])
            elif t[0] == "E":
                e = float(t[1])
            elif t[0] == "P":
                o[int(t[1])] = float(t[2])
                ho[int(t[1])] = float(t[3])
            elif t[0] == "OO":
                oo[(int(t[1]), int(t[2]))] = float(t[3])
    O = np.array([o[p] for p in range(npara)])
    HO = np.array([ho[p] for p in range(npara)])
    OO = np.zeros((npara, npara))
    for (p, q), v in oo.items():
        OO[p, q] = OO[q, p] = v
    return e, O, HO, OO


def reference_sr(spec, ref):
    """Exact SR quantities in the parameter order and scale of vmc.out."""
    lay = pc.parameter_layout(spec)
    nph = lay["ncoeff"] + lay["nalpha"] + lay["nbeta"]
    nf = lay["norbital"]
    # reference order: c, alpha, beta, F ; vmc.out: F, c, alpha, beta
    perm = list(range(nph, nph + nf)) + list(range(nph))
    scale = np.ones(nf + nph)
    scale[:nf] = max(abs(v) for row in spec["F"] for v in row) / pc.PAIR_AMPLITUDE_MAX
    O = np.array(ref["O"])[perm] * scale
    EO = np.array(ref["EO"])[perm] * scale
    OO = np.array(ref["OO"])[np.ix_(perm, perm)] * np.outer(scale, scale)
    grad = np.array(ref["grad"])[perm] * scale
    return O, EO, OO, grad


def parameter_labels(spec):
    ns, nm = spec["nsite"], len(spec["omega"])
    labels = ["F[{}][{}]".format(i, j) for i in range(ns) for j in range(ns)]
    labels += ["c[{}][{}]".format(k, n) for k in range(nm) for n in range(len(spec["c"][k]))]
    labels += ["alpha[{}][{}]".format(i, r) for i in range(ns) for r in range(nm)]
    labels += ["beta[{}]".format(r) for r in range(nm)]
    return labels


def test_sr(ctx, case, nstore, projection, nrun=64, nsample=20000):
    """With a projection only the phonon parameters are compared: they are
    untouched by the projection, whereas the pair amplitudes of the input are
    then combinations of those of the projected state."""
    spec, ref = pc.load_reference(case, projection)
    lay = pc.parameter_layout(spec)
    npara = lay["npara"]
    first = lay["norbital"] if projection else 0
    refO, refEO, refOO, refG = reference_sr(spec, ref)
    Es, Os, HOs, OOs, Gs = [], [], [], [], []
    for i in range(nrun):
        wd = ctx.workdir("run{:02d}".format(i))
        pc.write_input(spec, wd, mode=0, nsample=nsample, warmup=500, seed=ctx.seed + 7919 * i,
                       sr_steps=1, sr_smp=1, nstore=nstore,
                       opt_orbital=[1] * lay["norbital"], opt_coeff=[1] * lay["ncoeff"],
                       opt_alpha=[1] * lay["nalpha"], opt_beta=[1] * lay["nbeta"],
                       **pc.PROJECTIONS.get(projection, {}))
        ctx.run_ok(wd, extra_env={"MVMC_PHONON_SR_DUMP": "sr_dump.dat"})
        dump = os.path.join(wd, "sr_dump.dat")
        if not os.path.exists(dump):
            raise AssertionError("no SR dump; this test needs a Testing=ON build")
        e, O, HO, OO = read_sr_dump(dump)
        Es.append(e)
        Os.append(O)
        HOs.append(HO)
        OOs.append(OO)
        Gs.append(2.0 * (HO - e * O))
        if not ctx.keep:
            shutil.rmtree(wd, ignore_errors=True)
    Os, HOs, OOs, Gs = map(np.array, (Os, HOs, OOs, Gs))
    labels = parameter_labels(spec)
    rows = Rows()
    rows.add("E", Es, ref["E_total"])
    for p in range(first, npara):
        rows.add("<O> " + labels[p], Os[:, p], refO[p])
    for p in range(first, npara):
        rows.add("<HO> " + labels[p], HOs[:, p], refEO[p])
    for p in range(first, npara):
        rows.add("grad " + labels[p], Gs[:, p], refG[p])
    for p in range(first, npara):
        for q in range(p, npara):
            rows.add("<OO> {} {}".format(labels[p], labels[q]), OOs[:, p, q], refOO[p, q])
    label = case if projection is None else "{} with projection {}".format(case, projection)
    rows.judge("{} SR averages, NStore={}, {} runs".format(label, nstore, nrun), ctx.zmax)
    # the redundant directions of the parameters are exact zero modes of S
    S = OOs.mean(axis=0) - np.outer(Os.mean(axis=0), Os.mean(axis=0))
    Sref = refOO - np.outer(refO, refO)
    S, Sref = S[first:, first:], Sref[first:, first:]
    ev, evref = np.linalg.eigvalsh(S), np.linalg.eigvalsh(Sref)
    rank = int(np.sum(ev > 1e-3 * evref[-1]))
    rank_ref = int(np.sum(evref > 1e-6 * evref[-1]))
    print("  rank of S: {} (exact {}) of {}".format(rank, rank_ref, npara - first))
    if rank != rank_ref:
        raise AssertionError("the rank of the SR matrix differs from the exact one")


# ----------------------------------------------------------------------
# single
# ----------------------------------------------------------------------
def test_single(ctx):
    # OptFlag can fix every parameter, or the diagonal cut can remove the
    # only active column. Both cases must leave the parameters unchanged.
    frozen = pc.chain_spec(2, False, 0., 1., 0., 6)
    frozen.update(T=[[1.]], omega=[1.], c=[frozen["c"][0]], alpha=None, beta=[4.],
                  g=[[-1.75, -1.75]], s=[0.])
    for store in (0, 1):
        for active in (0, 1):
            wd = ctx.workdir("empty_sr_{}_{}".format(store, active))
            pc.write_input(frozen, wd, mode=0, nsample=4000, seed=361947, nstore=store,
                           sr_steps=2, sr_smp=1, opt_beta=[active])
            output = ctx.run_ok(wd)
            info = np.loadtxt(os.path.join(wd, "output", "zvo_SRinfo.dat"), ndmin=2)
            beta = np.loadtxt(os.path.join(wd, "output", "zqp_opt.dat")).reshape(-1)[-3]
            if (output.count("direct SR has no active parameters") != 1 or
                    info.shape != (2, 8) or not np.all(info[:, [1, 3, 6, 7]] == [0, active, 0, -1])
                    or beta != 4.):
                raise AssertionError("unexpected empty SR update: {}, beta={}".format(info, beta))

    spec, ref = pc.load_reference("case2a")
    lay = pc.parameter_layout(spec)
    _, _, _, grad = reference_sr(spec, ref)
    nf, nc, na = lay["norbital"], lay["ncoeff"], lay["nalpha"]
    targets = [("last electron parameter", nf - 1), ("first phonon parameter", nf),
               ("an electron-phonon factor", nf + nc + 1),
               ("last phonon parameter", lay["npara"] - 1)]
    for name, p in targets:
        def flags(start, count):
            return [1 if start + i == p else 0 for i in range(count)]
        wd = ctx.workdir("p{:02d}".format(p))
        pc.write_input(spec, wd, mode=0, nsample=20000, warmup=500, seed=ctx.seed + p,
                       sr_steps=5, sr_smp=1, opt_orbital=flags(0, nf), opt_coeff=flags(nf, nc),
                       opt_alpha=flags(nf + nc, na), opt_beta=flags(nf + nc + na, lay["nbeta"]))
        ctx.run_ok(wd)
        var = np.loadtxt(os.path.join(wd, "output", "zvo_var_001.dat"))
        require_finite("parameters while optimizing index {}".format(p), var)
        para = var[:, 6::3]  # real parts used in each step
        moved = [q for q in range(para.shape[1]) if not np.all(para[:, q] == para[0, q])]
        delta = para[-1, p] - para[0, p]
        ok = moved == [p] and delta != 0.0 and np.sign(delta) == -np.sign(grad[p])
        print("  {:28s} index {:2d}: moved {}, change {:+.5f}, exact gradient {:+.5f}  {}".format(
            name, p, moved, delta, grad[p], "ok" if ok else "MISMATCH"))
        if not ok:
            raise AssertionError("optimizing parameter {} alone went wrong".format(p))


# ----------------------------------------------------------------------
# optimize
# ----------------------------------------------------------------------
# name: (nsite, periodic, U, omega, g, nmax, minimum of the trial function, exact ground state)
# g = -sqrt(2) g_p for H = ... - g_p (b^dag + b) n + omega b^dag b.
# The minimum of the trial function was found by minimizing the exact energy
# of the same trial function; the ground state energies are from exact
# diagonalization with a converged phonon cutoff.
OPTIMIZE_CASES = {
    "n2_nmax1": (2, False, 0.0, 1.0, -0.5 * SQRT2, 1, -2.5894598510, -2.5934625410),
    "n2_U2_nmax2": (2, False, 2.0, 1.0, -0.5 * SQRT2, 2, -1.7708114836, -1.7712542554),
    "n4_w2_nmax3": (4, True, 0.0, 2.0, -2.0, 3, -5.8323133916, -5.8606830776),
    "n4_w05_nmax3": (4, True, 0.0, 0.5, -0.5 * SQRT2, 3, -4.6413827823, -4.6460431713),
}


def test_optimize(ctx, case, sr_smp, sr_steps=600, sr_sample=4000, nbin=64, nsample=20000,
                  tolerance=0.005):
    ns, periodic, U, omega, g, nmax, e_min, e_ed = OPTIMIZE_CASES[case]
    spec = pc.chain_spec(ns, periodic, U, omega, g, nmax, alpha0=-0.2)
    lay = pc.parameter_layout(spec)
    # c_{k0} stays 1 (the scale of each mode is redundant); the rest is optimized
    opt_coeff = [0 if n == 0 else 1 for _ in range(ns) for n in range(nmax + 1)]
    wd_opt = ctx.workdir("optimize")
    pc.write_input(spec, wd_opt, mode=0, nsample=sr_sample, warmup=200, seed=ctx.seed,
                   sr_steps=sr_steps, sr_smp=sr_smp, opt_orbital=[1] * lay["norbital"],
                   opt_coeff=opt_coeff, opt_alpha=[1] * lay["nalpha"], opt_beta=[1] * lay["nbeta"])
    ctx.run_ok(wd_opt)
    traj = np.loadtxt(os.path.join(wd_opt, "output", "zvo_out_001.dat"))
    wd = ctx.workdir("measure")
    pc.write_input(spec, wd, mode=1, nsample=nsample, nbin=nbin, warmup=500, seed=ctx.seed + 1)
    shutil.copyfile(os.path.join(wd_opt, "output", "zqp_opt.dat"), os.path.join(wd, "initial.def"))
    ctx.run_ok(wd)
    m = read_finite_measurement(wd, nbin)
    e, se = pc.mean_se(m["E"])
    x, _ = pc.mean_se(m["x"])
    require_finite("optimization trajectory", traj)
    require_finite("energy after the optimization", [e, se])
    require_finite("displacement after the optimization", x)
    print("  {} (NSROptItrSmp={}): E(first step) = {:.5f}".format(case, sr_smp, traj[0, 0]))
    print("    measured after the optimization: E = {:.6f} +- {:.6f}".format(e, se))
    print("    minimum of the trial function = {:.6f}, exact ground state = {:.6f}".format(e_min, e_ed))
    print("    E - E_exact = {:+.6f} ({:+.1f} SE), E - E_minimum = {:+.6f} ({:+.1f} SE)".format(
        e - e_ed, (e - e_ed) / se, e - e_min, (e - e_min) / se))
    print("    <x_r> =", np.array2string(x, precision=4))
    if e < e_ed - ctx.zmax * se:
        raise AssertionError("the energy is below the exact ground state")
    if e > e_min + tolerance:
        raise AssertionError("the optimization did not reach the minimum of the trial function")
    # force balance at the optimum: <x_i> = -g <n_i> / omega
    density = 2.0 / ns
    if np.abs(x + g * density / omega).max() > 0.03:
        raise AssertionError("<x> violates the force balance at the optimum")


# ----------------------------------------------------------------------
# omp
# ----------------------------------------------------------------------
def test_omp(ctx):
    """The sampler does not depend on the number of threads, so both runs
    visit the same samples; only the order of floating-point sums differs."""
    spec2, ref2 = pc.load_reference("case2a")
    spec4 = pc.chain_spec(4, True, 1.0, 0.8, -0.9, 2, alpha0=-0.3)
    spec4["F"] = [[1.0 + 0.1 * ((3 * i + j) % 4) for j in range(4)] for i in range(4)]
    spec4["c"] = [[1.0, 0.2, -0.1] for _ in range(4)]
    g2_4 = [(i, j, s, k, l, t) for (i, j, k, l) in ((0, 1, 2, 3), (1, 0, 3, 2), (0, 0, 1, 2), (2, 3, 3, 2))
            for s in (0, 1) for t in (0, 1)]
    cases = [("two_sites", spec2, [tuple(e["idx"]) for e in ref2["green2"]], {}),
             ("ring4", spec4, g2_4, {}),
             ("two_sites_projected", spec2, [tuple(e["idx"]) for e in ref2["green2"]],
              pc.PROJECTIONS["both"])]
    nbin = 3
    for name, spec, green2, extra in cases:
        results = {}
        for threads in (1, 4):
            wd = ctx.workdir("{}_omp{}".format(name, threads))
            pc.write_input(spec, wd, mode=1, nsample=3000, nbin=nbin, warmup=100, seed=ctx.seed,
                           green2=green2, **extra)
            ctx.run_ok(wd, extra_env={"OMP_NUM_THREADS": str(threads)})
            results[threads] = read_finite_measurement(wd, nbin)
        worst = max(np.abs(results[1][key] - results[4][key]).max() for key in results[1])
        print("  {:20s} measurement: max difference between 1 and 4 threads = {:.1e}".format(name, worst))
        if not worst < 1e-10:
            raise AssertionError("{}: results depend on the number of threads".format(name))
    # optimization: SR steps amplify rounding differences slowly; 20 steps stay close
    lay = pc.parameter_layout(spec2)
    traj = {}
    for threads in (1, 4):
        wd = ctx.workdir("optimize_omp{}".format(threads))
        pc.write_input(spec2, wd, mode=0, nsample=3000, warmup=100, seed=ctx.seed, sr_steps=20,
                       sr_smp=1, opt_orbital=[1] * lay["norbital"], opt_coeff=[1] * lay["ncoeff"],
                       opt_alpha=[1] * lay["nalpha"], opt_beta=[1] * lay["nbeta"])
        ctx.run_ok(wd, extra_env={"OMP_NUM_THREADS": str(threads)})
        traj[threads] = np.loadtxt(os.path.join(wd, "output", "zvo_var_001.dat"))
        require_finite("parameters with {} threads".format(threads), traj[threads])
    worst = np.abs(traj[1] - traj[4]).max()
    print("  {:20s} 20 SR steps: max difference of energies and parameters = {:.1e}".format(
        "two_sites", worst))
    if not worst < 1e-6:
        raise AssertionError("the optimization depends on the number of threads")


# ----------------------------------------------------------------------
# width
# ----------------------------------------------------------------------
def test_width(ctx, nbin=64, nsample=4000):
    """One mode with x = q, shifted by s = 1, in a Gaussian centred at B through
    the auxiliary factor beta = B. The trial state is not an eigenstate:
      |Psi|^2 ~ exp(-(q - B)^2),  <q> = B,  <q^2> = B^2 + 1/2,
      E_loc = -2 - B^2/2 + (B - 1) q,  <E> = -2 + B^2/2 - B
    (the electrons contribute -2). With B = 12 the centre lies beyond what a
    proposal of width 0.8 or 1.5 around the origin can reach, so this fails
    unless the proposal follows the centre of the Gaussian."""
    B = 12.0
    spec = pc.chain_spec(2, False, 0.0, 1.0, 0.0, 1)
    spec.update(omega=[1.0], T=[[1.0]], g=[[0.0, 0.0]], s=[1.0], c=[[1.0, 0.0]],
                alpha=None, beta=[B])
    e_ref = -2.0 + 0.5 * B * B - B
    for sigma in (0.8, 1.5, 4.0):
        wd = ctx.workdir("sigma{}".format(sigma))
        pc.write_input(spec, wd, mode=1, nsample=nsample, nbin=nbin, warmup=300,
                       seed=ctx.seed, sigma=sigma)
        ctx.run_ok(wd)
        m = read_finite_measurement(wd, nbin)
        acceptance = np.mean([row[0] for row in pc.read_phonon_counters(wd)])
        rows = Rows()
        rows.add("E", m["E"], e_ref)
        rows.add("x", m["x"][:, 0], B)
        rows.add("xx", m["xx"][:, 0], B * B + 0.5)
        rows.add("xn0", m["xn"][:, 0], B)
        rows.add("xn1", m["xn"][:, 1], B)
        rows.judge("width {} (acceptance {:.2f})".format(sigma, acceptance), ctx.zmax,
                   show=("E", "x", "xx"))
        if not acceptance > 0.05:
            raise AssertionError("the phonon acceptance is too low for width {}".format(sigma))
    # the Gaussian has width 1/sqrt(2); proposals of width 0.1 reach only 0.67
    wd = ctx.workdir("sigma0.1")
    pc.write_input(spec, wd, mode=1, nsample=100, nbin=1, warmup=10, seed=ctx.seed, sigma=0.1)
    code, output = ctx.run(wd, timeout=60)
    if code in (0, None) or "is too small" not in output:
        raise AssertionError("a proposal width of 0.1 was not rejected:\n" + output[-800:])
    print("  width 0.1: rejected at input")
    # without the keyword the width is 1.5: the same samples as with "DPhononSigma 1.5"
    runs = {}
    for name, mutate in (("explicit", None),
                         ("default", sub("modpara.def", r"^DPhononSigma\s+\S+\n", ""))):
        wd = ctx.workdir("keyword_" + name)
        pc.write_input(spec, wd, mode=1, nsample=500, nbin=2, warmup=50, seed=ctx.seed, sigma=1.5)
        if mutate is not None:
            mutate(wd)
        ctx.run_ok(wd)
        runs[name] = (read_finite_measurement(wd, 2), pc.read_phonon_counters(wd))
    same = (runs["explicit"][1] == runs["default"][1] and
            all(np.array_equal(runs["explicit"][0][key], runs["default"][0][key])
                for key in runs["explicit"][0]))
    if not same:
        raise AssertionError("omitting DPhononSigma does not give the width 1.5")
    print("  no DPhononSigma keyword: identical to DPhononSigma 1.5")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("binary")
    parser.add_argument("test", choices=("exact", "input", "measure", "sr", "single", "optimize",
                                         "omp", "width"))
    parser.add_argument("--mpi", action="store_true")
    parser.add_argument("--ranks", type=int, default=2)
    parser.add_argument("--case", default=None)
    parser.add_argument("--seed", type=int, default=20261212)
    parser.add_argument("--zmax", type=float, default=5.0)
    parser.add_argument("--nstore", type=int, default=1)
    parser.add_argument("--expath", type=int, default=0)
    parser.add_argument("--sigma", type=float, default=1.5)
    parser.add_argument("--srsmp", type=int, default=100)
    parser.add_argument("--projection", choices=sorted(pc.PROJECTIONS), default=None,
                        help="quantum-number projection of the pair state (case2a only)")
    parser.add_argument("--keep", action="store_true", help="keep the working directory")
    args = parser.parse_args()

    ctx = Context(args)
    print("runtest_phonon {}{}".format(
        args.test, " with {} MPI ranks".format(ctx.ranks) if ctx.mpi else ""))
    try:
        if args.test == "exact":
            test_exact(ctx)
        elif args.test == "input":
            test_input(ctx)
        elif args.test == "measure":
            test_measure(ctx, args.case or "case2a", args.expath, args.sigma, args.projection)
        elif args.test == "sr":
            test_sr(ctx, args.case or "case2a", args.nstore, args.projection)
        elif args.test == "single":
            test_single(ctx)
        elif args.test == "optimize":
            test_optimize(ctx, args.case or "n2_nmax1", args.srsmp)
        elif args.test == "omp":
            test_omp(ctx)
        elif args.test == "width":
            test_width(ctx)
    except AssertionError as error:
        print("FAILED: {}".format(error))
        print("working directory kept: {}".format(ctx.root))
        return 1
    ctx.finish()
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
