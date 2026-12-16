"""Tests of Holstein and SSH electron-phonon couplings with vmc.out.

  exact     eigenstates: the energy of every bin is exact and has no variance
  input     unsupported settings and malformed files are rejected with a message
  ssh       displacement-dependent hopping, spin, Hermitian pairs and SR
  anharmonic quadratic and quartic displacement potentials, energy and SR
  histogram displacement probabilities, tails, MPI and optimization compatibility
  measure   measurement at fixed parameters against exact expectation values
  sr        SR averages <O>, <HO>, <OO> and the energy gradient against exact values
  single    optimizing one parameter moves that entry of the parameters only
  optimize  SR optimization, then a measurement started from the written file
  omp       the same samples evaluated with 1 and 4 OpenMP threads agree
  width     a strongly displaced oscillator is sampled correctly for several
            proposal widths, and a width that cannot reach it is rejected
  inpara    InPhononCoeff and InElePhProj place the initial values like the
            full parameter file, and read the block files of an optimization
  warning   a nearly frozen sampling and an SR update that loses more than
            half of its parameters to DSROptRedCut are reported, others are not
  sample    the input in samples/ElectronPhonon/HolsteinChain is the one that
            phonon_case writes for that case, and a shortened run of it works

The exact values of "measure" and "sr" come from an independent evaluation of
the same wave function (phonon_reference/). The statistical tests use many
bins or independent runs and accept deviations below --zmax standard errors.
"sr" needs a Testing=ON build (MVMC_PHONON_SR_DUMP).
"""
import argparse
import math
import os
import re
import shlex
import shutil
import struct
import subprocess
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
        # ranks that share one Markov chain (NSplitSize), and the number of chains
        self.nsplit = args.nsplit if args.mpi else 1
        if self.ranks % self.nsplit != 0:
            raise ValueError("--ranks must be a multiple of --nsplit")
        self.chains = self.ranks // self.nsplit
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
def check_exact(ctx, name, spec, energy, x_ref=None, in_files=False, bonds=None):
    """in_files: give the parameters by In* files (rows in decreasing order of
    the index) instead of the full parameter file."""
    nsample, nbin, warmup, interval = 400, 3, 40, 1
    nm = len(spec["omega"])
    wd = ctx.workdir(name)
    pc.write_input(spec, wd, mode=1, nsample=nsample, nbin=nbin, warmup=warmup,
                   interval=interval, seed=ctx.seed, nsplit=ctx.nsplit, bonds=bonds)
    if in_files:
        os.remove(os.path.join(wd, "initial.def"))
        pc.write_in_files(spec, wd, reverse=True)
    ctx.run_ok(wd, initial=None if in_files else "initial.def")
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
    expected = [ctx.chains * interval * nm * (warmup + nsample)] + \
               [ctx.chains * interval * nm * (nsample + 1)] * (nbin - 1)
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
    from phonon_ssh import exact_bonds
    for name, spec, rows, energy in exact_bonds():
        check_exact(ctx, name, spec, energy, bonds=rows)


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


def add_keyword(keyword, filename):
    def mutate(wd):
        with open(os.path.join(wd, "namelist.def"), "a") as f:
            f.write("{:>16}  {}\n".format(keyword, filename))
    return mutate


def text_file(keyword, filename, text):
    """A file with the given content, listed under the keyword."""
    def mutate(wd):
        with open(os.path.join(wd, filename), "w") as f:
            f.write(text)
        add_keyword(keyword, filename)(wd)
    return mutate


def in_file(keyword, rows, count=None):
    """An In* file with the given data rows; count is the number in the header
    (default: the number of rows)."""
    filename, label = pc.IN_FILES[keyword]

    def mutate(wd):
        pc._write(os.path.join(wd, filename), label, len(rows) if count is None else count,
                  [(row,) for row in rows])
        add_keyword(keyword, filename)(wd)
    return mutate


def keep_fields(filename, count):
    """Keep the first count whitespace-separated fields of a one-record file."""
    def mutate(wd):
        path = os.path.join(wd, filename)
        with open(path) as f:
            fields = f.read().split()
        with open(path, "w") as f:
            f.write(" ".join(fields[:count]) + "\n")
    return mutate


def remove_file(filename):
    return lambda wd: os.remove(os.path.join(wd, filename))


FIVE_LINES = "====\n{} {}\n====\n====\n====\n"
# valid rows for case2b: 2 modes with 2 coefficients each, 4 alpha and 2 beta
COEFF_ROWS = ["0 1.0 0.0", "1 0.2 0.0", "2 1.0 0.0", "3 -0.1 0.0"]
PROJ_ROWS = ["{} {} 0.0".format(i, 0.05 * (i + 1)) for i in range(6)]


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
    # SR-CG and the split of the projection are each supported, their
    # combination is refused by the solver with or without phonons
    ("sr_cg_split", both(sub("modpara.def", r"NSRCG\s+0", "NSRCG 1"),
                         sub("modpara.def", r"NSplitSize\s+1", "NSplitSize 2")),
     "NSplitSize > 1 cannot be combined with NSRCG"),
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
    ("anomalous_g", text_file("AnomalousG", "anomalousg.def",
                              "====\nNAnomalousG 1\n====\n====\n====\n0 0 1 1\n"),
     "AnomalousTerm/AnomalousG requires NGrandCanonical=1"),
    ("anomalous_term", text_file("AnomalousTerm", "anomalousterm.def",
                                 "====\nNAnomalousTerm 1\n====\n====\n====\n0 0 1 1 0.5 0.0\n"),
     "AnomalousTerm/AnomalousG requires NGrandCanonical=1"),
    # with complex parameters the grand-canonical input reaches the phonon check
    ("grand_canonical_complex", both(sub("modpara.def", r"NLanczosMode   0",
                                         "NLanczosMode   0\nNGrandCanonical 1"),
                                     sub("orbitalidx.def", r"ComplexType 0", "ComplexType 1")),
     UNSUPPORTED + " NGrandCanonical"),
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
    # the full parameter file of the same model without phonons (4 orbital parameters)
    ("initial_electron_only", keep_fields("initial.def", 6 + 3 * 4), "incomplete restart record"),
    ("initial_extra", sub("initial.def", r"\n\Z", " 0.0 0.0 0.0\n"),
     "extra fields after a complete restart record"),
    ("initial_nan", sub("initial.def", r"\S+ 0\.0 0\.0\n\Z", "nan 0.0 0.0\n"),
     "nonfinite value"),
    ("initial_no_file", remove_file("initial.def"), "No such file or directory"),
    # InPhononCoeff: missing, cut short, wrong count
    ("in_coeff_no_file", add_keyword("InPhononCoeff", "missing.def"), "Broken file or Not exist"),
    ("in_coeff_empty_file", text_file("InPhononCoeff", "inphononcoeff.def", ""),
     "Broken file or Not exist"),
    ("in_coeff_short_header", text_file("InPhononCoeff", "inphononcoeff.def",
                                        "====\nNPhononCoeff 4\n"), "Broken file or Not exist"),
    ("in_coeff_truncated", in_file("InPhononCoeff", COEFF_ROWS[:3], count=4),
     "the file ended before this row"),
    ("in_coeff_cut_row", in_file("InPhononCoeff", COEFF_ROWS[:3] + ["3 -0.1"]),
     "expected 1 integer and 2 real"),
    ("in_coeff_count_small", in_file("InPhononCoeff", COEFF_ROWS[:3]),
     "InPhononCoeff must list all 4 coefficients"),
    ("in_coeff_count_large", in_file("InPhononCoeff", COEFF_ROWS + ["4 0.0 0.0"]),
     "InPhononCoeff must list all 4 coefficients"),
    ("in_coeff_count_negative", in_file("InPhononCoeff", COEFF_ROWS, count=-4),
     "the count of InPhononCoeff must not be negative"),
    ("in_coeff_extra_row", in_file("InPhononCoeff", COEFF_ROWS + ["0 1.0 0.0"], count=4),
     "rows after the last expected one"),
    # InPhononCoeff: rows
    ("in_coeff_index_range", in_file("InPhononCoeff", COEFF_ROWS[:3] + ["4 -0.1 0.0"]),
     "the parameter index is out of range"),
    ("in_coeff_index_negative", in_file("InPhononCoeff", COEFF_ROWS[:3] + ["-1 -0.1 0.0"]),
     "the parameter index is out of range"),
    ("in_coeff_index_twice", in_file("InPhononCoeff", COEFF_ROWS[:3] + ["2 -0.1 0.0"]),
     "the parameter index is given twice"),
    ("in_coeff_index_fraction", in_file("InPhononCoeff", COEFF_ROWS[:3] + ["3.0 -0.1 0.0"]),
     "expected 1 integer and 2 real"),
    ("in_coeff_imaginary", in_file("InPhononCoeff", COEFF_ROWS[:3] + ["3 -0.1 0.5"]),
     "the imaginary part must be zero"),
    ("in_coeff_nan", in_file("InPhononCoeff", COEFF_ROWS[:3] + ["3 nan 0.0"]),
     "expected 1 integer and 2 real"),
    ("in_coeff_inf", in_file("InPhononCoeff", COEFF_ROWS[:3] + ["3 -inf 0.0"]),
     "expected 1 integer and 2 real"),
    ("in_coeff_overflow", in_file("InPhononCoeff", COEFF_ROWS[:3] + ["3 1e999 0.0"]),
     "expected 1 integer and 2 real"),
    ("in_coeff_text", in_file("InPhononCoeff", COEFF_ROWS[:3] + ["3 abc 0.0"]),
     "expected 1 integer and 2 real"),
    ("in_coeff_extra_column", in_file("InPhononCoeff", COEFF_ROWS[:3] + ["3 -0.1 0.0 0.0"]),
     "expected 1 integer and 2 real"),
    ("in_coeff_long_line", in_file("InPhononCoeff", COEFF_ROWS[:3] + ["3 -0.1 0.0" + " " * 600]),
     "the line is too long"),
    ("in_coeff_zero_mode", in_file("InPhononCoeff", COEFF_ROWS[:2] + ["2 0.0 0.0", "3 0.0 0.0"]),
     "all Hermite coefficients of mode 1 are zero"),
    ("in_coeff_without_phonons", both(drop_keyword("PhononOmega"),
                                      in_file("InPhononCoeff", COEFF_ROWS)),
     "InPhononCoeff is given without PhononOmega"),
    # InElePhProj
    ("in_proj_no_file", add_keyword("InElePhProj", "missing.def"), "Broken file or Not exist"),
    ("in_proj_count", in_file("InElePhProj", PROJ_ROWS[:4]),
     "InElePhProj must list all 6 parameters"),
    ("in_proj_without_proj", both(drop_keyword("ElePhProj"), drop_keyword("ElePhProjAux"),
                                  in_file("InElePhProj", PROJ_ROWS)),
     "neither ElePhProj nor ElePhProjAux"),
    ("in_proj_truncated", in_file("InElePhProj", PROJ_ROWS[:5], count=6),
     "the file ended before this row"),
    ("in_proj_index_twice", in_file("InElePhProj", PROJ_ROWS[:5] + ["0 0.3 0.0"]),
     "the parameter index is given twice"),
    ("in_proj_imaginary", in_file("InElePhProj", PROJ_ROWS[:5] + ["5 0.3 1e-300"]),
     "the imaginary part must be zero"),
    ("in_proj_nan", in_file("InElePhProj", PROJ_ROWS[:5] + ["5 nan 0.0"]),
     "expected 1 integer and 2 real"),
    # further settings outside the supported range; nbody_interall, update_weight,
    # ls_interall and lanczos_guide are stopped by checks that exist without phonons
    ("twist", both(text_file("Lattice", "lattice.def",
                             "----\nNLattice 2 1 1 1\n----\ni_x_y_z_orb\n----\n"
                             "0 0 0 0 0\n1 1 0 0 0\n"),
                   text_file("Twist", "twist.def",
                             "----\nNTwist 1\n----\nidx_site_s_x_y_z\n----\n"
                             "0 0 0 0.5 0.0 0.0\n0 1 0 0.5 0.0 0.0\n")),
     UNSUPPORTED + " Twist"),
    ("nbody_interall", text_file("NBodyInterAll", "nbodyinterall.def",
                                 FIVE_LINES.format("NNBodyInterAll", 1) + "1 0 0 0 0 0.5 0.0\n"),
     "NBodyInterAll requires complex variational parameters"),
    ("nbody_g", text_file("NBodyG", "nbodyg.def",
                          FIVE_LINES.format("NNBodyG", 1) + "1 0 0 0 0\n"),
     UNSUPPORTED + " NBodyG"),
    ("update_weight", text_file("InUpdateWeight", "updateweight.def",
                                FIVE_LINES.format("NUpdateWeight", 3) +
                                "Exchange 1.0\nLocalSpinFlip 1.0\nPairSpinFlip 1.0\n"),
     "InUpdateWeight currently requires NExUpdatePath=2"),
    ("ls_interall", add_file("LsInterAll", "lsinterall.def", "NLsInterAll", 1,
                             [(0, 0, 0, 0, 1, 1, 1, 1, 0.5, 0.0)]), "LsTrans/LsInterAll requires"),
    ("lanczos_guide", sub("modpara.def", r"NLanczosMode   0",
                          "NLanczosMode   0\nDLanczosGuideEps 0.1"), "DLanczosGuideEps > 0 requires"),
    ("cal_mode_2", sub("modpara.def", r"NVMCCalMode\s+1", "NVMCCalMode 2"),
     UNSUPPORTED + " NVMCCalMode"),
    ("interval_overflow", sub("modpara.def", r"NVMCInterval\s+\d+", "NVMCInterval 2000000000"),
     "NVMCInterval times the number of modes overflows"),
    ("complex_trans", sub("trans.def", r"^(0 0 1 0 \S+) \S+", r"\1 0.5"),
     "has an imaginary coefficient"),
    ("omega_count_huge", sub("phononomega.def", r"NPhononMode 2", "NPhononMode 40000"),
     "the number of phonon modes"),
    ("omega_missing_column", sub("phononomega.def", r"^0 \S+", "0"),
     "expected 1 integer and 1 real"),
    ("keyword_proj2", add_keyword("ElePhProj2", "elephproj.def"), "Wrong keywords 'ElePhProj2'"),
]


def test_input(ctx):
    spec, _ = pc.load_reference("case2b")
    wd = ctx.workdir("baseline")
    pc.write_input(spec, wd, mode=1, nsample=100, nbin=1, warmup=10, seed=ctx.seed)
    ctx.run_ok(wd, timeout=120)
    # the In* rows that the cases below modify are accepted as they are
    wd = ctx.workdir("baseline_in")
    pc.write_input(spec, wd, mode=1, nsample=100, nbin=1, warmup=10, seed=ctx.seed)
    both(in_file("InPhononCoeff", COEFF_ROWS), in_file("InElePhProj", PROJ_ROWS))(wd)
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


def green2ex_entries(ns):
    """Pairs of one-body Green functions for TwoBodyGEx: all of them on two
    sites, every 11th of the 1024 on four sites. Returns (i, j, s, k, l, t)
    and the indices (a, b) into the reference <G_a G_b>."""
    def decode(a):
        return a // (ns * ns), (a // ns) % ns, a % ns   # spin, creation, annihilation
    pairs = [(a, b) for a in range(2 * ns * ns) for b in range(2 * ns * ns)]
    if ns > 2:
        pairs = pairs[::11]
    entries = []
    for a, b in pairs:
        s, i, j = decode(a)
        t, l, k = decode(b)
        entries.append((i, j, s, k, l, t))
    return entries, pairs


def test_measure(ctx, case, expath, sigma, projection, nbin=64, nsample=20000):
    spec, ref = pc.load_reference(case, projection)
    product = pc.load_green1_product(case, projection)
    entries, pairs = green2ex_entries(spec["nsite"])
    wd = ctx.workdir("measure")
    pc.write_input(spec, wd, mode=1, nsample=nsample, nbin=nbin, warmup=500, seed=ctx.seed,
                   sigma=sigma, expath=expath, green2=[tuple(e["idx"]) for e in ref["green2"]],
                   green2ex=entries, nsplit=ctx.nsplit, **pc.PROJECTIONS.get(projection, {}))
    ctx.run_ok(wd)
    m = read_finite_measurement(wd, nbin)
    rows = Rows()
    add_measurement_rows(rows, m, ref, spec)
    if np.abs(m["g2ex_imag"]).max() != 0.0:
        raise AssertionError("TwoBodyGEx has an imaginary part in a real calculation")
    for n, (a, b) in enumerate(pairs):
        rows.add("G2ex{}".format(entries[n]), m["g2ex"][:, n], product[a, b])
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
    nf, npj = lay["norbital"], lay["nproj"]
    # reference order: c, alpha, beta, F, Gutzwiller, Jastrow ;
    # vmc.out: Gutzwiller, Jastrow, F, c, alpha, beta
    perm = (list(range(nph + nf, nph + nf + npj)) + list(range(nph, nph + nf)) +
            list(range(nph)))
    scale = np.ones(npj + nf + nph)
    scale[npj:npj + nf] = max(abs(v) for row in spec["F"] for v in row) / pc.PAIR_AMPLITUDE_MAX
    O = np.array(ref["O"])[perm] * scale
    EO = np.array(ref["EO"])[perm] * scale
    OO = np.array(ref["OO"])[np.ix_(perm, perm)] * np.outer(scale, scale)
    grad = np.array(ref["grad"])[perm] * scale
    return O, EO, OO, grad


def parameter_labels(spec):
    ns, nm = spec["nsite"], len(spec["omega"])
    lay = pc.parameter_layout(spec)
    labels = ["gutzwiller[{}]".format(a) for a in range(lay["ngutz"])]
    labels += ["jastrow[{}]".format(a) for a in range(lay["njast"])]
    labels += ["F[{}][{}]".format(i, j) for i in range(ns) for j in range(ns)]
    labels += ["c[{}][{}]".format(k, n) for k in range(nm) for n in range(len(spec["c"][k]))]
    labels += ["alpha[{}][{}]".format(i, r) for i in range(ns) for r in range(nm)]
    labels += ["beta[{}]".format(r) for r in range(nm)]
    return labels


def test_sr(ctx, case, nstore, projection, expath=0, nrun=64, nsample=20000):
    """With a projection only the phonon parameters are compared: they are
    untouched by the projection, whereas the pair amplitudes of the input are
    then combinations of those of the projected state."""
    spec, ref = pc.load_reference(case, projection)
    lay = pc.parameter_layout(spec)
    npara = lay["npara"]
    first = lay["nproj"] + lay["norbital"] if projection else 0
    refO, refEO, refOO, refG = reference_sr(spec, ref)
    Es, Os, HOs, OOs, Gs = [], [], [], [], []
    for i in range(nrun):
        wd = ctx.workdir("run{:02d}".format(i))
        pc.write_input(spec, wd, mode=0, nsample=nsample, warmup=500, seed=ctx.seed + 7919 * i,
                       sr_steps=1, sr_smp=1, nstore=nstore, expath=expath,
                       nsplit=ctx.nsplit, opt_proj=[1] * lay["nproj"],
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
    # The redundant directions of the parameters are exact zero modes of S.
    # They are linear relations between the O of every single sample, so the
    # measured eigenvalues vanish to rounding as well and one small threshold
    # serves both spectra. (The smallest nonzero eigenvalue of case4e is
    # 8e-5 of the largest.)
    S = OOs.mean(axis=0) - np.outer(Os.mean(axis=0), Os.mean(axis=0))
    Sref = refOO - np.outer(refO, refO)
    S, Sref = S[first:, first:], Sref[first:, first:]
    ev, evref = np.linalg.eigvalsh(S), np.linalg.eigvalsh(Sref)
    rank = int(np.sum(ev > 1e-8 * evref[-1]))
    rank_ref = int(np.sum(evref > 1e-8 * evref[-1]))
    print("  rank of S: {} (exact {}) of {}; smallest nonzero eigenvalue / largest: "
          "{:.1e} (exact {:.1e})".format(rank, rank_ref, npara - first,
                                         ev[len(ev) - rank] / evref[-1] if rank else 0.0,
                                         evref[len(evref) - rank_ref] / evref[-1]))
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


def test_optimize(ctx, case, sr_smp, nsrcg=0, sr_steps=600, sr_sample=4000, nbin=64,
                  nsample=20000, tolerance=0.005):
    ns, periodic, U, omega, g, nmax, e_min, e_ed = OPTIMIZE_CASES[case]
    spec = pc.chain_spec(ns, periodic, U, omega, g, nmax, alpha0=-0.2)
    lay = pc.parameter_layout(spec)
    # c_{k0} stays 1 (the scale of each mode is redundant); the rest is optimized
    opt_coeff = [0 if n == 0 else 1 for _ in range(ns) for n in range(nmax + 1)]
    wd_opt = ctx.workdir("optimize")
    pc.write_input(spec, wd_opt, mode=0, nsample=sr_sample, warmup=200, seed=ctx.seed,
                   sr_steps=sr_steps, sr_smp=sr_smp, nsrcg=nsrcg,
                   opt_orbital=[1] * lay["norbital"],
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
    print("  {} (NSROptItrSmp={}, NSRCG={}): E(first step) = {:.5f}".format(
        case, sr_smp, nsrcg, traj[0, 0]))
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
# io
# ----------------------------------------------------------------------
def same_bytes(label, path_a, path_b):
    for path in (path_a, path_b):
        if not os.path.exists(path):
            raise AssertionError("{}: {} is missing".format(label, path))
    with open(path_a, "rb") as fa, open(path_b, "rb") as fb:
        if fa.read() != fb.read():
            raise AssertionError("{}: {} and {} differ".format(label, path_a, path_b))


def test_io(ctx):
    """The binary parameter output (-b) and a custom output directory with
    custom file heads hold the same numbers as the default text output of a
    run with the same seed."""
    spec, _ = pc.load_reference("case2a")
    lay = pc.parameter_layout(spec)
    steps, smp, nbin = 6, 3, 2
    opt_coeff = [0 if n == 0 else 1 for ck in spec["c"] for n in range(len(ck))]

    def optimize(name, options=(), **kwargs):
        wd = ctx.workdir(name)
        pc.write_input(spec, wd, mode=0, nsample=2000, warmup=100, seed=ctx.seed,
                       sr_steps=steps, sr_smp=smp, opt_orbital=[1] * lay["norbital"],
                       opt_coeff=opt_coeff, opt_alpha=[1] * lay["nalpha"],
                       opt_beta=[1] * lay["nbeta"], anharmonic=[(1, -0.1, 0.02)],
                       bonds=[(0, 1, 1, 0, -0.1)], **kwargs)
        ctx.run_ok(wd, options=options)
        return wd

    def measure(name, initial, **kwargs):
        wd = ctx.workdir(name)
        pc.write_input(spec, wd, mode=1, nsample=1000, nbin=nbin, warmup=100,
                       seed=ctx.seed + 1, anharmonic=[(1, -0.1, 0.02)],
                       bonds=[(0, 1, 1, 0, -0.1)], **kwargs)
        ctx.run_ok(wd, initial=initial)
        return wd

    # reference: text output in the default place
    wd_text = optimize("text")
    out_text = os.path.join(wd_text, "output")
    var = np.loadtxt(os.path.join(out_text, "zvo_var_001.dat"))
    require_finite("parameters of the text output", var)
    para_text = var[:, 6::3] + 1j * var[:, 7::3]
    if para_text.shape != (steps, lay["npara"]):
        raise AssertionError("zvo_var has shape {}".format(para_text.shape))

    # -b: two int (NPara, steps), then NPara complex numbers per step
    wd_bin = optimize("binary", options=("-b",))
    with open(os.path.join(wd_bin, "output", "zvo_varbin_001.dat"), "rb") as f:
        raw = f.read()
    npara, nstep = struct.unpack("ii", raw[:8])
    if (npara, nstep) != (lay["npara"], steps) or len(raw) != 8 + 16 * npara * steps:
        raise AssertionError("binary header ({}, {}) or length {} is wrong; NPara = {}".format(
            npara, nstep, len(raw), lay["npara"]))
    para_bin = np.frombuffer(raw[8:], dtype=np.complex128).reshape(steps, npara)
    if not np.array_equal(para_bin, para_text):
        raise AssertionError("binary and text parameters differ by {:.1e}".format(
            np.abs(para_bin - para_text).max()))
    if os.path.exists(os.path.join(wd_bin, "output", "zvo_var_001.dat")):
        raise AssertionError("-b also wrote the text file")
    same_bytes("-b", os.path.join(out_text, "zqp_opt.dat"),
               os.path.join(wd_bin, "output", "zqp_opt.dat"))
    print("  -b: {} steps x {} parameters equal to the text output; the phonon "
          "parameters are the last {}".format(nstep, npara, lay["npara"] - lay["norbital"]))

    # OutputDir and both file heads
    custom = dict(data_head="dat", para_head="par", modpara=("OutputDir custom/out",))
    wd_dir = optimize("outdir", **custom)
    out_dir = os.path.join(wd_dir, "custom", "out")
    if os.path.exists(os.path.join(wd_dir, "output")):
        raise AssertionError("files were written to the default directory")
    pairs = [("zvo_out_001.dat", "dat_out_001.dat"), ("zvo_var_001.dat", "dat_var_001.dat"),
             ("zqp_opt.dat", "par_opt.dat"), ("zqp_orbital_opt.dat", "par_orbital_opt.dat"),
             ("zqp_phonon_coeff_opt.dat", "par_phonon_coeff_opt.dat"),
             ("zqp_eleph_proj_opt.dat", "par_eleph_proj_opt.dat")]
    for a, b in pairs:
        same_bytes("OutputDir", os.path.join(out_text, a), os.path.join(out_dir, b))

    # measurement that reads the parameters back from the custom directory
    wd_m0 = measure("measure_default", os.path.join("..", "text", "output", "zqp_opt.dat"))
    wd_m1 = measure("measure_outdir", os.path.join("..", "outdir", "custom", "out", "par_opt.dat"),
                    **custom)
    names = ["out", "phonon_x", "xinj", "xixj", "cisajs"]
    for b in range(1, nbin + 1):
        for name in names:
            same_bytes("measurement in OutputDir",
                       os.path.join(wd_m0, "output", "zvo_{}_{:03d}.dat".format(name, b)),
                       os.path.join(wd_m1, "custom", "out", "dat_{}_{:03d}.dat".format(name, b)))
    print("  OutputDir: {} optimization files and {} measurement files equal to the "
          "default output".format(len(pairs), len(names) * nbin))


# ----------------------------------------------------------------------
# inpara
# ----------------------------------------------------------------------
def same_outputs(label, wd_a, wd_b):
    """Both runs wrote the same result files with the same bytes."""
    files = output_files(wd_a)
    if output_files(wd_b) != files:
        raise AssertionError("{}: the two runs wrote different sets of files:\n{}\n{}".format(
            label, files, output_files(wd_b)))
    for name in files:
        same_bytes(label, os.path.join(wd_a, "output", name), os.path.join(wd_b, "output", name))
    return len(files)


def test_inpara(ctx):
    """InPhononCoeff and InElePhProj: initial values of the phonon parameters
    in the format of the block files that an optimization writes."""
    nbin = 2
    ones = [[1.0, 1.0], [1.0, 1.0]]

    # 1. Eigenstates whose parameters are given by In* files only. The default
    #    parameters (c_0 = 1, alpha = beta = 0) give another energy or no
    #    eigenstate, and so does a value stored at a wrong index.
    spec = dict(nsite=2, hop=OPEN2, U=[0.0, 0.0], omega=[0.7, 1.3],
                T=[[0.8, -0.5], [0.3, 1.1]], g=[[0.0, 0.0], [0.0, 0.0]], s=[0.0, 0.0],
                c=[[0.0, 1.0], [0.0, 0.0, 1.0]], alpha=None, beta=None, F=ones)
    check_exact(ctx, "in_excited_oscillators", spec, -2.0 + 0.7 + 2.0 * 1.3, in_files=True)
    # one mode, x = 1.5 q, force 0.15 on q: T (2 alpha + beta) = -0.15/omega
    base = dict(nsite=2, hop=OPEN2, U=[0.0, 0.0], omega=[0.8], T=[[1.5]],
                g=[[0.3, 0.3]], s=[0.5], c=[[1.0, 0.0]], F=ones)
    for name, alpha, beta in (("in_alpha_and_beta", [[-0.2], [-0.2]], [0.275]),
                              ("in_alpha_only", [[-0.0625], [-0.0625]], None),
                              ("in_beta_only", None, [-0.125])):
        check_exact(ctx, name, dict(base, alpha=alpha, beta=beta), -2.0 - 0.15 ** 2 / 1.6,
                    x_ref=[-1.5 * 0.15 / 0.8], in_files=True)

    # 2. The same measurement with the parameters from the full file, from In*
    #    files for all blocks, and from the full file with one phonon block
    #    replaced by its In* file.
    extra2 = dict(anharmonic=[(0, 0., 0.1)], bonds=[(0, 1, 0, 1, 0.1)])
    for case, extra in (("case2a", extra2), ("case4e", dict(expath=1))):
        spec, _ = pc.load_reference(case)
        ns, nm = spec["nsite"], len(spec["omega"])
        wrong_c = dict(spec, c=[[1.0] + [0.25] * (len(ck) - 1) for ck in spec["c"]])
        wrong_p = dict(spec, alpha=[[0.05 * (i + r + 1) for r in range(nm)] for i in range(ns)],
                       beta=[-0.07 * (r + 1) for r in range(nm)])

        def measure(name, prepare=None, initial="initial.def"):
            wd = ctx.workdir("{}_{}".format(case, name))
            pc.write_input(spec, wd, mode=1, nsample=1000, nbin=nbin, warmup=100,
                           seed=ctx.seed, **extra)
            if prepare is not None:
                prepare(wd)
            ctx.run_ok(wd, initial=initial)
            return wd

        def coeff_only(wd):
            pc.write_initial(wrong_c, os.path.join(wd, "initial.def"))
            pc.write_in_files(spec, wd, keywords=["InPhononCoeff"], reverse=True)

        def proj_only(wd):
            pc.write_initial(wrong_p, os.path.join(wd, "initial.def"))
            pc.write_in_files(spec, wd, keywords=["InElePhProj"])

        whole = measure("whole")
        count = same_outputs(case, whole, measure(
            "blocks", lambda wd: pc.write_in_files(spec, wd, reverse=True), initial=None))
        same_outputs(case, whole, measure("coeff_only", coeff_only))
        same_outputs(case, whole, measure("proj_only", proj_only))
        # the replaced values matter: without the In* file the result changes
        for name, wrong in (("wrong_coeff", wrong_c), ("wrong_proj", wrong_p)):
            wd = measure(name, lambda wd, w=wrong: pc.write_initial(w, os.path.join(wd, "initial.def")))
            with open(os.path.join(wd, "output", "zvo_out_001.dat"), "rb") as fa, \
                    open(os.path.join(whole, "output", "zvo_out_001.dat"), "rb") as fb:
                if fa.read() == fb.read():
                    raise AssertionError("{} {}: the changed parameters had no effect".format(
                        case, name))
        print("  {:8s} {} result files equal for the full file, In* files for all blocks, "
              "and a single In* phonon block over the full file".format(case, count))

    # 3. Round trip: the block files of an optimization, read as In* files,
    #    give the same measurement as its full parameter file. Without alpha and
    #    beta no file of the electron-phonon factor is written.
    for case, extra, with_proj in (("case4e", dict(expath=1), True), ("case2a", {}, False)):
        spec, _ = pc.load_reference(case)
        if not with_proj:
            spec = dict(spec, alpha=None, beta=None)
        lay = pc.parameter_layout(spec)
        wd_opt = ctx.workdir("{}_optimize".format(case))
        pc.write_input(spec, wd_opt, mode=0, nsample=1000, warmup=100, seed=ctx.seed + 1,
                       sr_steps=3, sr_smp=3, opt_proj=[1] * lay["nproj"],
                       opt_orbital=[1] * lay["norbital"],
                       opt_coeff=[0 if n == 0 else 1 for ck in spec["c"] for n in range(len(ck))],
                       opt_alpha=[1] * lay["nalpha"], opt_beta=[1] * lay["nbeta"], **extra)
        ctx.run_ok(wd_opt)
        blocks = [("InOrbital", "zqp_orbital_opt.dat"), ("InPhononCoeff", "zqp_phonon_coeff_opt.dat")]
        if lay["ngutz"] > 0:
            blocks.append(("InGutzwiller", "zqp_gutzwiller_opt.dat"))
        if lay["njast"] > 0:
            blocks.append(("InJastrow", "zqp_jastrow_opt.dat"))
        proj_file = os.path.join(wd_opt, "output", "zqp_eleph_proj_opt.dat")
        if with_proj:
            blocks.append(("InElePhProj", "zqp_eleph_proj_opt.dat"))
        elif os.path.exists(proj_file):
            raise AssertionError("{} was written without ElePhProj and ElePhProjAux".format(
                proj_file))
        source = os.path.join("..", "{}_optimize".format(case), "output")

        def measure(name, in_blocks, initial):
            wd = ctx.workdir("{}_{}".format(case, name))
            pc.write_input(spec, wd, mode=1, nsample=1000, nbin=nbin, warmup=100,
                           seed=ctx.seed + 2, **extra)
            for keyword, filename in in_blocks:
                add_keyword(keyword, os.path.join(source, filename))(wd)
            ctx.run_ok(wd, initial=initial)
            return wd

        count = same_outputs(case + " round trip",
                             measure("from_full", [], os.path.join(source, "zqp_opt.dat")),
                             measure("from_blocks", blocks, None))
        print("  {:8s} round trip: {} result files equal for zqp_opt.dat and the {} block "
              "files ({})".format(case, count, len(blocks),
                                  "with alpha and beta" if with_proj else "without alpha and beta"))

    # 4. Start from an optimization of the same electrons without phonons: its
    #    orbital file as InOrbital, the phonon parameters at their defaults
    #    (c_0 = 1, alpha = beta = 0). The full file of that run cannot be used.
    spec, _ = pc.load_reference("case2a")
    lay = pc.parameter_layout(spec)
    wd_el = ctx.workdir("electron_only")
    pc.write_input(spec, wd_el, mode=0, nsample=1000, warmup=100, seed=ctx.seed + 3,
                   sr_steps=3, sr_smp=3, opt_orbital=[1] * lay["norbital"], observables=False)
    strip_phonons(wd_el, spec)
    ctx.run_ok(wd_el)
    source = os.path.join("..", "electron_only", "output")
    with open(os.path.join(wd_el, "output", "zqp_opt.dat")) as f:
        fields = f.read().split()
    if len(fields) != 6 + 3 * lay["norbital"]:
        raise AssertionError("the electron-only zqp_opt.dat has {} fields".format(len(fields)))
    defaults = [v for ck in spec["c"] for v in [1.0] + [0.0] * (len(ck) - 1)]
    defaults += [0.0] * (lay["nalpha"] + lay["nbeta"])

    def measure(name, prepare, initial):
        wd = ctx.workdir("migrate_{}".format(name))
        pc.write_input(spec, wd, mode=1, nsample=1000, nbin=nbin, warmup=100, seed=ctx.seed + 4)
        prepare(wd)
        return wd, ctx.run(wd, initial=initial, timeout=300)

    def full_with_defaults(wd):
        with open(os.path.join(wd, "initial.def"), "w") as f:
            f.write(" ".join(fields + ["{:.17e} 0.0 0.0".format(v) for v in defaults]) + "\n")

    wd_a, (code_a, out_a) = measure(
        "in_orbital", add_keyword("InOrbital", os.path.join(source, "zqp_orbital_opt.dat")), None)
    wd_b, (code_b, out_b) = measure("full_file", full_with_defaults, "initial.def")
    if code_a != 0 or code_b != 0:
        raise AssertionError("the runs from the electron-only parameters failed:\n{}\n{}".format(
            out_a[-1500:], out_b[-1500:]))
    count = same_outputs("electron-only start", wd_a, wd_b)
    _, (code, output) = measure("electron_file", lambda wd: None,
                                os.path.join(source, "zqp_opt.dat"))
    if code in (0, None) or "incomplete restart record" not in output:
        raise AssertionError("the electron-only zqp_opt.dat was not rejected (exit {}):\n{}".format(
            code, output[-1500:]))
    print("  start from an electron-only optimization: InOrbital with default phonon "
          "parameters gives {} equal result files; its zqp_opt.dat is rejected".format(count))


# ----------------------------------------------------------------------
# warning
# ----------------------------------------------------------------------
WARNING = "warning: electron-phonon coupling:"
WARNING_LINES = 5  # PH_WARNING_LINES of phonon_mvmc.c


def warning_lines(output, kind):
    return [line for line in output.splitlines() if (WARNING + " " + kind) in line]


def warning_total(output, pattern):
    """(count, total) of the summary line, or None."""
    found = re.search(re.escape(WARNING) + " " + pattern, output)
    return (int(found.group(1)), int(found.group(2))) if found else None


def test_warning(ctx):
    """The two warnings of the phonon code. Neither stops the run."""
    ones = [[1.0, 1.0], [1.0, 1.0]]
    frozen_total = r"(\d+) of (\d+) samplings were nearly frozen"
    cut_total = r"in (\d+) of (\d+) SR updates"
    spec, _ = pc.load_reference("case2a")
    lay = pc.parameter_layout(spec)

    def measure(name, case, nbin=3, **kwargs):
        wd = ctx.workdir(name)
        pc.write_input(case, wd, mode=1, nsample=20000, nbin=nbin, warmup=400,
                       seed=ctx.seed, green1=False, **kwargs)
        return ctx.run_ok(wd)

    def check_frozen(name, output, nbin, electrons, phonons):
        lines = warning_lines(output, "sampling")
        text = "in {} (electrons) and {} (phonon coordinates) of {} Markov chain(s)".format(
            electrons, phonons, ctx.chains)
        if len(lines) != min(nbin, WARNING_LINES) or not all(text in line for line in lines):
            raise AssertionError("{}: expected {} warning line(s) with {!r}, got\n{}".format(
                name, min(nbin, WARNING_LINES), text, "\n".join(lines)))
        if warning_total(output, frozen_total) != (nbin, nbin):
            raise AssertionError("{}: the total {} is not ({}, {})".format(
                name, warning_total(output, frozen_total), nbin, nbin))
        print("  {:18s} {} warning line(s), total {} of {} samplings".format(
            name, len(lines), nbin, nbin))

    # 1. a regular run prints no warning
    output = measure("regular", spec)
    if WARNING in output:
        raise AssertionError("a regular run printed a warning:\n{}".format(
            "\n".join(warning_lines(output, ""))))
    print("  regular            no warning")

    # 2. electrons: with alpha_ii = 10 the coordinate of a doubly occupied site
    #    moves to 20, and a hop away from it changes the weight by exp(-400)
    strong = dict(nsite=2, hop=OPEN2, U=[0.0, 0.0], omega=[1.0, 1.0],
                  T=[[1.0, 0.0], [0.0, 1.0]], g=[[0.0, 0.0], [0.0, 0.0]], s=[0.0, 0.0],
                  c=[[1.0, 0.0], [1.0, 0.0]], alpha=[[10.0, 0.0], [0.0, 10.0]], beta=None,
                  F=ones)
    check_frozen("frozen electrons", measure("frozen_electrons", strong), 3, ctx.chains, 0)
    # more samplings than warning lines: the lines stop, the total counts all
    check_frozen("line limit", measure("line_limit", strong, nbin=WARNING_LINES + 2),
                 WARNING_LINES + 2, ctx.chains, 0)
    # 3. phonon coordinates: proposals of width 10^6 are never accepted
    check_frozen("frozen phonons", measure("frozen_phonons", spec, sigma=1.0e6), 3, 0,
                 ctx.chains)

    # 4. SR updates: the warnings agree with the SRinfo file (column 2: updated,
    #    column 4: removed by DSROptRedCut). With DSROptRedCut close to 1 every
    #    update keeps little more than the parameter of the largest diagonal.
    steps = WARNING_LINES + 3
    for nsrcg in (0, 1):
        for redcut, every_step in (("0.999", True), ("0.3", False), ("0.05", False),
                                   ("0.001", False), ("1e-30", False)):
            name = "sr_nsrcg{}_redcut{}".format(nsrcg, redcut)
            wd = ctx.workdir(name)
            pc.write_input(spec, wd, mode=0, nsample=1000, warmup=100, seed=ctx.seed + 1,
                           sr_steps=steps, sr_smp=1, nsrcg=nsrcg,
                           opt_orbital=[1] * lay["norbital"],
                           opt_coeff=[0 if n == 0 else 1 for ck in spec["c"]
                                      for n in range(len(ck))],
                           opt_alpha=[1] * lay["nalpha"], opt_beta=[1] * lay["nbeta"],
                           modpara=("NSROptCGMaxIter 400",) if nsrcg else ())
            sub("modpara.def", r"DSROptRedCut\s+\S+", "DSROptRedCut {}".format(redcut))(wd)
            output = ctx.run_ok(wd)
            info = np.loadtxt(os.path.join(wd, "output", "zvo_SRinfo.dat"), ndmin=2)
            if info.shape[0] != steps:
                raise AssertionError("{}: SRinfo has {} rows".format(name, info.shape[0]))
            expected = int(np.sum(info[:, 3] > info[:, 1]))
            lines = warning_lines(output, "SR update")
            total = warning_total(output, cut_total)
            if (len(lines) != min(expected, WARNING_LINES) or
                    total != ((expected, steps) if expected > 0 else None)):
                raise AssertionError(
                    "{}: SRinfo has {} of {} updates with more than half removed, but there "
                    "are {} warning line(s) and the total is {}".format(
                        name, expected, steps, len(lines), total))
            if every_step and expected != steps:
                raise AssertionError("{}: only {} of {} updates lost more than half".format(
                    name, expected, steps))
            if lines:
                first = info[info[:, 3] > info[:, 1]][0]
                text = "removed {} of the {} optimized parameters".format(
                    int(first[3]), int(first[3] + first[1]))
                if text not in lines[0]:
                    raise AssertionError("{}: the first warning does not say {!r}:\n{}".format(
                        name, text, lines[0]))
            print("  {:26s} {} of {} updates lost more than half; {} warning line(s)".format(
                name, expected, steps, len(lines)))


# ----------------------------------------------------------------------
# sample
# ----------------------------------------------------------------------
def test_sample(ctx, sample_dir):
    """The sample input for users. Its files must be exactly what
    phonon_case writes for the case (so that the two cannot drift apart), and
    the two commands of its README must run."""
    if not sample_dir or not os.path.isdir(sample_dir):
        raise AssertionError("--sample-dir {!r} is not a directory".format(sample_dir))
    spec = pc.chain_spec(4, True, 0.0, 2.0, -2.0, 3, alpha0=-0.2)
    lay = pc.parameter_layout(spec)
    gen_opt, gen_mea = ctx.workdir("generated_optimize"), ctx.workdir("generated_measure")
    pc.write_input(spec, gen_opt, mode=0, nsample=4000, warmup=200, seed=123456789,
                   sr_steps=600, sr_smp=100, opt_orbital=[1] * lay["norbital"],
                   opt_coeff=[0 if n == 0 else 1 for _ in range(4) for n in range(4)],
                   opt_alpha=[1] * lay["nalpha"], opt_beta=[1] * lay["nbeta"])
    pc.write_input(spec, gen_mea, mode=1, nsample=20000, nbin=4, warmup=500, seed=123456790,
                   data_head="zvo_measure")
    with open(os.path.join(gen_mea, "namelist.def")) as f:
        text = f.read().replace("modpara.def", "modpara_measure.def")
    with open(os.path.join(gen_mea, "namelist_measure.def"), "w") as f:
        f.write(text)
    os.replace(os.path.join(gen_mea, "modpara.def"), os.path.join(gen_mea, "modpara_measure.def"))
    expected = {name: gen_opt for name in os.listdir(gen_opt)}
    expected.update({name: gen_mea for name in ("xinj.def", "xixj.def", "greenone.def",
                                                "modpara_measure.def", "namelist_measure.def")})
    found = {name for name in os.listdir(sample_dir) if name.endswith(".def")}
    if found != set(expected):
        raise AssertionError("the sample has other files than expected: {}".format(
            sorted(found ^ set(expected))))
    for name, source in expected.items():
        same_bytes("sample", os.path.join(sample_dir, name), os.path.join(source, name))
    print("  {} files of the sample equal to the generated input".format(len(expected)))

    # the two commands of the README, with fewer steps and samples
    wd = ctx.workdir("run")
    os.makedirs(wd)
    for name in expected:
        shutil.copyfile(os.path.join(sample_dir, name), os.path.join(wd, name))
    sub("modpara.def", r"NSROptItrStep\s+\d+", "NSROptItrStep  20")(wd)
    sub("modpara.def", r"NSROptItrSmp\s+\d+", "NSROptItrSmp   5")(wd)
    sub("modpara_measure.def", r"NVMCSample\s+\d+", "NVMCSample     2000")(wd)
    output = ctx.run_ok(wd)
    output += ctx.run_ok(wd, namelist="namelist_measure.def",
                         initial=os.path.join("output", "zqp_opt.dat"))
    if WARNING in output:
        raise AssertionError("the sample printed a warning:\n{}".format(
            "\n".join(warning_lines(output, ""))))
    traj = np.loadtxt(os.path.join(wd, "output", "zvo_out_001.dat"))
    energy = [np.loadtxt(os.path.join(wd, "output", "zvo_measure_out_{:03d}.dat".format(b)))[0]
              for b in range(1, 5)]
    x = np.loadtxt(os.path.join(wd, "output", "zvo_measure_phonon_x_001.dat"), ndmin=2)[:, 1]
    require_finite("energies of the sample", list(traj[:, 0]) + energy + list(x))
    if traj.shape[0] != 20 or not traj[-1, 0] < traj[0, 0]:
        raise AssertionError("the optimization of the sample did not lower the energy: "
                             "{} -> {}".format(traj[0, 0], traj[-1, 0]))
    for name in ("zqp_opt.dat", "zqp_orbital_opt.dat", "zqp_phonon_coeff_opt.dat",
                 "zqp_eleph_proj_opt.dat", "zvo_measure_xinj_004.dat",
                 "zvo_measure_xixj_004.dat", "zvo_measure_cisajs_004.dat"):
        if not os.path.exists(os.path.join(wd, "output", name)):
            raise AssertionError("the sample did not write output/{}".format(name))
    print("  shortened run: energy {:.3f} -> {:.3f} in 20 steps, measured {:.3f}".format(
        traj[0, 0], traj[-1, 0], float(np.mean(energy))))


# ----------------------------------------------------------------------
# srcg
# ----------------------------------------------------------------------
def test_srcg(ctx, nsample=4000):
    """SR-CG against the direct solver on the same samples.

    The averages that enter the equations have to agree to rounding. The
    parameter update agrees as far as the CG iteration is converged; the
    residual is small against DSROptCGTol = 1e-10 times the number of
    parameters, which left differences between 1e-14 and 1e-7 of the update
    in the cases tried. The default limit of the iteration is the number of
    active parameters. With the few parameters of these cases, whose scales differ
    widely and which have redundant directions, the iteration reaches the
    tolerance only at about that number of steps or later (vmc.out then stops
    with "did not converge"), so NSROptCGMaxIter is raised here."""
    # With 23,652 parameters a dense SR buffer exceeds INT_MAX, but
    # the stored samples and a single active CG column are small.
    wide = pc.chain_spec(108, False, 0., 1., 0.3, 1)
    wd = ctx.workdir("wide_cg")
    pc.write_input(wide, wd, mode=0, nsrcg=1, nstore=0, nsample=32, warmup=1,
                   seed=361947, sr_steps=2, opt_beta=[1] + [0] * 107)
    ctx.run_ok(wd)
    info = np.loadtxt(os.path.join(wd, "output", "zvo_SRinfo.dat"), ndmin=2)
    if info.shape[0] != 2 or not np.all(info[:, :2] == [23652, 1]):
        raise AssertionError("unexpected matrix size for SR-CG: {}".format(info[:, :2]))

    for case, expath in (("case2a", 0), ("case4e", 1)):
        spec, _ = pc.load_reference(case)
        lay = pc.parameter_layout(spec)
        # c_{k0} stays fixed (the scale of each mode is redundant)
        opt_coeff = [0 if n == 0 else 1 for ck in spec["c"] for n in range(len(ck))]
        results = {}
        for name, nsrcg, extra in (("direct", 0, ()), ("CG", 1, ("NSROptCGMaxIter 200",)),
                                   ("CG with diagonal scaling", 2, ("NSROptCGMaxIter 200",))):
            wd = ctx.workdir("{}_{}".format(case, nsrcg))
            pc.write_input(spec, wd, mode=0, nsample=nsample, warmup=200, seed=ctx.seed,
                           sr_steps=2, sr_smp=1, nstore=1, nsrcg=nsrcg, expath=expath,
                           modpara=extra, opt_proj=[1] * lay["nproj"],
                           opt_orbital=[1] * lay["norbital"], opt_coeff=opt_coeff,
                           opt_alpha=[1] * lay["nalpha"], opt_beta=[1] * lay["nbeta"])
            ctx.run_ok(wd, extra_env={"MVMC_PHONON_SR_DUMP": "sr_dump.dat"})
            dump = os.path.join(wd, "sr_dump.dat")
            if not os.path.exists(dump):
                raise AssertionError("no SR dump; this test needs a Testing=ON build")
            e, O, HO, OO = read_sr_dump(dump)
            var = np.loadtxt(os.path.join(wd, "output", "zvo_var_001.dat"))[:, 6::3]
            require_finite("{} parameters with {}".format(case, name), var)
            with open(os.path.join(wd, "output", "zvo_SRinfo.dat")) as f:
                info = f.read().splitlines()[1].split()
            results[name] = (np.concatenate(([e], O, HO, np.diag(OO))), var[1] - var[0], info)
        avg0, step0, _ = results["direct"]
        if not np.abs(step0).max() > 1e-3:
            raise AssertionError("{}: the direct solver did not move the parameters".format(case))
        for name in ("CG", "CG with diagonal scaling"):
            avg, step, info = results[name]
            d_avg = float(np.max(np.abs(avg - avg0) / (1.0 + np.abs(avg0))))
            d_step = float(np.abs(step - step0).max() / np.abs(step0).max())
            iterations = int(info[-1])
            print("  {} {}: {} averages differ by {:.1e}; update differs by {:.1e} of its "
                  "size; {} iterations".format(case, name, avg.size, d_avg, d_step, iterations))
            if iterations < 0:
                raise AssertionError("{} {}: the iteration did not converge".format(case, name))
            if not d_avg < 1e-12:
                raise AssertionError("{} {}: the SR averages differ from the direct solver".format(
                    case, name))
            if not d_step < 1e-5:
                raise AssertionError("{} {}: the parameter update differs from the direct "
                                     "solver".format(case, name))


# ----------------------------------------------------------------------
# split
# ----------------------------------------------------------------------
def test_split(ctx, nbin=4, nsample=4000, tolerance=1e-9):
    """NSplitSize = number of ranks: the ranks share one Markov chain and
    divide the sum over the quantum-number projection. The chain has the seed
    of a run on one rank, so both runs follow the same chain and agree up to
    the rounding of the reordered sum. vmc.out itself stops if the ranks end
    a sampling with different phonon coordinates."""
    if not ctx.mpi or ctx.ranks < 2:
        raise AssertionError("the split test needs --mpi with at least two ranks")
    worst = 0.0
    for projection in ("singlet", "both"):
        spec, _ = pc.load_reference("case2a", projection)
        lay = pc.parameter_layout(spec)
        options = pc.PROJECTIONS[projection]
        results = []
        for split in (False, True):
            common = dict(seed=ctx.seed, nsplit=ctx.ranks if split else 1, **options)
            runner = ctx.run if split else (lambda wd, **kw: pc.run_vmc(ctx.binary, wd, **kw))
            tag = "split" if split else "one_rank"
            wd = ctx.workdir("measure_{}_{}".format(projection, tag))
            pc.write_input(spec, wd, mode=1, nsample=nsample, nbin=nbin, warmup=200, **common)
            code, output = runner(wd, extra_env={"MVMC_PHONON_CHAIN_CHECK": "1"})
            if code != 0:
                raise AssertionError("vmc.out failed in {}:\n{}".format(wd, output[-2000:]))
            m = read_finite_measurement(wd, nbin)
            m["proposals"] = np.array(pc.read_phonon_counters(wd), dtype=float)
            wd = ctx.workdir("sr_{}_{}".format(projection, tag))
            pc.write_input(spec, wd, mode=0, nsample=nsample, warmup=200, sr_steps=1, sr_smp=1,
                           opt_orbital=[1] * lay["norbital"], opt_coeff=[1] * lay["ncoeff"],
                           opt_alpha=[1] * lay["nalpha"], opt_beta=[1] * lay["nbeta"], **common)
            code, output = runner(wd, extra_env={"MVMC_PHONON_SR_DUMP": "sr_dump.dat",
                                                 "MVMC_PHONON_CHAIN_CHECK": "1"})
            if code != 0:
                raise AssertionError("vmc.out failed in {}:\n{}".format(wd, output[-2000:]))
            dump = os.path.join(wd, "sr_dump.dat")
            if not os.path.exists(dump):
                raise AssertionError("no SR dump; this test needs a Testing=ON build")
            e, O, HO, OO = read_sr_dump(dump)
            m.update(sr_E=np.array([e]), sr_O=O, sr_HO=HO, sr_OO=OO)
            results.append(m)
        a, b = results
        if not np.array_equal(a["proposals"], b["proposals"]):
            raise AssertionError("the phonon counters differ:\n{}\n{}".format(
                a["proposals"], b["proposals"]))
        diff = {k: float(np.max(np.abs(a[k] - b[k]) / (1.0 + np.abs(a[k])))) for k in a}
        key = max(diff, key=diff.get)
        print("  case2a with projection {}: {} numbers, largest relative difference between "
              "one rank and {} ranks sharing the chain: {:.1e} ({}); phonon counters equal".format(
                  projection, sum(np.size(v) for v in a.values()), ctx.ranks, diff[key], key))
        worst = max(worst, diff[key])
    if not worst < tolerance:
        raise AssertionError("the split run differs from the run on one rank by {:.1e}".format(
            worst))
    # The check of the coordinates itself: a test build can shift a coordinate
    # on one rank, and vmc.out then has to stop.
    code, output = ctx.run(wd, extra_env={"MVMC_PHONON_CHAIN_MISMATCH": "1"}, timeout=120)
    expected = "the ranks of one Markov chain hold different coordinates"
    if code in (0, None) or expected not in output or \
            any(marker in output for marker in BAD_OUTPUT):
        raise AssertionError("coordinates that differ between the ranks of a chain were not "
                             "reported (exit {}; a Testing=ON build is needed):\n{}".format(
                                 code, output[-1500:]))
    # Change only one saved coordinate. The final chain state still agrees.
    code, output = ctx.run(wd, extra_env={"MVMC_PHONON_CHAIN_CHECK": "1",
                                          "MVMC_PHONON_CHAIN_MISMATCH": "2"}, timeout=120)
    if (code is None or code <= 0 or "different stored coordinates" not in output or
            "at sample 0, mode 0" not in output or any(t in output for t in BAD_OUTPUT)):
        raise AssertionError("a difference in the first saved sample was missed:\n" + output[-1500:])
    print("  differences in the final state and in a saved sample both stop the run: ok")


# ----------------------------------------------------------------------
# multidef
# ----------------------------------------------------------------------
PHONON_KEYWORDS = ("PhononOmega", "PhononFT", "PhononCoeff", "EPCoupling", "PhononShift",
                   "ElePhProj", "ElePhProjAux", "XiNj", "XiXj", "PhononHistogram",
                   "PhononAnharmonic", "OffDiagEPCoupling")


def strip_phonons(wd, spec):
    """Turn the input in wd into the same electron model without phonons."""
    lay = pc.parameter_layout(spec)
    path = os.path.join(wd, "namelist.def")
    with open(path) as f:
        lines = [line for line in f if line.split()[0] not in PHONON_KEYWORDS]
    with open(path, "w") as f:
        f.writelines(lines)
    path = os.path.join(wd, "modpara.def")
    with open(path) as f:
        lines = [line for line in f if not line.startswith("DPhononSigma")]
    with open(path, "w") as f:
        f.writelines(lines)
    path = os.path.join(wd, "initial.def")
    with open(path) as f:
        numbers = f.read().split()
    with open(path, "w") as f:
        f.write(" ".join(numbers[:6 + 3 * (lay["nproj"] + lay["norbital"])]) + "\n")


def output_files(wd):
    """Result files of a run: everything in output/ but the files with times."""
    out = os.path.join(wd, "output")
    return sorted(name for name in os.listdir(out)
                  if "_time_" not in name and "CalcTimer" not in name)


def test_multidef(ctx):
    """vmc.out -m: groups with and without phonons, optimizing and measuring,
    in one run. Every group has to write exactly the files of a run of its
    directory alone with the same number of ranks."""
    if not ctx.mpi:
        raise AssertionError("the multidef test needs --mpi")
    spec_a, _ = pc.load_reference("case2a")
    spec_b, _ = pc.load_reference("case2b")
    lay_a, lay_b = pc.parameter_layout(spec_a), pc.parameter_layout(spec_b)

    def measure_phonon(wd):
        pc.write_input(spec_a, wd, mode=1, nsample=1000, nbin=2, warmup=100, seed=ctx.seed,
                       green2=[(0, 1, 0, 1, 0, 1)], histogram=[(0, 5, -2, 2)],
                       anharmonic=[(0, -0.25, 0.1)], bonds=[(0, 1, 0, 0, -0.1)],
                       modpara=("reweight 1",))

    def optimize_plain(wd):
        pc.write_input(spec_a, wd, mode=0, nsample=1000, warmup=100, seed=ctx.seed + 10,
                       sr_steps=4, sr_smp=2, opt_orbital=[1] * lay_a["norbital"],
                       observables=False)
        strip_phonons(wd, spec_a)

    def optimize_phonon(wd):
        pc.write_input(spec_b, wd, mode=0, nsample=1000, warmup=100, seed=ctx.seed + 20,
                       sr_steps=4, sr_smp=2, opt_orbital=[1] * lay_b["norbital"],
                       opt_coeff=[0 if n == 0 else 1 for ck in spec_b["c"] for n in range(len(ck))],
                       opt_alpha=[1] * lay_b["nalpha"], opt_beta=[1] * lay_b["nbeta"],
                       histogram=[(1, 4, -1, 2)], anharmonic=[(1, 0.25, 0.)],
                       bonds=[(0, 1, 1, 1, 0.15)])

    groups = [("measure_phonon", measure_phonon), ("optimize_plain", optimize_plain),
              ("optimize_phonon", optimize_phonon)]
    if ctx.ranks % len(groups) != 0:
        raise AssertionError("--ranks must be a multiple of {}".format(len(groups)))
    per_group = ctx.ranks // len(groups)

    multi = ctx.workdir("multi")
    alone = ctx.workdir("alone")
    for name, write in groups:
        write(os.path.join(multi, name))
        write(os.path.join(alone, name))
    with open(os.path.join(multi, "dirs"), "w") as f:
        f.write("".join(name + "\n" for name, _ in groups))
    command = (shlex.split(os.environ.get("MVMC_MPIEXEC", "mpiexec")) +
               [os.environ.get("MVMC_MPIEXEC_NUMPROC_FLAG", "-n"), str(ctx.ranks), ctx.binary,
                "-m", str(len(groups)), "dirs", "namelist.def", "initial.def"])
    env = os.environ.copy()
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        env.setdefault(name, "1")
    # private directory for the files of the MPI library, as in pc.run_vmc()
    session = tempfile.mkdtemp(prefix="mvmc")
    env["TMPDIR"] = session
    try:
        done = subprocess.run(command, cwd=multi, env=env, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, errors="replace",
                              timeout=600)
    finally:
        shutil.rmtree(session, ignore_errors=True)
    with open(os.path.join(multi, "vmc.log"), "w") as f:
        f.write(done.stdout)
    if done.returncode != 0 or any(marker in done.stdout for marker in BAD_OUTPUT):
        raise AssertionError("vmc.out -m failed (exit {}):\n{}".format(
            done.returncode, done.stdout[-3000:]))

    for name, _ in groups:
        wd = os.path.join(alone, name)
        code, output = pc.run_vmc(ctx.binary, wd, ranks=per_group, mpi=per_group > 1)
        if code != 0:
            raise AssertionError("the run of {} alone failed:\n{}".format(name, output[-2000:]))
        files = output_files(wd)
        if output_files(os.path.join(multi, name)) != files:
            raise AssertionError("{}: the two runs wrote different sets of files:\n{}\n{}".format(
                name, output_files(os.path.join(multi, name)), files))
        for fname in files:
            same_bytes(name, os.path.join(wd, "output", fname),
                       os.path.join(multi, name, "output", fname))
        phonon = sum(1 for fname in files if "phonon" in fname or "xinj" in fname
                     or "xixj" in fname or "eleph" in fname)
        print("  {:16s} {} rank(s): {} files equal to the run alone ({} of them phonon "
              "files)".format(name, per_group, len(files), phonon))
        if (phonon == 0) != (name == "optimize_plain"):
            raise AssertionError("{}: unexpected number of phonon files".format(name))


# ----------------------------------------------------------------------
# reweight
# ----------------------------------------------------------------------
def test_reweight(ctx, nbin=4, nsample=4000, tolerance=1e-7):
    """reweight 1 multiplies every stored sample by (weight recomputed in the
    measurement)/(weight stored by the sampler). Neither contains the phonon
    factor, so the ratio is 1 up to rounding and all averages have to agree
    with reweight 0 for the same seed."""
    worst = 0.0
    for projection in (None, "both"):
        spec, _ = pc.load_reference("case2a", projection)
        lay = pc.parameter_layout(spec)
        options = dict(pc.PROJECTIONS.get(projection, {}), anharmonic=[(1, 0.1, 0.05)],
                       bonds=[(0, 1, 1, 1, 0.15)])
        label = "case2a" if projection is None else "case2a with projection " + projection
        results = []
        for reweight in (0, 1):
            extra = ("reweight {}".format(reweight),)
            wd = ctx.workdir("measure_{}_{}".format(projection, reweight))
            pc.write_input(spec, wd, mode=1, nsample=nsample, nbin=nbin, warmup=200,
                           seed=ctx.seed, modpara=extra, **options)
            ctx.run_ok(wd)
            m = read_finite_measurement(wd, nbin)
            wd = ctx.workdir("sr_{}_{}".format(projection, reweight))
            pc.write_input(spec, wd, mode=0, nsample=nsample, warmup=200, seed=ctx.seed + 1,
                           sr_steps=1, sr_smp=1, modpara=extra,
                           opt_orbital=[1] * lay["norbital"], opt_coeff=[1] * lay["ncoeff"],
                           opt_alpha=[1] * lay["nalpha"], opt_beta=[1] * lay["nbeta"], **options)
            ctx.run_ok(wd, extra_env={"MVMC_PHONON_SR_DUMP": "sr_dump.dat"})
            dump = os.path.join(wd, "sr_dump.dat")
            if not os.path.exists(dump):
                raise AssertionError("no SR dump; this test needs a Testing=ON build")
            e, O, HO, OO = read_sr_dump(dump)
            m.update(sr_E=np.array([e]), sr_O=O, sr_HO=HO, sr_OO=OO)
            results.append(m)
        a, b = results
        if sorted(a) != sorted(b):
            raise AssertionError("{}: different sets of output".format(label))
        diff = {k: float(np.max(np.abs(a[k] - b[k]) / (1.0 + np.abs(a[k])))) for k in a}
        key = max(diff, key=diff.get)
        count = sum(np.size(v) for v in a.values())
        print("  {}: {} numbers, largest relative difference between reweight 0 and 1: "
              "{:.1e} ({})".format(label, count, diff[key], key))
        worst = max(worst, diff[key])
    if not worst < tolerance:
        raise AssertionError("reweight 1 changes the results by {:.1e}".format(worst))


# ----------------------------------------------------------------------
# omp
# ----------------------------------------------------------------------
def test_omp(ctx):
    """The sampler does not depend on the number of threads, so both runs
    visit the same samples; only the order of floating-point sums differs."""
    from phonon_histogram import read_hist
    histogram = [(0, 8, -2, 2), (1, 3, -1, 2)]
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
        edges = [(0, 1)] if spec["nsite"] == 2 else [(0, 1), (1, 2), (2, 3), (0, 3)]
        bonds = [(i, j, spin, r, h) for i, j in edges for spin in (0, 1)
                 for r, h in ((i, -0.2), (j, 0.2))]
        for threads in (1, 4):
            wd = ctx.workdir("{}_omp{}".format(name, threads))
            pc.write_input(spec, wd, mode=1, nsample=3000, nbin=nbin, warmup=100, seed=ctx.seed,
                           green2=green2, histogram=histogram,
                           anharmonic=[(0, -0.25, 0.1)], bonds=bonds, **extra)
            ctx.run_ok(wd, extra_env={"OMP_NUM_THREADS": str(threads)})
            results[threads] = read_finite_measurement(wd, nbin)
            for block in range(1, nbin + 1):
                prob, weight = read_hist(wd, histogram, block)
                results[threads]["hist%d" % block] = np.r_[np.concatenate(prob), weight]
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
                       opt_alpha=[1] * lay["nalpha"], opt_beta=[1] * lay["nbeta"],
                       anharmonic=[(0, -0.25, 0.1)], bonds=[(0, 1, 1, 0, 0.1)])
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
                                         "omp", "width", "io", "reweight", "srcg", "split",
                                         "multidef", "inpara", "warning", "sample", "histogram",
                                         "anharmonic", "ssh"))
    parser.add_argument("--mpi", action="store_true")
    parser.add_argument("--ranks", type=int, default=2)
    parser.add_argument("--nsplit", type=int, default=1,
                        help="NSplitSize: ranks that share one Markov chain")
    parser.add_argument("--case", default=None)
    parser.add_argument("--seed", type=int, default=20261212)
    parser.add_argument("--zmax", type=float, default=5.0)
    parser.add_argument("--nstore", type=int, default=1)
    parser.add_argument("--expath", type=int, default=0)
    parser.add_argument("--sigma", type=float, default=1.5)
    parser.add_argument("--srsmp", type=int, default=100)
    parser.add_argument("--nsrcg", type=int, default=0, help="SR solver of the optimize test")
    parser.add_argument("--projection", choices=sorted(pc.PROJECTIONS), default=None,
                        help="quantum-number projection of the pair state (case2a only)")
    parser.add_argument("--sample-dir", default=None,
                        help="sample directory under samples/ElectronPhonon")
    parser.add_argument("--keep", action="store_true", help="keep the working directory")
    args = parser.parse_args()

    ctx = Context(args)
    print("runtest_phonon {}{}{}".format(
        args.test, " with {} MPI ranks".format(ctx.ranks) if ctx.mpi else "",
        ", NSplitSize {}".format(ctx.nsplit) if ctx.nsplit > 1 else ""))
    try:
        if args.test == "exact":
            test_exact(ctx)
        elif args.test == "input":
            test_input(ctx)
        elif args.test == "ssh":
            from phonon_ssh import test_ssh
            test_ssh(ctx, args.case, args.sample_dir, read_sr_dump)
        elif args.test == "anharmonic":
            from phonon_anharmonic import test_anharmonic
            test_anharmonic(ctx, args.case, args.sample_dir, read_sr_dump)
        elif args.test == "histogram":
            from phonon_histogram import test_histogram
            test_histogram(ctx, args.case, args.sample_dir)
        elif args.test == "measure":
            test_measure(ctx, args.case or "case2a", args.expath, args.sigma, args.projection)
        elif args.test == "sr":
            test_sr(ctx, args.case or "case2a", args.nstore, args.projection, args.expath)
        elif args.test == "single":
            test_single(ctx)
        elif args.test == "optimize":
            test_optimize(ctx, args.case or "n2_nmax1", args.srsmp, args.nsrcg)
        elif args.test == "omp":
            test_omp(ctx)
        elif args.test == "width":
            test_width(ctx)
        elif args.test == "io":
            test_io(ctx)
        elif args.test == "reweight":
            test_reweight(ctx)
        elif args.test == "srcg":
            test_srcg(ctx)
        elif args.test == "split":
            test_split(ctx)
        elif args.test == "multidef":
            test_multidef(ctx)
        elif args.test == "inpara":
            test_inpara(ctx)
        elif args.test == "warning":
            test_warning(ctx)
        elif args.test == "sample":
            test_sample(ctx, args.sample_dir)
    except AssertionError as error:
        print("FAILED: {}".format(error))
        print("working directory kept: {}".format(ctx.root))
        return 1
    ctx.finish()
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
