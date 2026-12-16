"""Checks for PhononAnharmonic using the actual configurations measured by VMC."""
from pathlib import Path
import shutil

import numpy as np

import phonon_case as pc
from phonon_histogram import read_hist


WELL = [(0, -1.5, 0.25)]
BINS = [(0, 8, -2, 2)]
BIMODAL = [1.5, 0., 1. / np.sqrt(2.)]
TRACE = {"MVMC_PHONON_SAMPLE_DUMP": "trace", "MVMC_PHONON_CHAIN_CHECK": "1"}


def dimer(coeff):
    """Two electrons in the bonding orbital and one uncoupled oscillator."""
    return dict(nsite=2, hop=[[0, 1, -1.], [1, 0, -1.]], U=[0., 0.],
                F=[[1., 1.], [1., 1.]], omega=[1.], T=[[1.]], c=[list(coeff)],
                g=[[0., 0.]], s=[0.])


def close(actual, expected, tol=1.e-11):
    if not np.isfinite(actual).all() or not np.isfinite(expected).all():
        raise AssertionError("non-finite anharmonic result")
    np.testing.assert_allclose(actual, expected, rtol=tol, atol=tol, equal_nan=False)


def check_input(ctx):
    row = (0, -1.5, 0.25)
    spec = pc.chain_spec(2, False, 0., 1., 0., 1)
    for mode in (0, 1):
        for name, rows, reason in (
                ("missing", [row], "Broken file or Not exist"),
                ("keyword", [row], "Same keywords exist in namelist.def"),
                ("omega", [row], "PhononAnharmonic is given without PhononOmega"),
                ("negative", [row], "must not be negative"),
                ("empty", [], "PhononAnharmonic needs"),
                ("many", [row], "PhononAnharmonic needs"),
                ("short", [row], "anh.def, data row 1"),
                ("extra", [row, row], "rows after the last expected one"),
                ("duplicate", [row, row], "anh.def, data row 1"),
                ("long", [(0, 1, "2" * 550)], None),
                ("columns", [(0, 1)], None),
                ("trailing", [(0, 1, 2, 3)], None),
                ("decimal", [(0.5, 1, 1)], None),
                ("nan", [(0, "NaN", 1)], None),
                ("inf", [(0, 1, "Inf")], None),
                ("first", [(-1, 0, 1)], None),
                ("last", [(2, 0, 1)], None),
                ("negative_b", [(0, 1, -0.01)], None),
                ("unbounded", [(0, -0.1, 0)], None)):
            wd = Path(ctx.workdir("{}-{}".format(name, mode)))
            pc.write_input(spec, wd, mode=mode, nsample=16, sr_steps=2,
                           opt_beta=[1, 0], anharmonic=rows)
            counts = {"negative": -1, "many": 2147483647, "short": 2, "extra": 1}
            if name in counts:
                pc._write(wd / "anh.def", "NPhononAnharmonic", counts[name], rows)
            if name == "missing":
                (wd / "anh.def").unlink()
            elif name == "keyword":
                with (wd / "namelist.def").open("a") as f:
                    f.write("PhononAnharmonic anh.def\n")
            elif name == "omega":
                names = wd / "namelist.def"
                names.write_text("".join(line for line in names.read_text().splitlines(True)
                                         if "PhononOmega" not in line))
            expect_error(ctx, wd, reason or "anh.def, data row 0")
    wd = Path(ctx.workdir("sigma"))
    pc.write_input(dimer([1.] + [0.] * 24), wd, nsample=16, anharmonic=WELL)
    expect_error(ctx, wd, "is too small")
    wd = Path(ctx.workdir("large"))
    spec = dimer([1., 0.])
    spec["T"] = [[1.e100]]
    pc.write_input(spec, wd, nsample=16, anharmonic=WELL)
    expect_error(ctx, wd, "phonon part of the local energy is not finite")


def expect_error(ctx, wd, reason):
    code, text = ctx.run(wd, timeout=120)
    if (code is None or code <= 0 or reason not in text or
            any(s in text for s in ("Sanitizer", "runtime error:", "SIGSEGV", "SIGFPE"))):
        raise AssertionError("{} expected {} (exit {}):\n{}".format(wd, reason, code, text[-1500:]))


def samples(ctx, wd, block, count):
    data = np.vstack([np.loadtxt(wd / ("trace.%d" % rank), ndmin=2)
                      for rank in range(ctx.ranks)])
    data = data[data[:, 2] == block]
    data = data[np.lexsort((data[:, 3], data[:, 1]))]
    close(data[:, 0], 0, 0)
    close(data[:, 1], np.repeat(np.arange(ctx.chains), count), 0)
    close(data[:, 3], np.tile(np.arange(count), ctx.chains), 0)
    close(data[:, 4], 1.)
    return data


def check_measure(ctx):
    """Only the diagonal potential changes on a fixed MC trajectory."""
    spec, _ = pc.load_reference("case2a", "both")
    spec["T"] = [[1., 0.5], [-0.5, 1.5]]
    count = 257
    rows = [(1, -0.5, 0.25), (0, 0.125, 0.)]
    base = {}
    projected = pc.PROJECTIONS["both"]
    for name, terms in (("old", None), ("new", rows), ("sparse", rows[:1])):
        wd = Path(ctx.workdir(name))
        pc.write_input(spec, wd, nbin=2, nsample=count, seed=ctx.seed,
                       nsplit=ctx.nsplit, anharmonic=terms, **projected)
        ctx.run_ok(wd, extra_env=TRACE)
        measured = pc.read_measurement(wd, 2)
        for block in (1, 2):
            data = samples(ctx, wd, block, count)
            if terms is None:
                base[block] = data
            close(data[:, 6:], base[block][:, 6:], 0)
            x = data[:, -2:] @ spec["T"]
            e = base[block][:, 5].copy()
            for r, a, b in terms or []:
                e += a * x[:, r]**2 + b * x[:, r]**4
            close(data[:, 5], e)
            close(measured["E"][block-1], e.mean())
            close(measured["E2"][block-1], np.mean(e**2))

        if ctx.mpi and name == "new":
            # Replay each chain alone, without projection splitting, and
            # combine equally sized blocks with unit sample weights.
            pooled = np.zeros((2, 2))
            for chain in range(ctx.chains):
                single = Path(ctx.workdir("chain%d" % chain))
                pc.write_input(spec, single, nbin=2, nsample=count, seed=ctx.seed + chain,
                               anharmonic=terms, **projected)
                code, text = pc.run_vmc(ctx.binary, single)
                if code != 0:
                    raise AssertionError(text[-1200:])
                one = pc.read_measurement(single, 2)
                pooled += np.array([one["E"], one["E2"]])
            close([measured["E"], measured["E2"]], pooled / ctx.chains, 1.e-9)


def check_sr(ctx, read_sr_dump):
    """Differentiate 1+q^2 with respect to c2 and reconstruct the first step."""
    count = 513
    direct = None
    for store, cg in [(0, 0), (1, 0)] + ([(1, 1), (1, 2)] if ctx.nsplit == 1 else []):
        wd = Path(ctx.workdir("sr%d%d" % (store, cg)))
        pc.write_input(dimer(BIMODAL), wd, mode=0, nsample=count, seed=ctx.seed,
                       sr_steps=2, nstore=store, nsrcg=cg, nsplit=ctx.nsplit,
                       opt_coeff=[0, 0, 1], anharmonic=WELL, **pc.PROJECTIONS["both"])
        ctx.run_ok(wd, extra_env=dict(TRACE, MVMC_PHONON_SR_DUMP="sr.dat"))
        data = samples(ctx, wd, 1, count)
        q2 = data[:, -1]**2
        e = -2. + (2.*q2 - 1.) / (1. + q2) - 1.5*q2 + 0.25*q2**2
        deriv = (2.*q2 - 1.) / (np.sqrt(2.) * (1. + q2))
        direct = check_step(wd, data, e, deriv, cg, direct, read_sr_dump)


def check_step(wd, data, e, deriv, cg, direct, read_sr_dump):
    """Check the first SR step when only the last parameter is active."""
    close(data[:, 5], e)
    avg, o, eo, oo = read_sr_dump(wd / "sr.dat")
    close([avg, o[-1], eo[-1], oo[-1, -1]],
          [e.mean(), deriv.mean(), np.mean(e*deriv), np.mean(deriv**2)])
    gradient = 2. * np.mean((e - e.mean()) * (deriv - deriv.mean()))
    step = -0.02 * gradient / (1.02 * np.var(deriv))
    out = wd / "output"
    info = np.loadtxt(out / "zvo_SRinfo.dat", ndmin=2)[0]
    close(info[1], 1, 0)
    if not cg:
        close(info[3], 0, 0)
    if cg and info[-1] < 0:
        raise AssertionError("SR-CG did not converge")
    params = np.loadtxt(out / "zvo_var_001.dat")[:, 6::3]
    update = params[1] - params[0]
    close(update[:-1], 0.)
    close(update[-1], step, 1.e-11 if not cg else 1.e-5 * abs(step))
    moments = np.r_[avg, o, eo, np.diag(oo)]
    if direct is None:
        return moments, update
    close(moments, direct[0], 1.e-12)
    close((update - direct[1]) / np.max(np.abs(direct[1])), 0., 1.e-5)
    return direct


def check_example(ctx, sample_dir):
    wd = Path(ctx.workdir("example"))
    shutil.copytree(sample_dir, wd, ignore=shutil.ignore_patterns("output"))
    ctx.run_ok(wd, extra_env=TRACE)
    data = np.loadtxt(wd / "trace.0", ndmin=2)
    hist, w = read_hist(wd, BINS, 1)
    q = data[data[:, 2] == 1, -1]
    close(w, len(q), 0)
    close(hist[0], np.bincount(np.searchsorted(np.linspace(-2, 2, 9), q, side="right"),
                               minlength=10) / w)
    ctx.run_ok(wd, namelist="namelist_opt.def")
    ctx.run_ok(wd, initial="output/zqp_opt.dat")


def test_anharmonic(ctx, case, sample_dir, read_sr_dump):
    if case == "input":
        return check_input(ctx)
    if case is not None:
        raise ValueError("unknown anharmonic case: " + case)
    check_measure(ctx)
    check_sr(ctx, read_sr_dump)
    if sample_dir:
        check_example(ctx, sample_dir)
