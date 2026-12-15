"""Fixed-sample tests for PhononHistogram. Also run the longer Gaussian
check with runtest_phonon.py <vmc.out> histogram --case gaussian.
"""
from pathlib import Path
import math
import shutil

import numpy as np

import phonon_case as pc


def close(actual, expected, tol=1e-11):
    if not np.all(np.isfinite(actual)):
        raise AssertionError("non-finite histogram result")
    np.testing.assert_allclose(actual, expected, rtol=tol, atol=tol, equal_nan=False)


def check_input(ctx):
    """Each case must stop in the reader in either calculation mode."""
    spec = pc.chain_spec(2, False, 1., 1., 0., 1)
    row = (0, 8, -2, 2)
    cases = [
        ("missing", [row], "Broken file or Not exist"),
        ("repeated", [row], "Same keywords exist in namelist.def"),
        ("negative", [row], "must not be negative"),
        ("zero", [], "PhononHistogram needs"),
        ("many", [row] * 3, "PhononHistogram needs"),
        ("short", [row], "hist.def, data row 1"),
        ("extra", [row, row], "rows after the last expected one"),
        ("long", [(0, 1, -1, "2" * 550)], "hist.def, data row 0"),
        ("columns", [(0, 8, -2)], "hist.def, data row 0"),
        ("trailing", [(0, 8, -2, 2, 1)], "hist.def, data row 0"),
        ("decimal", [(0, 1.5, -2, 2)], "hist.def, data row 0"),
        ("nan", [(0, 1, "nan", 2)], "hist.def, data row 0"),
        ("infinite", [(0, 1, 0, "inf")], "hist.def, data row 0"),
        ("first", [(-1, 1, 0, 1)], "hist.def, data row 0"),
        ("last", [(2, 1, 0, 1)], "hist.def, data row 0"),
        ("duplicate", [row, row], "hist.def, data row 1"),
        ("negative_bins", [(0, -1, 0, 1)], "hist.def, data row 0"),
        ("no_bins", [(0, 0, 0, 1)], "hist.def, data row 0"),
        ("reversed", [(0, 2, 1, 0)], "hist.def, data row 0"),
        ("zero_span", [(0, 2, 1, 1)], "hist.def, data row 0"),
        ("span", [(0, 2, -1e308, 1e308)], "hist.def, data row 0"),
        ("rounded", [(0, 2, 1, 1.0000000000000002)], "hist.def, data row 0"),
        ("large", [(0, 2147483647, 0, 1)], "hist.def, data row 0"),
        ("total", [row, (1, 1048565, 0, 1)], "hist.def, data row 1"),
    ]
    for mode in (0, 1):
        for name, rows, diagnostic in cases:
            wd = Path(ctx.workdir("{}-{}".format(name, mode)))
            pc.write_input(spec, wd, mode=mode, nsample=20, sr_steps=2,
                           opt_beta=[1, 0], histogram=rows)
            counts = {"negative": -1, "short": 2, "extra": 1}
            if name in counts:
                pc._write(wd / "hist.def", "NPhononHistogram", counts[name], rows)
            if name == "missing":
                (wd / "hist.def").unlink()
            if name == "repeated":
                with (wd / "namelist.def").open("a") as f:
                    f.write("PhononHistogram hist.def\n")
            code, text = ctx.run(wd, timeout=120)
            if (code is None or code <= 0 or diagnostic not in text or
                    any(s in text for s in ("Sanitizer", "runtime error:", "SIGSEGV", "SIGFPE"))):
                raise AssertionError("{} mode {} exit {}:\n{}".format(name, mode, code, text[-1400:]))


def test_histogram(ctx, case, sample_dir):
    if case == "input":
        return check_input(ctx)
    if case == "gaussian":
        return gaussian(ctx)
    if case is not None:
        raise ValueError("unknown histogram case: " + case)
    fixed_samples(ctx)
    if not ctx.mpi:
        constant_displacements(ctx)
    if sample_dir:
        example(ctx, sample_dir)


def read_hist(wd, rows, block, head="output/zvo"):
    """Check row order, boundaries and normalization. Return tails and bins
    as one probability vector per displacement, plus the block weight."""
    prefix = str(Path(wd) / head)
    hist = np.loadtxt(prefix + "_phonon_hist_%03d.dat" % block, ndmin=2)
    tail = np.loadtxt(prefix + "_phonon_hist_tail_%03d.dat" % block, ndmin=2)
    if hist.shape != (sum(row[1] for row in rows), 6) or tail.shape != (len(rows), 4):
        raise AssertionError("unexpected histogram dimensions")
    weight = tail[0, 3]
    if not np.isfinite(weight) or weight <= 0:
        raise AssertionError("invalid total weight")
    result = []
    offset = 0
    for (r, bins, lo, hi), (disp, left, right, total) in zip(rows, tail):
        table = hist[offset:offset + bins]
        offset += bins
        edges = np.linspace(lo, hi, bins + 1)
        close([disp, total], [r, weight], 0)
        close(table[:, 0], r, 0)
        close(table[:, 1], np.arange(bins), 0)
        close(table[:, 2], edges[:-1])
        close(table[:, 3], edges[1:])
        close(table[:, 4], table[:, 5] * (table[:, 3] - table[:, 2]))
        prob = np.r_[left, table[:, 4], right]
        close(prob.sum(), 1.)
        if np.any(prob < 0):
            raise AssertionError("negative probability")
        result.append(prob)
    return result, weight


def constant_displacements(ctx):
    """Both x are exactly zero. Test a shared internal edge and Xmax."""
    spec = pc.chain_spec(2, False, 0., 1., 0., 1)
    spec["T"] = [[0., 0.], [0., 0.]]
    rows = [(0, 2, -1, 1), (1, 3, -3, 0)]
    wd = Path(ctx.workdir("zero"))
    pc.write_input(spec, wd, histogram=rows, nsample=101, observables=False, green1=False)
    ctx.run_ok(wd)
    prob, weight = read_hist(wd, rows, 1)
    close(weight, 101, 0)
    close(prob[0], [0, 0, 1, 0], 0)
    close(prob[1], [0, 0, 0, 0, 1], 0)


def fixed_samples(ctx):
    spec, _ = pc.load_reference("case2a", "both")
    spec["T"] = [[1., 0.5], [-0.5, 1.5]]
    rows = [(1, 7, -2., 1.), (0, 1, 0., 1.)]
    # Uneven partition of each chain, and a different number of bins per row.
    samples, blocks = 513, 2
    opts = dict(nsample=samples, nbin=blocks, warmup=30, **pc.PROJECTIONS["both"])
    common = dict(seed=ctx.seed, nsplit=ctx.nsplit, **opts)
    env = {"MVMC_PHONON_SAMPLE_DUMP": "trace", "MVMC_PHONON_CHAIN_CHECK": "1"}
    for mode in (0, 1):
        both = dict(common, mode=mode, sr_steps=3, sr_smp=2, opt_beta=[1, 0])
        plain = Path(ctx.workdir("plain%d" % mode))
        wd = Path(ctx.workdir("hist%d" % mode))
        pc.write_input(spec, plain, **both)
        pc.write_input(spec, wd, histogram=rows, **both)
        if mode == 0:
            # An optimization sharing an output directory with a measurement
            # must leave an existing histogram untouched.
            for directory in (plain, wd):
                out = directory / "output"
                out.mkdir()
                # Leave one pre-existing file and one absent.
                (out / "zvo_phonon_hist_001.dat").write_text("previous block\n")
        ctx.run_ok(plain, extra_env=env)
        ctx.run_ok(wd, extra_env=env)
        before = {f.name for f in (plain / "output").iterdir()}
        after = {f.name for f in (wd / "output").iterdir()}
        extra = {"zvo_phonon_hist%s_%03d.dat" % (suffix, i)
                 for i in range(1, blocks + 1) for suffix in ("", "_tail")} if mode else set()
        if after != before | extra or before & extra:
            raise AssertionError("unexpected output files: {}".format(before ^ after))
        for name in before:
            if "_time_" not in name and "CalcTimer" not in name:
                if (plain / "output" / name).read_bytes() != (wd / "output" / name).read_bytes():
                    raise AssertionError("histogram changed " + name)
        close(pc.read_phonon_counters(wd), pc.read_phonon_counters(plain), 0)
        for rank in range(ctx.ranks):
            name = "trace.%d" % rank
            if (wd / name).read_bytes() != (plain / name).read_bytes():
                raise AssertionError("histogram changed stored samples")

    # Reconstruct x = T^t q independently from the samples actually measured.
    data = np.vstack([np.loadtxt(wd / ("trace.%d" % rank), ndmin=2)
                      for rank in range(ctx.ranks)])
    close(data[:, 0], 0, 0)
    close(len(data), blocks * samples * ctx.chains, 0)
    reference = []
    for block in range(1, blocks + 1):
        part = data[data[:, 2] == block]
        for chain in range(ctx.chains):
            close(np.sort(part[part[:, 1] == chain, 3]), np.arange(samples), 0)
        x = part[:, -2:] @ spec["T"]
        weights = part[:, 4]
        prob, weight = read_hist(wd, rows, block)
        close(weight, samples * ctx.chains, 0)
        close(weight, weights.sum())
        for (r, bins, lo, hi), p in zip(rows, prob):
            index = np.searchsorted(np.linspace(lo, hi, bins + 1), x[:, r], side="right")
            close(p, np.bincount(index, weights=weights, minlength=bins + 2) / weight)
        reference.append(np.concatenate(prob))

    # Run each chain by itself and combine its probabilities by total weight.
    if ctx.mpi:
        pooled = np.zeros_like(reference)
        totals = np.zeros(blocks)
        for chain in range(ctx.chains):
            single = Path(ctx.workdir("chain%d" % chain))
            pc.write_input(spec, single, seed=ctx.seed + chain, histogram=rows, **opts)
            code, text = pc.run_vmc(ctx.binary, single)
            if code != 0:
                raise AssertionError(text[-1200:])
            for i in range(blocks):
                prob, weight = read_hist(single, rows, i + 1)
                pooled[i] += weight * np.concatenate(prob)
                totals[i] += weight
        close(pooled / totals[:, None], reference, 1e-9)

    # Custom output location, non-default numbering, reweight and binary parameters.
    custom = Path(ctx.workdir("custom"))
    pc.write_input(spec, custom, histogram=rows, data_head="disp", para_head="par",
                   modpara=("OutputDir result", "reweight 1"), **common)
    mod = custom / "modpara.def"
    mod.write_text(mod.read_text().replace("NDataIdxStart  1", "NDataIdxStart  7"))
    ctx.run_ok(custom, options=("-b",))
    for i in range(blocks):
        prob, weight = read_hist(custom, rows, 7 + i, "result/disp")
        close(weight, samples * ctx.chains, 1e-7)
        close(np.concatenate(prob), reference[i], 1e-7)


GAUSSIAN_ROWS = [(0, 8, -2, 2), (1, 8, -2, 2)]


def gaussian_input(transformed):
    spec = pc.chain_spec(2, False, 0., 1., 0., 1)
    spec["alpha"] = None
    if transformed:
        spec["T"] = [[1., 0.5], [-0.5, 1.5]]
        spec["beta"] = [0.4, -0.2]
    return spec


def example(ctx, sample_dir):
    wd = Path(ctx.workdir("example"))
    shutil.copytree(sample_dir, wd)
    ctx.run_ok(wd)
    for block in (1, 2):
        prob, weight = read_hist(wd, GAUSSIAN_ROWS, block)
        close(weight, 4096, 0)
        for p in prob:
            close(p[0] + p[-1] + p[1:-1].sum(), 1.)


def gaussian(ctx):
    """Long A-04 check, separate from CTest. Two conditions, 16 independent
    seeds each, 10 cells and 2 moments per displacement, 1% family error."""
    from scipy.stats import norm, t
    if ctx.ranks != 1:
        raise ValueError("use one rank for the Gaussian check")
    count, blocks, samples = 16, 8, 4096
    m = 2 * 2 * (10 + 2)
    critical = t.ppf(1. - .01 / (2 * m), count - 1)
    seeds = [[47100000 + 1000 * case + 10 * i for i in range(1, count + 1)]
             for case in (0, 1)]
    if len(set(seeds[0] + seeds[1])) != 2 * count:
        raise AssertionError("duplicate seeds")
    print("Gaussian seeds", seeds, flush=True)
    differences, errors, limits = [], [], []
    for case in (0, 1):
        spec = gaussian_input(case)
        transform = np.asarray(spec["T"])
        mean = transform.T @ (transform @ spec["beta"])
        variance = (transform ** 2).sum(axis=0) / 2
        probabilities = []
        for r, bins, lo, hi in GAUSSIAN_ROWS:
            edges = np.linspace(lo, hi, bins + 1)
            cdf = norm.cdf(edges, loc=mean[r], scale=math.sqrt(variance[r]))
            p = np.diff(np.r_[0., cdf, 1.])
            if min(p) * samples * blocks < 10:
                raise AssertionError("merge low-count cells before running")
            probabilities.extend(p)
        target = np.r_[probabilities, mean, variance]
        estimates = []
        for seed in seeds[case]:
            wd = Path(ctx.workdir("seed%d" % seed))
            pc.write_input(spec, wd, histogram=GAUSSIAN_ROWS, seed=seed, green1=False,
                           nsample=samples, nbin=blocks, warmup=1000, interval=2)
            ctx.run_ok(wd)
            result = pc.read_measurement(wd, blocks)
            x = result["x"].mean(axis=0)
            var = result["xx"].mean(axis=0)[[0, 3]] - x ** 2
            bins = []
            for block in range(1, blocks + 1):
                prob, weight = read_hist(wd, GAUSSIAN_ROWS, block)
                close(weight, samples, 0)
                bins.append(np.concatenate(prob))
            estimates.append(np.r_[np.mean(bins, axis=0), x, var])
        estimate, se = pc.mean_se(estimates)
        differences.extend(abs(estimate - target))
        errors.extend(se)
        limits.extend(np.r_[np.full(20, .003), .01 * (1. + abs(target[20:]))])
        print("case {}: reference, estimate, SE".format(case))
        print(np.column_stack((target, estimate, se)))
    se = np.array(errors)
    if (len(se) != m or not np.isfinite(se).all() or
            np.any(se <= 0.) or np.any(se > limits)):
        raise AssertionError("inconclusive Gaussian statistics")
    worst = np.max(differences / se)
    print("m={}, max |error|/SE={:.6g}, limit={:.6g}".format(m, worst, critical))
    if not np.isfinite(worst) or worst > critical:
        raise AssertionError("Gaussian probabilities or moments disagree")
