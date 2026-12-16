"""Displacement-dependent hopping. Compare to ordinary hopping on the same samples."""
from pathlib import Path
import shutil

import numpy as np

import phonon_case as pc
from phonon_anharmonic import BINS, TRACE, close, dimer, expect_error, samples
from phonon_histogram import read_hist


def spin_rows(up, down):
    return [(0, 1, 0, 0, up), (0, 1, 1, 0, down)]


def mixed():
    return dict(dimer([1., 0.]), U=[2., 2.], F=[[.7, 1.], [.8, .6]],
                alpha=[[.15], [-.1]], beta=[.25], g=[[.3, -.3]])


TERMS = [(0, .1, .05)]
BONDS = spin_rows(.2, -.1)


def difference():
    spec = dict(dimer([1., 0.]), omega=[1., 2.], T=[[1., .5], [-.5, 1.5]],
                g=[[0., 0.], [0., 0.]], s=[0., 0.], c=[[1., 0.], [1., 0.]],
                beta=[2./7, -6./35])
    rows = [(0, 1, spin, r, h) for spin in (0, 1) for r, h in ((0, -.2), (1, .2))]
    return spec, rows


def exact_bonds():
    base = dimer([1., 0.])
    rows = spin_rows(.2, .2)
    yield "bonding", dict(base, beta=[-.4]), rows, -2.08
    odd = dict(base, F=[[1., -1.], [1., -1.]], beta=[-.3])
    yield "spin_dependent", odd, BONDS, -.045
    yield "no_static_hop", dict(base, hop=[], beta=[-.4]), rows, -.08
    spec, rows = difference()
    yield "bond_difference", spec, rows, -2.18


def check_input(ctx):
    spec = pc.chain_spec(2, False, 0., 1., 0., 1)
    row, other = spin_rows(.2, .1)
    for mode in (0, 1):
        for name, rows, reason in (
                ("missing", [row], "Broken file or Not exist"),
                ("keyword", [row], "Same keywords exist in namelist.def"),
                ("omega", [row], "OffDiagEPCoupling is given without PhononOmega"),
                ("negative", [row], "must not be negative"),
                ("empty", [], "OffDiagEPCoupling needs"),
                ("many", [row], "OffDiagEPCoupling needs"),
                ("huge", [row], "OffDiagEPCoupling needs"),
                ("short", [row], "bond.def, data row 1"),
                ("extra", [row, other], "rows after the last expected one"),
                ("duplicate", [row, other, row[:-1]+(.4,)], "bond.def, data row 2"),
                ("reverse", [(1, 0, 0, 0, .1)], "both directions"),
                ("onsite", [(0, 0, 0, 0, .1)], "i < j"),
                ("long", [row[:-1]+("2"*550,)], None),
                ("columns", [row[:-1]], None),
                ("spin_flip", [(0, 0, 1, 1, 0, .1)], None),
                ("decimal", [(0, 1, .5, 0, .1)], None),
                ("nan", [row[:-1]+("NaN",)], None),
                ("inf", [row[:-1]+("Inf",)], None),
                ("site_low", [(-1, 1, 0, 0, .1)], None),
                ("site_high", [(0, 2, 0, 0, .1)], None),
                ("spin_low", [(0, 1, -1, 0, .1)], None),
                ("spin_high", [(0, 1, 2, 0, .1)], None),
                ("disp_low", [(0, 1, 0, -1, .1)], None),
                ("disp_high", [(0, 1, 0, 2, .1)], None)):
            wd = Path(ctx.workdir("{}-{}".format(name, mode)))
            pc.write_input(spec, wd, mode=mode, nsample=16, sr_steps=2,
                           opt_beta=[1, 0], bonds=rows)
            counts = {"negative": -1, "many": 5, "huge": 2147483647, "short": 2, "extra": 1}
            if name in counts:
                pc._write(wd / "bond.def", "NOffDiagEPCoupling", counts[name], rows)
            if name == "missing":
                (wd / "bond.def").unlink()
            elif name == "keyword":
                with (wd / "namelist.def").open("a") as f:
                    f.write("OffDiagEPCoupling bond.def\n")
            elif name == "omega":
                names = wd / "namelist.def"
                names.write_text("".join(line for line in names.read_text().splitlines(True)
                                         if "PhononOmega" not in line))
            expect_error(ctx, wd, reason or "bond.def, data row 0")
    wd = Path(ctx.workdir("large"))
    pc.write_input(dict(dimer([1., 0.]), T=[[1.e100]]), wd, nsample=32,
                   bonds=spin_rows(1.e300, 1.e300))
    expect_error(ctx, wd, "local energy is not finite")


def local(spec, rows, data, terms=()):
    """Evaluate the four electronic amplitudes explicitly at each measured q.
    Here all oscillators have only the ground Hermite coefficient."""
    q = data[:, 10:]
    x = q @ spec["T"]
    up = data[:, 7].astype(int)
    down = data[:, 9].astype(int)
    f = np.array(spec["F"])
    alpha = np.array(spec.get("alpha", np.zeros((2, x.shape[1]))))
    shift = np.array(spec.get("beta", np.zeros(x.shape[1])))
    a = (alpha[up] + alpha[down] + shift) @ np.array(spec["T"]).T
    e = (a*q - .5*a*a) @ spec["omega"]
    e += (up == down) * np.asarray(spec["U"])[up]
    e += np.sum(x * (np.array(spec["g"]).T[up] + np.array(spec["g"]).T[down] - spec["s"]), axis=1)
    for r, delta, b in terms:
        e += delta*x[:, r]**2 + b*x[:, r]**4
    for spin, site in enumerate((up, down)):
        other = 1 - site
        ratio = (f[other, down] if spin == 0 else f[up, other]) / f[up, down]
        ratio *= np.exp(np.sum((alpha[other] - alpha[site]) * x, axis=1))
        hop = -1. if spec["hop"] else 0.
        for _, _, s, r, h in rows:
            if spin == s:
                hop = hop + h*x[:, r]
        e += hop*ratio
    return e


def paired(ctx, name, spec, rows, coords, expath=0):
    """Replace h*x by ordinary directed transfers for a constant coordinate."""
    count = 257
    q = np.broadcast_to(np.asarray(coords), (count, len(spec["omega"])))
    x = q[0] @ spec["T"]
    states = []
    for which in ("bond", "static"):
        wd = Path(ctx.workdir(name + "-" + which))
        pc.write_input(spec, wd, nsample=count, seed=ctx.seed, expath=expath,
                       bonds=rows if which == "bond" else None)
        if which == "static":
            transfer = {(i, j, s): -v for i, j, v in spec["hop"] for s in (0, 1)}
            for i, j, s, r, h in rows:
                for a, b in ((i, j), (j, i)):
                    key = (a, b, s)
                    transfer[key] = transfer.get(key, 0.) - h*x[r]
            trans = [(i, s, j, s, t, 0.) for (i, j, s), t in transfer.items()]
            pc._write(wd / "trans.def", "NTransfer", len(trans), trans)
        np.savetxt(wd / "q.dat", q)
        ctx.run_ok(wd, extra_env=dict(TRACE, MVMC_PHONON_TEST_COORDINATES="q.dat"))
        states.append(samples(ctx, wd, 1, count))
    data, ordinary = states
    close(data[:, 6:], ordinary[:, 6:], 0)
    close(data[:, 5], ordinary[:, 5])
    close(data[:, -len(x):], q, 0)
    if spec["nsite"] == 2:
        close(data[:, 5], local(spec, rows, data))
        if len(np.unique(data[:, 6:10], axis=0)) != 4:
            raise AssertionError("missing electronic configuration")
    return data


def check_coordinate_input(ctx):
    env = dict(TRACE, MVMC_PHONON_TEST_COORDINATES="q.dat")
    for name, size, reweight, reason in (
            ("short", 15, 0, "expected finite normal coordinates"),
            ("extra", 17, 0, "unexpected data after the last test coordinate"),
            ("reweight", 16, 1, "require one rank")):
        wd = Path(ctx.workdir("coords-" + name))
        pc.write_input(mixed(), wd, nsample=16, seed=ctx.seed, bonds=BONDS,
                       modpara=("reweight %d" % reweight,))
        np.savetxt(wd / "q.dat", np.zeros(size))
        code, text = ctx.run(wd, extra_env=env, timeout=120)
        if code is None or code <= 0 or reason not in text:
            raise AssertionError(text[-1200:])


def check_fixed(ctx):
    check_coordinate_input(ctx)
    for q in (0., -.5, .5):
        for h in (0., -.2, .2):
            paired(ctx, "fixed-{}-{}".format(q, h), mixed(), spin_rows(h, h), [q])
    paired(ctx, "up", mixed(), [BONDS[0]], [.5])
    paired(ctx, "down", mixed(), [BONDS[1]], [-.5])
    paired(ctx, "only", dict(mixed(), hop=[]), BONDS, [.5])
    spec, rows = difference()
    paired(ctx, "difference", spec, rows, [.5, -.2])
    paired(ctx, "cancel", dict(spec, T=[[1., 0.], [0., 1.]]), rows, [.5, .5])
    wd = Path(ctx.workdir("alternate"))
    pc.write_input(mixed(), wd, nsample=256, seed=ctx.seed, bonds=BONDS, anharmonic=TERMS)
    q = np.tile([.5, -.5], 128)
    np.savetxt(wd / "q.dat", q)
    ctx.run_ok(wd, extra_env=dict(TRACE, MVMC_PHONON_TEST_COORDINATES="q.dat"))
    data = samples(ctx, wd, 1, len(q))
    close(data[:, -1], q, 0)
    close(data[:, 5], local(mixed(), BONDS, data, TERMS))
    for part in (data[::2], data[1::2]):
        if len(np.unique(part[:, 6:10], axis=0)) != 4:
            raise AssertionError("missing configuration in alternating test")
    spec, _ = pc.load_reference("case4e")
    data = paired(ctx, "four", spec, [BONDS[0]], [.5, -.3], expath=1)
    base = paired(ctx, "four-zero", spec, [(0, 1, 0, 0, 0.)], [.5, -.3], expath=1)
    close(data[:, 6:], base[:, 6:], 0)
    occupied = data[:, 6] * data[:, 7] == 1
    if not occupied.any():
        raise AssertionError("need a doubly occupied spin-up bond")
    close(data[occupied, 5], base[occupied, 5])


def check_measure(ctx):
    spec = mixed()
    count = 513
    for name, bonds in (("mixed", BONDS), ("sparse", BONDS[1:])):
        wd = Path(ctx.workdir(name))
        opts = dict(nsample=count, nbin=2, bonds=bonds, anharmonic=TERMS, histogram=BINS)
        pc.write_input(spec, wd, seed=ctx.seed, nsplit=ctx.nsplit, **opts)
        ctx.run_ok(wd, extra_env=TRACE)
        y = pc.read_measurement(wd, 2)
        for block in (1, 2):
            data = samples(ctx, wd, block, count)
            e = local(spec, bonds, data, TERMS)
            close(data[:, 5], e)
            close(y["E"][block-1], e.mean())
            close(y["E2"][block-1], (e*e).mean())
            prob, weight = read_hist(wd, BINS, block)
            close(weight, ctx.chains * count, 0)
            bins = np.searchsorted(np.linspace(-2., 2., 9), data[:, -1], side="right")
            close(prob[0], np.bincount(bins, minlength=10) / weight)
        if ctx.mpi and name == "mixed":
            pooled = np.zeros((2, 2))
            for chain in range(ctx.chains):
                single = Path(ctx.workdir("chain%d" % chain))
                pc.write_input(spec, single, seed=ctx.seed + chain, **opts)
                code, text = pc.run_vmc(ctx.binary, single)
                if code != 0:
                    raise AssertionError(text[-1200:])
                one = pc.read_measurement(single, 2)
                pooled += np.array([one["E"], one["E2"]])
            close([y["E"], y["E2"]], pooled / ctx.chains, 1.e-9)


def check_sr(ctx, read_sr_dump):
    from phonon_anharmonic import check_step
    direct = None
    for store, cg in [(0, 0), (1, 0)] + ([(1, 1), (1, 2)] if ctx.nsplit == 1 else []):
        wd = Path(ctx.workdir("sr%d%d" % (store, cg)))
        pc.write_input(mixed(), wd, mode=0, nsample=513, seed=ctx.seed, sr_steps=2,
                       nstore=store, nsrcg=cg, nsplit=ctx.nsplit, opt_beta=[1],
                       anharmonic=TERMS, bonds=BONDS)
        ctx.run_ok(wd, extra_env=dict(TRACE, MVMC_PHONON_SR_DUMP="sr.dat"))
        data = samples(ctx, wd, 1, 513)
        e = local(mixed(), BONDS, data, TERMS)
        direct = check_step(wd, data, e, data[:, -1], cg, direct, read_sr_dump)
        if (store, cg) == (0, 0):
            measure = Path(ctx.workdir("restart"))
            pc.write_input(mixed(), measure, nsample=257, seed=ctx.seed + 4,
                           nsplit=ctx.nsplit, bonds=BONDS, anharmonic=TERMS)
            restart = wd / "output/zqp_opt.dat"
            beta = np.loadtxt(restart)[-3]
            ctx.run_ok(measure, initial=str(restart), extra_env=TRACE)
            data = samples(ctx, measure, 1, 257)
            close(data[:, 5], local(dict(mixed(), beta=[beta]), BONDS, data, TERMS))


def test_ssh(ctx, case, sample_dir, read_sr_dump):
    if case == "input":
        return check_input(ctx)
    if case is not None:
        raise ValueError("unknown SSH case: " + case)
    if not ctx.mpi:
        check_fixed(ctx)
        if sample_dir:
            wd = Path(ctx.workdir("example"))
            shutil.copytree(sample_dir, wd, ignore=shutil.ignore_patterns("output"))
            ctx.run_ok(wd)
            y = pc.read_measurement(wd, 2)
            close(y["E"], -2.18, 1.e-9)
            close(y["E2"], 2.18**2, 1.e-9)
    check_measure(ctx)
    check_sr(ctx, read_sr_dump)
