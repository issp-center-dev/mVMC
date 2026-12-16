"""Expert-mode input for the electron-phonon tests, and readers of the results.

A case is described by a dictionary ("spec"), by default for one up and one
down electron:

  nsite          number of sites
  hop            [[i, j, h], ...]  H_el = sum_s h c^dag_{i s} c_{j s}
                 (matrix elements of H; the Trans file gets t = -h)
  U              [U_i]             sum_i U_i n_{i up} n_{i down}
  omega          [omega_k]         frequency of normal mode k
  T              T[k][r]           x_r = sum_k T[k][r] q_k
  g              g[r][i]           sum_{r i} g[r][i] x_r n_i
  s              [s_r]             - sum_r s_r x_r
  c              c[k][n]           phi_k(q) = exp(-q^2/2) sum_n c[k][n] Ht_n(q)
  alpha          alpha[i][r]       exp[sum_{i r} alpha[i][r] n_i x_r]   (optional)
  beta           [beta_r]          exp[sum_r beta_r x_r]                (optional)
  F              F[i][j]           pair amplitude, up electron on i, down on j
  nup            electrons per spin (optional, default 1)
  gutzwiller     {"idx": [a_i], "value": [g_a]}       exp[sum_i g n_iu n_id]
  jastrow        {"idx": [[a_ij]], "value": [v_a]}    exp[sum_{i<j} v (n_i-1)(n_j-1)]
                 (both optional)

The mapping to the variational parameters of vmc.out is
  Gutzwiller, Jastrow index   as given in the spec
  Orbital index      i*nsite + j   <- F[i][j]
  PhononCoeff index  running over (k, n) with k outer
  ElePhProj index    i*nmode + r   <- alpha[i][r]
  ElePhProjAux index r             <- beta[r]
and the parameter order in the restart file is Gutzwiller, Jastrow, Orbital,
PhononCoeff, ElePhProj, ElePhProjAux. vmc.out rescales the pair amplitudes so that the
largest one is 4.

The energy is measured from the zero-point energy of the oscillators.
"""
import json
import os
import shlex
import shutil
import signal
import subprocess
import tempfile

import numpy as np

HEADER = "=" * 30
PAIR_AMPLITUDE_MAX = 4.0  # parameter.c rescales the orbital to this maximum


def _write(path, label, count, rows, third_line=None):
    with open(path, "w") as f:
        f.write(HEADER + "\n")
        f.write("{} {}\n".format(label, count))
        f.write((third_line or HEADER) + "\n")
        f.write(HEADER + "\n")
        f.write(HEADER + "\n")
        for row in rows:
            f.write(" ".join(str(v) for v in row) + "\n")


def _fmt(x):
    return "{:.17e}".format(float(x))


def chain_spec(nsite, periodic, U, omega, g, nmax, alpha0=0.0):
    """Holstein chain with local coupling g x_i n_i, x = q, and uniform F."""
    bonds = [(i, i + 1) for i in range(nsite - 1)]
    if periodic:
        bonds.append((nsite - 1, 0))
    hop = [[i, j, -1.0] for i, j in bonds] + [[j, i, -1.0] for i, j in bonds]
    eye = [[1.0 if k == r else 0.0 for r in range(nsite)] for k in range(nsite)]
    return dict(
        nsite=nsite, hop=hop, U=[U] * nsite, omega=[omega] * nsite, T=eye,
        g=[[g if r == i else 0.0 for i in range(nsite)] for r in range(nsite)],
        s=[0.0] * nsite, c=[[1.0] + [0.0] * nmax for _ in range(nsite)],
        alpha=[[alpha0 if i == r else 0.0 for r in range(nsite)] for i in range(nsite)],
        beta=[0.0] * nsite, F=[[1.0] * nsite for _ in range(nsite)])


def parameter_layout(spec):
    """Numbers of parameters in the order used by vmc.out."""
    ns, nm = spec["nsite"], len(spec["omega"])
    ncoeff = sum(len(ck) for ck in spec["c"])
    nalpha = ns * nm if spec.get("alpha") is not None else 0
    nbeta = nm if spec.get("beta") is not None else 0
    ngutz = len(spec["gutzwiller"]["value"]) if spec.get("gutzwiller") else 0
    njast = len(spec["jastrow"]["value"]) if spec.get("jastrow") else 0
    return dict(ngutz=ngutz, njast=njast, nproj=ngutz + njast, norbital=ns * ns,
                ncoeff=ncoeff, nalpha=nalpha, nbeta=nbeta,
                npara=ngutz + njast + ns * ns + ncoeff + nalpha + nbeta)


def write_input(spec, workdir, mode=1, nsample=2000, nbin=1, warmup=100,
                interval=1, seed=12345, sigma=1.5, sr_steps=10, sr_smp=1,
                step_dt=0.02, expath=0, nstore=1, nsrcg=0, nsplit=1,
                spgaussleg=1, opt_orbital=None, opt_coeff=None, opt_alpha=None,
                opt_beta=None, green1=True, green2=None, observables=True,
                trans_sym=None, opt_proj=None, green2ex=None, data_head="zvo",
                para_head="zqp", modpara=(), histogram=None, anharmonic=None, bonds=None):
    """Write all definition files and initial.def into workdir.

    mode 1 measures at the parameters of the spec, mode 0 optimizes.
    opt_*: None (all fixed) or one 0/1 flag per parameter index
    (opt_proj: Gutzwiller indices followed by Jastrow indices).
    trans_sym: None (identity only) or a list of site permutations that are
    summed with weight 1 (quantum-number projection of the pair state).
    green2: (i, j, s, k, l, t) for <c+_{i s} c_{j s} c+_{k t} c_{l t}> (TwoBodyG).
    green2ex: (i, j, s, k, l, t) for the average of the product of the local
    one-body Green functions of c+_{i s} c_{j s} and c+_{l t} c_{k t}
    (TwoBodyGEx; vmc.out stores the second pair in reversed order).
    data_head, para_head: CDataFileHead and CParaFileHead.
    anharmonic: optional rows (displacement, delta_a, b).
    histogram: optional sequence of (displacement, bins, xmin, xmax).
    modpara: further lines of modpara.def, for example "OutputDir out" or
    "reweight 1".
    """
    os.makedirs(workdir, exist_ok=True)
    ns, nm = spec["nsite"], len(spec["omega"])
    lay = parameter_layout(spec)
    c = spec["c"]
    has_alpha, has_beta = lay["nalpha"] > 0, lay["nbeta"] > 0

    def p(name):
        return os.path.join(workdir, name)

    names = [("ModPara", "modpara.def"), ("LocSpin", "locspn.def"),
             ("Trans", "trans.def"), ("CoulombIntra", "coulombintra.def"),
             ("Orbital", "orbitalidx.def"), ("TransSym", "qptransidx.def"),
             ("PhononOmega", "phononomega.def"), ("PhononFT", "phononft.def"),
             ("PhononCoeff", "phononcoeff.def"), ("EPCoupling", "epcoupling.def"),
             ("PhononShift", "phononshift.def")]

    perms = trans_sym if trans_sym is not None else [list(range(ns))]
    with open(p("modpara.def"), "w") as f:
        f.write("""--------------------
Model_Parameters   0
--------------------
VMC_Cal_Parameters
--------------------
CDataFileHead  {data_head}
CParaFileHead  {para_head}
--------------------
NVMCCalMode    {mode}
NLanczosMode   0
--------------------
NDataIdxStart  1
NDataQtySmp    {nbin}
--------------------
Nsite          {ns}
Ncond          {ncond}
2Sz            0
NSPGaussLeg    {spgaussleg}
NSPStot        0
NMPTrans       {nmptrans}
NSROptItrStep  {sr_steps}
NSROptItrSmp   {sr_smp}
DSROptRedCut   0.0010000000
DSROptStaDel   0.0200000000
DSROptStepDt   {step_dt:.10f}
NVMCWarmUp     {warmup}
NVMCInterval   {interval}
NVMCSample     {nsample}
NExUpdatePath  {expath}
RndSeed        {seed}
NSplitSize     {nsplit}
NStore         {nstore}
NSRCG          {nsrcg}
DPhononSigma   {sigma}
{extra}""".format(mode=mode, nbin=nbin, ns=ns, ncond=2 * spec.get("nup", 1),
           data_head=data_head, para_head=para_head,
           extra="".join(line + "\n" for line in modpara),
           spgaussleg=spgaussleg,
           nmptrans=len(perms), sr_steps=sr_steps, sr_smp=sr_smp,
           step_dt=step_dt, warmup=warmup, interval=interval, nsample=nsample,
           expath=expath, seed=seed, nsplit=nsplit, nstore=nstore, nsrcg=nsrcg,
           sigma=sigma))
    _write(p("locspn.def"), "NlocalSpin", 0, [(i, 0) for i in range(ns)])
    trans = []
    for i, j, h in spec["hop"]:
        for s in (0, 1):
            trans.append((i, s, j, s, _fmt(-h), _fmt(0.0)))
    _write(p("trans.def"), "NTransfer", len(trans), trans)
    _write(p("coulombintra.def"), "NCoulombIntra", ns,
           [(i, _fmt(spec["U"][i])) for i in range(ns)])

    flags = opt_proj if opt_proj is not None else [0] * lay["nproj"]
    if lay["ngutz"] > 0:
        rows = [(i, spec["gutzwiller"]["idx"][i]) for i in range(ns)]
        rows += [(a, flags[a]) for a in range(lay["ngutz"])]
        _write(p("gutzwilleridx.def"), "NGutzwillerIdx", lay["ngutz"], rows,
               third_line="ComplexType 0")
        names.append(("Gutzwiller", "gutzwilleridx.def"))
    if lay["njast"] > 0:
        rows = [(i, j, spec["jastrow"]["idx"][i][j]) for i in range(ns) for j in range(ns)
                if i != j]
        rows += [(a, flags[lay["ngutz"] + a]) for a in range(lay["njast"])]
        _write(p("jastrowidx.def"), "NJastrowIdx", lay["njast"], rows,
               third_line="ComplexType 0")
        names.append(("Jastrow", "jastrowidx.def"))

    flags = opt_orbital if opt_orbital is not None else [0] * (ns * ns)
    orb = [(i, j, i * ns + j) for i in range(ns) for j in range(ns)]
    orb += [(k, flags[k]) for k in range(ns * ns)]
    _write(p("orbitalidx.def"), "NOrbitalIdx", ns * ns, orb, third_line="ComplexType 0")

    with open(p("qptransidx.def"), "w") as f:
        f.write(HEADER + "\nNQPTrans {}\n".format(len(perms)) + HEADER + "\n" +
                HEADER + "\n" + HEADER + "\n")
        for t in range(len(perms)):
            f.write("{} 1.0\n".format(t))
        for t, perm in enumerate(perms):
            for i in range(ns):
                f.write("{} {} {} 1\n".format(t, i, perm[i]))

    _write(p("phononomega.def"), "NPhononMode", nm,
           [(k, _fmt(spec["omega"][k])) for k in range(nm)])
    _write(p("phononft.def"), "NPhononFT", nm * nm,
           [(k, r, _fmt(spec["T"][k][r])) for k in range(nm) for r in range(nm)])
    rows, idx = [], 0
    for k in range(nm):
        for n in range(len(c[k])):
            rows.append((k, n, idx))
            idx += 1
    flags = opt_coeff if opt_coeff is not None else [0] * lay["ncoeff"]
    rows += [(i, flags[i]) for i in range(lay["ncoeff"])]
    _write(p("phononcoeff.def"), "NPhononCoeff", lay["ncoeff"], rows)
    g = spec["g"]
    coup = [(r, i, _fmt(g[r][i])) for r in range(nm) for i in range(ns) if g[r][i] != 0.0]
    _write(p("epcoupling.def"), "NEPCoupling", len(coup), coup)
    _write(p("phononshift.def"), "NPhononShift", nm,
           [(r, _fmt(spec["s"][r])) for r in range(nm)])
    if has_alpha:
        rows = [(i, r, i * nm + r) for i in range(ns) for r in range(nm)]
        flags = opt_alpha if opt_alpha is not None else [0] * lay["nalpha"]
        rows += [(i, flags[i]) for i in range(lay["nalpha"])]
        _write(p("elephproj.def"), "NElePhProj", lay["nalpha"], rows)
        names.append(("ElePhProj", "elephproj.def"))
    if has_beta:
        rows = [(r, r) for r in range(nm)]
        flags = opt_beta if opt_beta is not None else [0] * lay["nbeta"]
        rows += [(i, flags[i]) for i in range(lay["nbeta"])]
        _write(p("elephprojaux.def"), "NElePhProjAux", lay["nbeta"], rows)
        names.append(("ElePhProjAux", "elephprojaux.def"))

    if bonds is not None:
        _write(p("bond.def"), "NOffDiagEPCoupling", len(bonds), bonds)
        names.append(("OffDiagEPCoupling", "bond.def"))

    if anharmonic is not None:
        _write(p("anh.def"), "NPhononAnharmonic", len(anharmonic), anharmonic)
        names.append(("PhononAnharmonic", "anh.def"))

    if histogram is not None:
        _write(p("hist.def"), "NPhononHistogram", len(histogram), histogram)
        names.append(("PhononHistogram", "hist.def"))

    if mode == 1 and observables:
        xn = [(a, r, i) for a, (r, i) in
              enumerate((r, i) for r in range(nm) for i in range(ns))]
        xx = [(a, r, q) for a, (r, q) in
              enumerate((r, q) for r in range(nm) for q in range(nm))]
        _write(p("xinj.def"), "NXiNj", len(xn), xn)
        _write(p("xixj.def"), "NXiXj", len(xx), xx)
        names += [("XiNj", "xinj.def"), ("XiXj", "xixj.def")]
        if green1:
            g1 = [(i, s, j, s) for s in (0, 1) for i in range(ns) for j in range(ns)]
            _write(p("greenone.def"), "NCisAjs", len(g1), g1)
            names.append(("OneBodyG", "greenone.def"))
        if green2:
            g2 = [(i, s, j, s, k, t, l, t) for (i, j, s, k, l, t) in green2]
            _write(p("greentwo.def"), "NCisAjsCktAltDC", len(g2), g2)
            names.append(("TwoBodyG", "greentwo.def"))
        if green2ex:
            if not green1:
                raise ValueError("TwoBodyGEx needs the one-body Green functions")
            g2x = [(i, s, j, s, k, t, l, t) for (i, j, s, k, l, t) in green2ex]
            _write(p("greentwoex.def"), "NCisAjsCktAlt", len(g2x), g2x)
            names.append(("TwoBodyGEx", "greentwoex.def"))

    with open(p("namelist.def"), "w") as f:
        for kw, fn in names:
            f.write("{:>16}  {}\n".format(kw, fn))

    write_initial(spec, p("initial.def"))
    return lay


# In* keyword of each parameter block: (file name, label of the header)
IN_FILES = {"InGutzwiller": ("ingutzwiller.def", "NGutzwillerIdx"),
            "InJastrow": ("injastrow.def", "NJastrowIdx"),
            "InOrbital": ("inorbital.def", "NOrbitalIdx"),
            "InPhononCoeff": ("inphononcoeff.def", "NPhononCoeff"),
            "InElePhProj": ("inelephproj.def", "NElePhProj")}


def block_values(spec):
    """Values of the variational parameters per block, in the order of the
    restart file. The keys are the In* keywords; InElePhProj holds the
    ElePhProj parameters followed by the ElePhProjAux parameters."""
    ns, nm = spec["nsite"], len(spec["omega"])
    blocks = {}
    if spec.get("gutzwiller"):
        blocks["InGutzwiller"] = [float(v) for v in spec["gutzwiller"]["value"]]
    if spec.get("jastrow"):
        blocks["InJastrow"] = [float(v) for v in spec["jastrow"]["value"]]
    blocks["InOrbital"] = [float(spec["F"][i][j]) for i in range(ns) for j in range(ns)]
    blocks["InPhononCoeff"] = [float(v) for ck in spec["c"] for v in ck]
    proj = []
    if spec.get("alpha") is not None:
        proj += [float(spec["alpha"][i][r]) for i in range(ns) for r in range(nm)]
    if spec.get("beta") is not None:
        proj += [float(spec["beta"][r]) for r in range(nm)]
    if proj:
        blocks["InElePhProj"] = proj
    return blocks


def write_initial(spec, path):
    """Full parameter file: two energy triplets, then (real, imaginary,
    uncertainty) per parameter."""
    para = [v for values in block_values(spec).values() for v in values]
    with open(path, "w") as f:
        f.write("0.0 0.0 0.0 0.0 0.0 0.0 ")
        f.write(" ".join("{:.17e} 0.0 0.0".format(v) for v in para) + "\n")


def write_in_files(spec, workdir, keywords=None, reverse=False):
    """Write the parameters of the spec as "idx real imag" files and add
    their In* keywords to namelist.def. keywords: the blocks to write
    (default: all blocks of the spec). reverse: rows in decreasing order of
    the index."""
    blocks = block_values(spec)
    for keyword in (keywords if keywords is not None else list(blocks)):
        filename, label = IN_FILES[keyword]
        rows = [(i, "{:.17e}".format(v), "0.0") for i, v in enumerate(blocks[keyword])]
        _write(os.path.join(workdir, filename), label, len(rows),
               rows[::-1] if reverse else rows)
        with open(os.path.join(workdir, "namelist.def"), "a") as f:
            f.write("{:>16}  {}\n".format(keyword, filename))


def run_vmc(binary, workdir, ranks=1, mpi=False, extra_env=None, timeout=1800,
            initial="initial.def", options=(), namelist="namelist.def"):
    """Run vmc.out in workdir. Returns (exit code, combined output).
    A timeout is reported as exit code None. options are command-line
    options placed before -e."""
    command = [str(binary)] + list(options) + ["-e", namelist]
    if initial:
        command.append(initial)
    if mpi:
        command = (shlex.split(os.environ.get("MVMC_MPIEXEC", "mpiexec")) +
                   [os.environ.get("MVMC_MPIEXEC_NUMPROC_FLAG", "-n"), str(ranks)] +
                   command)
    env = os.environ.copy()
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        env.setdefault(name, "1")
    # Open MPI keeps a session directory and the shared-memory segment of a
    # process in the temporary directory. A run without mpiexec leaves an empty
    # directory behind, and a segment of 16 MB when it stops in MPI_Abort, as
    # the rejected inputs do. Every run gets its own directory, which is
    # removed afterwards.
    session = tempfile.mkdtemp(prefix="mvmc")
    env["TMPDIR"] = session
    for component in ("sm", "vader"):
        env["OMPI_MCA_btl_{}_backing_directory".format(component)] = session
    if extra_env:
        env.update(extra_env)
    try:
        process = subprocess.Popen(command, cwd=workdir, env=env, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, errors="replace",
                                   start_new_session=True)
        try:
            output, _ = process.communicate(timeout=timeout)
            code = process.returncode
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            output, _ = process.communicate()
            code = None
    finally:
        shutil.rmtree(session, ignore_errors=True)
    with open(os.path.join(workdir, "vmc.log"), "w") as f:
        f.write(output)
    return code, output


def mean_se(a):
    """Mean and standard error over the first axis."""
    a = np.asarray(a, dtype=float)
    return a.mean(axis=0), a.std(axis=0, ddof=1) / np.sqrt(a.shape[0])


def _bins(workdir, pattern, nbin, loader):
    out = os.path.join(workdir, "output")
    return [loader(os.path.join(out, pattern % b)) for b in range(1, nbin + 1)]


def read_measurement(workdir, nbin):
    """Per-bin values of a measurement run; each entry is an array over bins."""
    out = {}
    e = _bins(workdir, "zvo_out_%03d.dat", nbin, np.loadtxt)
    out["E"] = np.array([b[0] for b in e])
    out["E2"] = np.array([b[2] for b in e])
    out["x"] = np.array(_bins(workdir, "zvo_phonon_x_%03d.dat", nbin,
                              lambda f: np.loadtxt(f, ndmin=2)[:, 1]))
    for key, pattern, column in (("xn", "zvo_xinj_%03d.dat", 2),
                                 ("xx", "zvo_xixj_%03d.dat", 2),
                                 ("g1", "zvo_cisajs_%03d.dat", 4),
                                 ("g2", "zvo_cisajscktalt_%03d.dat", 8)):
        if os.path.exists(os.path.join(workdir, "output", pattern % 1)):
            out[key] = np.array(_bins(workdir, pattern, nbin,
                                      lambda f, col=column: np.loadtxt(f, ndmin=2)[:, col]))
    # TwoBodyGEx: one line of (real, imaginary) pairs per bin
    pattern = "zvo_cisajscktaltex_%03d.dat"
    if os.path.exists(os.path.join(workdir, "output", pattern % 1)):
        raw = np.array(_bins(workdir, pattern, nbin, lambda f: np.loadtxt(f, ndmin=1)))
        out["g2ex"], out["g2ex_imag"] = raw[:, 0::2], raw[:, 1::2]
    return out


def read_phonon_counters(workdir, index=1):
    """Phonon lines of zvo_time: list of (acceptance, proposals, node, nonfinite)."""
    rows = []
    with open(os.path.join(workdir, "output", "zvo_time_%03d.dat" % index)) as f:
        for line in f:
            t = line.split()
            if t and t[0] == "phonon:":
                rows.append((float(t[2]), int(t[4]), int(t[6]), int(t[8])))
    return rows


# Quantum-number projections of the pair state used by the tests:
# options of write_input() for each name.
PROJECTIONS = {
    "swap": dict(trans_sym=[[0, 1], [1, 0]]),           # sum over identity and 0 <-> 1
    "singlet": dict(spgaussleg=4),                      # total spin S = 0
    "both": dict(trans_sym=[[0, 1], [1, 0]], spgaussleg=4),
}


def load_reference(name, projection=None):
    """Spec and exact expectation values of a reference case.

    With a projection the spec is unchanged (vmc.out projects the pair state
    itself) and the values are those of the projected state."""
    base = os.path.join(os.path.dirname(os.path.abspath(__file__)), "phonon_reference")
    with open(os.path.join(base, name + "_spec.json")) as f:
        spec = json.load(f)
    result_name = name if projection is None else "{}_{}".format(name, projection)
    with open(os.path.join(base, result_name + "_result.json")) as f:
        result = json.load(f)
    return spec, result


def load_green1_product(name, projection=None):
    """P[a][b] = <G_a G_b> for the local one-body Green functions
    G_a(x) = <Psi|c+_{i s} c_{j s}|x>/<Psi|x>, a = (s*nsite + i)*nsite + j."""
    base = os.path.join(os.path.dirname(os.path.abspath(__file__)), "phonon_reference")
    with open(os.path.join(base, "green1_product.json")) as f:
        cases = json.load(f)["cases"]
    return np.array(cases[name if projection is None else "{}_{}".format(name, projection)])
