#!/usr/bin/env python3
"""estimator_comparison Task 3: pre-registered follow-up (see PLAN_T3.md). Frozen Paper A files imported, never edited.
Usage: t3_runner.py ARM [--smoke] [--ncpu K]       ARM in {arm1, arm2, arm3, arm4}; outputs to estimator_comparison/t3_out[_smoke]/ARM_*.csv
arm1  grid / bandwidth-floor ablation of A's LocQuad on the T2 tori (A grid, ratio-1.1 grid, every integer t)
arm2  ensemble setting: percolation-cluster pools, exact per-start return probabilities, sampled geometries + start nodes
arm3  size and level: tori with exact drop just below / just above 0.25 on long windows; drop declarations
arm4  scale: one 3D percolation cluster with N >= 1e6; walks vs sparse propagation vs SLQ at matched runtime"""
import os, sys, time, json, hashlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import numpy as np, pandas as pd
import multiprocessing as mp
import scipy.sparse as sp
from scipy.optimize import curve_fit
from scipy.ndimage import label
import p22lib as L, p22amend as A, p22amend8 as A8, p22amend9 as A9

ARGS = sys.argv[1:]
ARM = ARGS[0] if ARGS else "arm1"
SMOKE = "--smoke" in ARGS

def ENSEMBLE_STATIONARY_N(P, gi):
    """Stationary-state size used for the ensemble-arm MonoLP box. Withheld in this release (see REDACTION_NOTE.md); arm2 MonoLP rows cannot be regenerated from this copy."""
    raise NotImplementedError("ensemble-arm constraint detail withheld in this release")

def _arg(k, d): return type(d)(ARGS[ARGS.index(k) + 1]) if k in ARGS else d
NCPU = _arg("--ncpu", 10)
OUT = os.path.join(HERE, "t3_out" + ("_smoke" if SMOKE else "")); os.makedirs(OUT, exist_ok=True)
NJK = 20; BBOOT = 200; NGAUSS = 20000
H_NOFLOOR = (0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0)
H_QUAD0 = A.H_QUAD


def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()


def gauss_c(cov, rng, n=NGAUSS):
    sd = np.sqrt(np.maximum(np.diag(cov), 1e-300)); R = cov / np.outer(sd, sd)
    w, V = np.linalg.eigh(R); Lm = V * np.sqrt(np.maximum(w, 0))
    Z = rng.standard_normal((n, len(sd))) @ Lm.T
    return float(np.quantile(np.abs(Z).max(1), 0.95)), sd


def fwd_rows(x):
    J = len(x); G = np.zeros((J - 1, J))
    for k in range(J - 1):
        G[k, k + 1] = 1 / (x[k + 1] - x[k]); G[k, k] = -G[k, k + 1]
    return G, 0.5 * (x[1:] + x[:-1])


def cen_rows(x):
    J = len(x); G = np.zeros((J - 2, J))
    for k in range(1, J - 1):
        G[k - 1, k + 1] = 1 / (x[k + 1] - x[k - 1]); G[k - 1, k - 1] = -G[k - 1, k + 1]
    return G, x[1:-1].copy()


def band_score(tag, dhat, se, c, dtrue, dpop=None, extra=None):
    se = np.maximum(se, 1e-9); e = dhat - dtrue
    r = dict(est=tag, abstain=0, n=len(dhat), cov_simult=int((np.abs(e) <= c * se).all()), cov_point=float((np.abs(e) <= 1.96 * se).mean()),
             hw=float(c * se.mean()), max_err=float(np.abs(e).max()))
    if dpop is not None:
        r.update(cov_pop_simult=int((np.abs(dhat - dpop) <= c * se).all()), maxbias_pop=float(np.abs(dpop - dtrue).max()))
    if extra: r.update(extra)
    return r


def sample_chunked(g, rng, W, ts, nb, chunk_blocks=10):
    """same law as L.Graph.sample_blocks for the torus direct sampler, bounded memory: walkers generated a few blocks at a time."""
    m = int(W // nb); out = np.zeros((nb, len(ts)))
    for b0 in range(0, nb, chunk_blocks):
        b1 = min(nb, b0 + chunk_blocks); r = g._direct(rng, m * (b1 - b0), ts)
        out[b0:b1] = r.reshape(b1 - b0, m, len(ts)).sum(1)
    return out, m


def torus_cell(dims, grid, cid, tcap_ts=None):
    g = L.Graph("torus", 0.5, dims=dims); N = g.N
    q, d = g.exact(grid)
    ts = grid[: int(np.nonzero(N * q >= 4.5)[0].max()) + 1]
    if tcap_ts is not None: ts = ts[ts <= tcap_ts]
    qq = g.exact(ts)[0]
    J = int(np.argmin(N * qq >= L.THR)) if (N * qq < L.THR).any() else len(ts)
    dw = g.exact(ts[:J])[1]
    return dict(id=cid, dims=dims, graph=g, N=N, ts=ts, J=J, drop=float((dw[0] - dw[1:]).max()),
                q_exact=lambda t, g=g: g.exact(t)[0], d_exact=lambda t, g=g: g.exact(t)[1])


CC = None


def pool_run(fn, tasks):
    rows = []
    with mp.get_context("fork").Pool(NCPU) as pool:
        for i, r in enumerate(pool.imap_unordered(fn, tasks)):
            rows += r
            if i % 20 == 0: print(time.strftime("%H:%M:%S"), f"{i+1}/{len(tasks)}", flush=True)
    return rows


# =========================================================================== ARM 1
def lq_call(c, Ublk, m, rng, H, tag):
    J = c["J"]; wl = A.window_len; A.window_len = (lambda *a, **k: J); A.H_QUAD = H
    try:
        r = A.est_E1b([Ublk], m, c["ts"], c["N"], rng, dict(q_exact=c["q_exact"], d_exact=c["d_exact"]), 2, 1.0, BBOOT, L.THR, tag)
    except Exception as ex:
        r = dict(est=tag, abstain=1, why=repr(ex)[:80])
    finally:
        A.window_len = wl; A.H_QUAD = H_QUAD0
    return r


def dt_select(c, U, m):
    """derivative-tuned bandwidth on the A half only (even blocks, as est_E1b uses for CV): split A into A1/A2; choose h minimising
    mean_k (slope_h(A1) at x_k - CEN(A2)_k)^2 over interior points (A2 noise is independent of A1, so this is MSE up to a constant)."""
    J = c["J"]; UA = U[0::2]; A1, A2 = UA[0::2], UA[1::2]
    x = np.log(c["ts"][:J].astype(float))
    fl = 0.5 / (A1.shape[0] * m)
    p1 = np.maximum(A1.mean(0)[:J], fl); p2 = np.maximum(A2.mean(0)[:J], fl); w1 = p1 * A1.shape[0] * m
    G, _ = cen_rows(x); cen2 = -2 * G @ np.log(p2)
    best = None
    for h in H_NOFLOOR:
        _, sl = A.poly_rows(x, w1, h, 2); s = -2 * sl @ np.log(p1)
        v = float(((s[1:-1] - cen2) ** 2).mean())
        if np.isfinite(v) and (best is None or v < best[0]): best = (v, h)
    return best[1]


def arm1_dataset(c, wpn, ds):
    ss = np.random.SeedSequence([23, 112526, c["id"], wpn, ds]); rg = [np.random.default_rng(s) for s in ss.spawn(6)]
    ts, N, J = c["ts"], c["N"], c["J"]
    t0 = time.time(); U, m = sample_chunked(c["graph"], rg[0], wpn * N, ts, L.NBLOCK); U = U / m; tsamp = time.time() - t0
    base = dict(cell=c["id"], grid=c["grid"], wpn=wpn, ds=ds, J=J, t_sample=tsamp)
    rows = []
    for H, tag in ((H_QUAD0, "LQ_A"), (H_NOFLOOR, "LQ_NF")):
        t0 = time.time(); r = lq_call(c, U, m, rg[1], H, tag); r["t_est"] = time.time() - t0
        rows.append(dict(base, **{k: v for k, v in r.items() if np.isscalar(v)}))
    t0 = time.time()
    try:
        h = dt_select(c, U, m); r = lq_call(c, U, m, rg[2], (h,), "LQ_DT")
    except Exception as ex:
        r = dict(est="LQ_DT", abstain=1, why=repr(ex)[:80])
    r["t_est"] = time.time() - t0; rows.append(dict(base, **{k: v for k, v in r.items() if np.isscalar(v)}))
    # unsmoothed reference: forward differences, delta method, Gaussian max-t
    nb = U.shape[0]; floor = 0.5 / (nb * m); x = np.log(ts[:J].astype(float))
    p = np.maximum(U.mean(0)[:J], floor); Sig = np.cov(U[:, :J], rowvar=False) / nb / np.outer(p, p)
    G, ref = fwd_rows(x); dhat = -2 * G @ np.log(p); dpop = -2 * G @ np.log(c["q_exact"](ts[:J]))
    cd, sd = gauss_c(4 * G @ Sig @ G.T, rg[3]); rows.append(dict(base, **band_score("FWD_DELTA", dhat, sd, cd, c["d_exact"](np.exp(ref)), dpop)))
    return rows


def arm1_worker(task):
    cid, wpn, lo, hi = task; out = []
    for ds in range(lo, hi): out += arm1_dataset(CC[cid], wpn, ds)
    return out


def arm1():
    global CC
    gA = L.make_grid(24, 34, 4096)
    g11 = np.unique(np.rint(24 * 1.1 ** np.arange(0, 60)).astype(np.int64)); g11 = g11[g11 <= 4096]
    gI = np.arange(24, 4097, dtype=np.int64)
    CC = {}; i = 0
    for dims in ((256, 16), (128, 8, 8)):
        cA = torus_cell(dims, gA, 0)
        tcap = int(cA["ts"][cA["J"] - 1])
        for gname, grid in (("A", gA), ("R11", g11), ("INT", gI)):
            c = torus_cell(dims, grid, 1000 + i, tcap_ts=tcap); c["grid"] = gname
            c["J"] = int((c["ts"] <= tcap).sum()) if gname != "A" else cA["J"]
            c["J"] = min(c["J"], len(c["ts"])); CC[1000 + i] = c; i += 1
    meta = [dict(id=k, dims=str(c["dims"]), grid=c["grid"], N=c["N"], J=c["J"], tlast=int(c["ts"][c["J"] - 1]), exact_drop=c["drop"]) for k, c in CC.items()]
    pd.DataFrame(meta).to_csv(os.path.join(OUT, "arm1_cells.csv"), index=False); print(meta, flush=True)
    ND = {"A": 200, "R11": 200, "INT": 60} if not SMOKE else {"A": 2, "R11": 2, "INT": 1}
    tasks = []
    for cid, c in CC.items():
        for w in (8, 32, 128):
            step = 5 if c["grid"] != "INT" else 1
            tasks += [(cid, w, a, min(a + step, ND[c["grid"]])) for a in range(0, ND[c["grid"]], step)]
    tasks.sort(key=lambda t: -CC[t[0]]["N"] * t[1] * len(CC[t[0]]["ts"]))
    return pool_run(arm1_worker, tasks)


# =========================================================================== ARM 2
PERC = {"P2c": (2, 64, 0.592746), "P2s": (2, 40, 0.70), "P3c": (3, 20, 0.3116), "P3s": (3, 14, 0.45)}


def perc_cluster(dim, Lside, p, rng):
    occ = rng.random((Lside,) * dim) < p
    lab, n = label(occ)          # nearest-neighbour connectivity, open boundaries
    if n == 0: return None
    sizes = np.bincount(lab.ravel())[1:]; big = 1 + int(np.argmax(sizes))
    idx = -np.ones(occ.shape, dtype=np.int64); sites = np.argwhere(lab == big); Nc = len(sites)
    idx[tuple(sites.T)] = np.arange(Nc)
    nbr = -np.ones((Nc, 2 * dim), dtype=np.int64)
    for a in range(dim):
        for k, s in enumerate((1, -1)):
            nb = sites.copy(); nb[:, a] += s
            ok = (nb[:, a] >= 0) & (nb[:, a] < Lside)
            j = np.full(Nc, -1); j[ok] = idx[tuple(nb[ok].T)]; nbr[:, 2 * a + k] = j
    nbr2 = np.full_like(nbr, -1); deg = (nbr >= 0).sum(1)
    for r in range(Nc):
        v = nbr[r][nbr[r] >= 0]; nbr2[r, :len(v)] = v
    return Nc, nbr2, deg


def perc_ssym(Nc, nbr, deg):
    rows = np.repeat(np.arange(Nc), nbr.shape[1]); cols = nbr.ravel(); ok = cols >= 0
    Aj = sp.csr_matrix((np.ones(ok.sum()), (rows[ok], cols[ok])), shape=(Nc, Nc))
    Dm = sp.diags(1 / np.sqrt(np.maximum(deg, 1)))
    return (0.5 * sp.identity(Nc) + 0.5 * Dm @ Aj @ Dm).tocsr()


def pool_member(args):
    key, r, ts = args
    dim, Ls, p = PERC[key]; rng = np.random.default_rng([24, 112526, list(PERC).index(key), r])
    while True:
        pc = perc_cluster(dim, Ls, p, rng)
        if pc is not None and pc[0] >= 8: break
    Nc, nbr, deg = pc
    if Nc == 1:
        lam = np.array([1.0]); V = np.ones((1, 1))
    else:
        lam, V = np.linalg.eigh(perc_ssym(Nc, nbr, deg).toarray())
    lam = np.clip(lam, 0.0, 1.0); lp = np.where(lam > 1e-14, lam, 1e-300); ll = np.log(lp)
    E = np.exp(np.outer(ts.astype(float), ll)) * (lam > 1e-14)          # K x n
    Pxt = (V ** 2) @ E.T                                                  # N x K exact per-start return probability
    q = E.mean(1); dq = (E * ll).mean(1)
    d = -2 * ts * dq / q
    return dict(N=Nc, Pxt=Pxt.astype(np.float64), q=q, dq=dq, d=d, lam=lam)


def arm2_dataset(key, Mg, design, ds):
    P = POOLS[key]; ss = np.random.SeedSequence([25, 112526, list(PERC).index(key), Mg, int(design == "TR"), ds])
    rg = [np.random.default_rng(s) for s in ss.spawn(6)]
    ts, J = P["ts"], P["J"]; R = len(P["mem"])
    gi = rg[0].integers(0, R, size=Mg)
    U = np.zeros((Mg, len(ts)))
    for a, g in enumerate(gi):
        mem = P["mem"][g]
        if design == "TR": U[a] = mem["q"]
        else: U[a] = mem["Pxt"][rg[1].integers(0, mem["N"], size=8)].mean(0)
    base = dict(cell=key, M=Mg, design=design, ds=ds, J=J)
    x = np.log(ts[:J].astype(float)); rows = []
    G, ref = fwd_rows(x); tref = np.exp(ref)
    dmean_ref = P["dmean_ref"]; dbar_ref = P["dbarg_ref"]
    Ub = U.mean(0)[:J]; lp = np.log(Ub); dhat = -2 * G @ lp
    jk = np.stack([np.log(np.delete(U[:, :J], a, 0).mean(0)) for a in range(Mg)])          # delete-one-geometry
    Dj = -2 * jk @ G.T; covj = (Mg - 1) / Mg * ((Dj - Dj.mean(0)).T @ (Dj - Dj.mean(0)))
    cj, sdj = gauss_c(covj + 1e-14 * np.eye(len(ref)), rg[2])
    rows.append(dict(base, **band_score("ALD_JK", dhat, sdj, cj, dmean_ref, None, dict(cov_simult_dbar=int((np.abs(dhat - dbar_ref) <= cj * np.maximum(sdj, 1e-9)).all())))))
    # a + b/(c+t) fit to ALD points, fit-window start chosen by min chi2/dof among k in {0,1,2}; evaluated on ref[2:]
    s0 = np.sqrt(np.maximum(np.diag(covj), 1e-12))
    def ratfit(y, select=True, kfix=None):
        best = None
        for k in ((0, 1, 2) if select else (kfix,)):
            t, yy, ss_ = tref[k:], y[k:], s0[k:]
            p0 = np.clip((yy[-1], (yy[0] - yy[-1]) * t[0], t[0]), [-5 + 1e-6, -1e6 + 1e-6, 1e-6], [10 - 1e-6, 1e6 - 1e-6, 1e5 - 1e-6])
            pr, _ = curve_fit(lambda t, a, b, c: a + b / (c + t), t, yy, p0=p0, sigma=ss_, bounds=([-5, -1e6, 0.0], [10, 1e6, 1e5]), maxfev=20000)
            chi = float((((yy - (pr[0] + pr[1] / (pr[2] + t))) / ss_) ** 2).sum() / max(len(t) - 3, 1))
            if best is None or chi < best[0]: best = (chi, k, pr)
        pr = best[2]; return pr[0] + pr[1] / (pr[2] + tref[2:]), best[1]
    try:
        if len(ref) < 6: raise ValueError("short")
        d0, k0 = ratfit(dhat)
        for tag, sel in (("RAT_JK_RESEL", True), ("RAT_JK_FIXSEL", False)):
            ng = min(Mg, NJK); grp = np.arange(Mg) % ng          # configuration-level delete-a-group jackknife (groups of geometries)
            jkg = np.stack([np.log(U[grp != h_, :J].mean(0)) for h_ in range(ng)])
            Dr = np.stack([ratfit(-2 * G @ jkg[a], sel, k0)[0] for a in range(ng)])
            cv = (ng - 1) / ng * ((Dr - Dr.mean(0)).T @ (Dr - Dr.mean(0)))
            c2, s2 = gauss_c(cv + 1e-14 * np.eye(len(d0)), rg[3])
            rows.append(dict(base, **band_score(tag, d0, s2, c2, dmean_ref[2:], None, dict(k_sel=k0))))
    except Exception as ex:
        for tag in ("RAT_JK_RESEL", "RAT_JK_FIXSEL"): rows.append(dict(base, est=tag, abstain=1, why=repr(ex)[:80]))
    # mean of per-geometry ALD dimensions (a different target)
    Dg = -2 * np.log(np.maximum(U[:, :J], 1e-300)) @ G.T; dpg = Dg.mean(0); spg = Dg.std(0, ddof=1) / np.sqrt(Mg)
    cpg, _ = gauss_c(np.cov(Dg, rowvar=False) / Mg + 1e-14 * np.eye(len(ref)), rg[4])
    rows.append(dict(base, **band_score("PERGEOM_MEAN", dpg, spg, cpg, P["dbarg_fwd"], None,
                                        dict(cov_simult_dmean=int((np.abs(dpg - dmean_ref) <= cpg * np.maximum(spg, 1e-9)).all())))))
    # MonoLP box on the ensemble mean (rows = geometries; m huge so every point uses the bootstrap max-t box)
    if ds < ND2_LP:
        t0 = time.time()
        try:
            Nlp = ENSEMBLE_STATIONARY_N(P, gi)  # constraint detail withheld in this release; see REDACTION_NOTE.md
            qhat, lo, hi, Ps, binfo = A8.make_box(U, 10 ** 9, rg[5])
            qtrue = P["qbar"]; boxcov = int(((qtrue >= lo - 1e-15) & (qtrue <= hi + 1e-15)).all())
            dmin, dmax, st, gi_ = A8.e7_gated(ts, lo, hi, Nlp, list(range(J)))
            r = dict(base, est="MLP", abstain=int(st != 0), box_cov=boxcov)
            if st == 0:
                dt = P["dmean_grid"]; cv = (dt >= dmin[:J] - 1e-12) & (dt <= dmax[:J] + 1e-12)
                r.update(cov_simult=int(cv.all()), cov_point=float(cv.mean()), hw=float(0.5 * (dmax[:J] - dmin[:J]).mean()))
            r["t_lp"] = time.time() - t0; rows.append(r)
        except Exception as ex:
            rows.append(dict(base, est="MLP", abstain=1, why=repr(ex)[:80]))
    return rows


POOLS = {}; ND2_LP = 40


def arm2_worker(task):
    key, Mg, design, lo, hi = task; out = []
    for ds in range(lo, hi): out += arm2_dataset(key, Mg, design, ds)
    return out


def arm2():
    global POOLS, ND2_LP
    R = 600 if not SMOKE else 40
    ND = 200 if not SMOKE else 2
    ND2_LP = 40 if not SMOKE else 1
    tsfull = L.make_grid(24, 34, 4096)
    meta = []
    for key in PERC:
        t0 = time.time()
        with mp.get_context("fork").Pool(NCPU) as pool:
            mem = pool.map(pool_member, [(key, r, tsfull) for r in range(R)])
        Ns = np.array([m["N"] for m in mem]); qbar = np.mean([m["q"] for m in mem], 0); dqbar = np.mean([m["dq"] for m in mem], 0)
        einv = float(np.mean(1.0 / Ns))
        ok = qbar >= 4.5 * einv; ts = tsfull[: int(np.nonzero(ok)[0].max()) + 1] if ok.any() else tsfull[:2]
        J = int(np.argmin(qbar[:len(ts)] >= L.THR * einv)) if (qbar[:len(ts)] < L.THR * einv).any() else len(ts)
        K = len(ts)
        for m in mem:
            m["Pxt"] = m["Pxt"][:, :K]; m["q"] = m["q"][:K]
        x = np.log(ts[:J].astype(float)); G, ref = fwd_rows(x); tref = np.exp(ref)
        def qdq(lam, tt):
            ok = lam > 1e-14; ll = np.log(lam[ok]); E = np.exp(np.outer(tt, ll))
            return E.sum(1) / len(lam), (E * ll).sum(1) / len(lam)
        qr = np.zeros(len(tref)); dqr = np.zeros(len(tref)); dg_ref = np.zeros(len(tref)); dg_fwd = np.zeros(len(tref))
        for mm in mem:
            a_, b_ = qdq(mm["lam"], tref); qr += a_; dqr += b_; dg_ref += -2 * tref * b_ / a_
            dg_fwd += -2 * G @ np.log(mm["q"][:J])
        R_ = len(mem); qr /= R_; dqr /= R_; dg_ref /= R_; dg_fwd /= R_
        dgrid = -2 * ts[:J] * dqbar[:J] / qbar[:J]
        dbarg_grid = np.mean([mm["d"][:J] for mm in mem], 0)
        for mm in mem: mm.pop("lam")
        POOLS[key] = dict(mem=mem, ts=ts, J=J, qbar=qbar[:K], dmean_ref=-2 * tref * dqr / qr, dbarg_ref=dg_ref, dbarg_fwd=dg_fwd, dmean_grid=dgrid)
        meta.append(dict(cell=key, R=R, N_mean=float(Ns.mean()), N_min=int(Ns.min()), N_max=int(Ns.max()), J=J, tlast=int(ts[J - 1]),
                         E_invN=einv, d_mean_first=float(dgrid[0]), d_mean_last=float(dgrid[-1]), dbarg_first=float(dbarg_grid[0]),
                         dbarg_last=float(dbarg_grid[-1]), max_gap_dmean_vs_dbarg=float(np.abs(dgrid - dbarg_grid).max()), pool_seconds=time.time() - t0))
        print(meta[-1], flush=True)
    return meta


# =========================================================================== ARM 3
A3CELLS = [("null", (256, 58)), ("null", (384, 68)), ("alt", (256, 56)), ("alt", (384, 66))]


def arm3_dataset(c, wpn, ds, do_lp):
    ss = np.random.SeedSequence([26, 112526, c["id"], wpn, ds]); rg = [np.random.default_rng(s) for s in ss.spawn(6)]
    ts, N, J = c["ts"], c["N"], c["J"]
    U, m = sample_chunked(c["graph"], rg[0], wpn * N, ts, L.NBLOCK); U = U / m
    base = dict(cell=c["id"], kind=c["kind"], dims=str(c["dims"]), true_drop=c["drop"], wpn=wpn, ds=ds, J=J)
    rows = []; nb = U.shape[0]; floor = 0.5 / (nb * m); x = np.log(ts[:J].astype(float))
    t0 = time.time(); r = lq_call(c, U, m, rg[1], H_QUAD0, "LQ_A"); r["t_est"] = time.time() - t0
    rows.append(dict(base, **{k: v for k, v in r.items() if np.isscalar(v)}))
    t0 = time.time()
    Pb = np.maximum(L.boot_means([U], BBOOT, rg[2])[:, :J], floor); p = np.maximum(U.mean(0)[:J], floor)
    tb = time.time() - t0
    for kind, (G, ref) in (("FWD", fwd_rows(x)), ("CEN", cen_rows(x))):
        t0 = time.time()
        dhat = -2 * G @ np.log(p); Db = -2 * np.log(Pb) @ G.T
        r = L.score(dhat, Db, c["d_exact"](np.exp(ref)), kind + "_BOOT", -2 * G @ np.log(c["q_exact"](ts[:J])))
        r["t_est"] = time.time() - t0 + tb; rows.append(dict(base, **r))
    if do_lp:
        t0 = time.time()
        try:
            qhat, lo, hi, Ps, binfo = A8.make_box(U, m, rg[3])
            dmin, dmax, st, gi = A8.e7_gated(ts, lo, hi, N, list(range(J)))
            r = dict(base, est="MLP", abstain=int(st != 0))
            if st == 0:
                dt = c["d_exact"](ts[:J]); cv = (dt >= dmin[:J] - 1e-12) & (dt <= dmax[:J] + 1e-12)
                j = A9.e7j_decide(ts, lo, hi, N, J, gi["natoms"])
                r.update(cov_simult=int(cv.all()), hw=float(0.5 * (dmax[:J] - dmin[:J]).mean()), decl_neg=int(j["drop"]),
                         j_infeasible=j["j_infeasible"], gate_flag=j["gate_flag"], n_amb=j["n_amb"], minU_drop=j["minU_drop"])
            r["t_est"] = time.time() - t0; rows.append(r)
        except Exception as ex:
            rows.append(dict(base, est="MLP", abstain=1, why=repr(ex)[:80], t_est=time.time() - t0))
    return rows


ND3_LP = 100


def arm3_worker(task):
    cid, wpn, lo, hi = task; out = []
    for ds in range(lo, hi): out += arm3_dataset(CC[cid], wpn, ds, ds < ND3_LP)
    return out


def arm3():
    global CC, ND3_LP
    gA = L.make_grid(24, 34, 1 << 16); CC = {}
    for i, (kind, dims) in enumerate(A3CELLS):
        c = torus_cell(dims, gA, 3000 + i); c["kind"] = kind; CC[3000 + i] = c
    meta = [dict(id=k, kind=c["kind"], dims=str(c["dims"]), N=c["N"], J=c["J"], tlast=int(c["ts"][c["J"] - 1]), exact_drop=c["drop"]) for k, c in CC.items()]
    pd.DataFrame(meta).to_csv(os.path.join(OUT, "arm3_cells.csv"), index=False); print(meta, flush=True)
    NDW = {128: 200, 1024: 100, 4096: 40} if not SMOKE else {128: 2, 1024: 1, 4096: 1}; ND3_LP = 10 ** 9
    if "--nd3" in ARGS: NDW = {int(a.split(":")[0]): int(a.split(":")[1]) for a in _arg("--nd3", "").split(",")}
    tasks = [(cid, w, a, min(a + 2, NDW[w])) for cid in CC for w in NDW for a in range(0, NDW[w], 2)]
    tasks.sort(key=lambda t: -CC[t[0]]["N"] * t[1])
    return pool_run(arm3_worker, tasks)


# =========================================================================== ARM 4
def lanczos_quad(S, z, msteps):
    N = len(z); Q = np.zeros((msteps, N)); a = np.zeros(msteps); b = np.zeros(msteps)
    v = z / np.linalg.norm(z); vprev = np.zeros(N); beta = 0.0
    for k in range(msteps):
        Q[k] = v; w = S @ v - beta * vprev; a[k] = v @ w; w -= a[k] * v
        w -= Q[:k + 1].T @ (Q[:k + 1] @ w)                      # full reorthogonalisation
        beta = np.linalg.norm(w); b[k] = beta
        if beta < 1e-12: msteps = k + 1; break
        vprev, v = v, w / beta
    T = np.diag(a[:msteps]) + np.diag(b[:msteps - 1], 1) + np.diag(b[:msteps - 1], -1)
    th, Y = np.linalg.eigh(T); return np.clip(th, 0, 1), Y[0] ** 2       # nodes, weights (sum 1)


def arm4():
    rng = np.random.default_rng([27, 112526])
    Ls = 140 if not SMOKE else 30; p = 0.45
    t0 = time.time(); Nc, nbr, deg = perc_cluster(3, Ls, p, rng); tbuild = time.time() - t0
    S = perc_ssym(Nc, nbr, deg); g = L.Graph("step", 0.5, nbr=nbr, deg=deg)
    ts = L.make_grid(24, 34, 1024 if not SMOKE else 256)
    BUD = 900.0 if not SMOKE else 20.0
    rows = []; meta = dict(N=Nc, L=Ls, p=p, nnz=int(S.nnz), t_build=tbuild, budget_s=BUD, ts=ts.tolist())
    # (a) sampled walks, uniform start, step sampler; batches of 20000 walkers until the budget
    t0 = time.time(); batches = []
    while time.time() - t0 < BUD:
        r = g._steps(rng, 20000, ts); batches.append(r.mean(0))
    rows.append(dict(method="WALK", seconds=time.time() - t0, units=len(batches) * 20000, est=np.mean(batches, 0), se=np.std(batches, 0, ddof=1) / np.sqrt(len(batches))))
    # (b) sparse propagation: exact P_x(t) for uniformly sampled starts, blocks of 16 vectors
    t0 = time.time(); vals = []
    while time.time() - t0 < BUD:
        xs = rng.integers(0, Nc, size=16); V = np.zeros((Nc, 16)); V[xs, np.arange(16)] = 1.0; tt = 0; out = np.zeros((16, len(ts)))
        for k, t in enumerate(ts):
            while tt < t: V = S @ V; tt += 1
            out[:, k] = V[xs, np.arange(16)]
        vals.append(out)
    vals = np.vstack(vals)
    rows.append(dict(method="PROP", seconds=time.time() - t0, units=len(vals), est=vals.mean(0), se=vals.std(0, ddof=1) / np.sqrt(len(vals))))
    # (c) stochastic Lanczos quadrature, Rademacher probes, m = 120 steps with full reorthogonalisation
    t0 = time.time(); vals = []
    while time.time() - t0 < BUD:
        z = rng.choice([-1.0, 1.0], size=Nc); th, w = lanczos_quad(S, z, 120)
        vals.append((w[None, :] * th[None, :] ** ts[:, None].astype(float)).sum(1))
    vals = np.array(vals)
    rows.append(dict(method="SLQ", seconds=time.time() - t0, units=len(vals), est=vals.mean(0), se=vals.std(0, ddof=1) / np.sqrt(len(vals))))
    # Lanczos-depth check on 4 probes: m = 120 vs m = 240
    dchk = []
    for _ in range(4 if not SMOKE else 1):
        z = rng.choice([-1.0, 1.0], size=Nc); a = lanczos_quad(S, z, 120); b = lanczos_quad(S, z, 240)
        dchk.append(np.abs((a[1] * a[0] ** ts[:, None]).sum(1) / (b[1] * b[0] ** ts[:, None]).sum(1) - 1).max())
    meta["slq_m120_vs_m240_maxrel"] = float(max(dchk))
    # cost of one matvec and extrapolated exact routes
    t0 = time.time(); v = np.ones(Nc)
    for _ in range(50): v = S @ v
    mv = (time.time() - t0) / 50; meta["matvec_s"] = mv
    meta["exact_trace_by_N_propagations_s_extrap"] = mv * Nc * int(ts[-1])
    meta["dense_eigh_s_extrap_from_N4096_2p7s"] = 2.7 * (Nc / 4096) ** 3; meta["dense_memory_GB"] = 8 * Nc ** 2 / 1e9
    out = []
    x = np.log(ts.astype(float)); G, ref = fwd_rows(x)
    for r in rows:
        dd = -2 * G @ np.log(np.maximum(r["est"], 1e-300))
        for k, t in enumerate(ts):
            out.append(dict(method=r["method"], seconds=r["seconds"], units=r["units"], t=int(t), q=r["est"][k], se=r["se"][k], rel_se=r["se"][k] / r["est"][k],
                            d_fwd=dd[k] if k < len(dd) else np.nan))
    json.dump(meta, open(os.path.join(OUT, "arm4_meta.json"), "w"), indent=1)
    return out


def main():
    t00 = time.time()
    prov = dict(arm=ARM, runner_sha256=sha(__file__), frozen={f: sha(os.path.join(os.path.dirname(HERE), f)) for f in ("p22lib.py", "p22amend.py", "p22amend8.py", "p22amend9.py")},
                smoke=SMOKE, ncpu=NCPU, start=time.strftime("%Y-%m-%dT%H:%M:%S"))
    json.dump(prov, open(os.path.join(OUT, f"{ARM}_provenance.json"), "w"), indent=1)
    rows = {"arm1": arm1, "arm2": arm2_full, "arm3": arm3, "arm4": arm4}[ARM]()
    pd.DataFrame(rows).to_csv(os.path.join(OUT, f"{ARM}_rows.csv"), index=False)
    prov["seconds"] = time.time() - t00; json.dump(prov, open(os.path.join(OUT, f"{ARM}_provenance.json"), "w"), indent=1)
    print("done", ARM, len(rows), "rows", round(time.time() - t00), "s", flush=True)


def arm2_full():
    meta = arm2()
    pd.DataFrame(meta).to_csv(os.path.join(OUT, "arm2_cells.csv"), index=False)
    ND = 200 if not SMOKE else 2
    tasks = [(k, Mg, des, a, min(a + 5, ND)) for k in PERC for Mg in (10, 40, 160) for des in ("S8", "TR") for a in range(0, ND, 5)]
    tasks.sort(key=lambda t: (t[3] >= ND2_LP, -t[1]))
    return pool_run(arm2_worker, tasks)


if __name__ == "__main__":
    main()
