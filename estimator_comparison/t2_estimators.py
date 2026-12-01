#!/usr/bin/env python3
"""estimator_comparison Task 2: pre-registered estimator comparison (see T2_PLAN.md). Frozen Paper A files imported, never edited.
Usage: t2_estimators.py [--smoke] [--ncpu K] [--nd N] [--nlp N]     (outputs to estimator_comparison/t2_out/)
Arms per dataset (same walkers for all, common random numbers):
  LQ      : Paper A LocQuad (p22amend.est_E1b deg 2, split sample), fixed exact window   -> reproduction
  FWD_*   : forward finite-difference log-derivative, ref t = sqrt(t_k t_k+1); errors DELTA (Gaussian max-t) and BOOT (block bootstrap max-t)
  CEN_*   : central difference over t_k-1, t_k+1, ref t_k; DELTA and BOOT
  PLW_JK  : sliding 3-point OLS power-law window fit, ref t_k; jackknife over 20 walk batches
  EXP_JK  : CDT-style global fit d(t) = a + b exp(-t/c) to FWD points (inverse-variance weights); jackknife
  RAT_JK  : CDT-style global fit d(t) = a + b/(c + t) (Ambjorn-Jurkiewicz-Loll form); jackknife
  MLP     : Paper A MonoLP (p22amend8.e7_gated) + joint crossover test (p22amend9.e7j_decide); first --nlp datasets only
Every arm is scored against the EXACT POINTWISE d(t) at its own reference times (A's target) and against its own population target
(the same estimator applied to exact q). Simultaneous coverage = all window points inside the nominal 95% simultaneous band."""
import os, sys, time, json, hashlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import numpy as np, pandas as pd
import multiprocessing as mp
from scipy.optimize import curve_fit
import p22lib as L, p22amend as A, p22amend8 as A8, p22amend9 as A9

ARGS = sys.argv[1:]
SMOKE = "--smoke" in ARGS
def _arg(k, d): return type(d)(ARGS[ARGS.index(k) + 1]) if k in ARGS else d
NCPU = _arg("--ncpu", 12); ND = _arg("--nd", 3 if SMOKE else 200); NLP = _arg("--nlp", 2 if SMOKE else 40)
OUT = os.path.join(HERE, "t2_out" + ("_smoke" if SMOKE else "")); os.makedirs(OUT, exist_ok=True)
BUDGETS = (8, 32, 128)
CELLS = [("aniso2_w16", 256, (256, 16)), ("aniso2_w16", 512, (512, 16)),
         ("aniso3_w8", 128, (128, 8, 8)), ("aniso3_w8", 256, (256, 8, 8))]
NJK = 20; BBOOT = 200; NGAUSS = 20000


def cell(fam, Lv, dims, cid):
    g = L.Graph("torus", 0.5, dims=dims); N = g.N
    grid = L.make_grid(24, 34, 4096)
    q, d = g.exact(grid)
    ts = grid[: int(np.nonzero(N * q >= 4.5)[0].max()) + 1]          # A's generation cap
    J = int(np.argmin(N * g.exact(ts)[0] >= L.THR)) if (N * g.exact(ts)[0] < L.THR).any() else len(ts)
    dw = g.exact(ts[:J])[1]
    return dict(id=cid, fam=fam, L=Lv, dims=dims, graph=g, N=N, ts=ts, J=J, drop=float(dw.max() - dw.min()),
                q_exact=lambda t, g=g: g.exact(t)[0], d_exact=lambda t, g=g: g.exact(t)[1])


# ------------------------------------------------------------------ estimators on a log-P vector
def fd_rows(x, kind):
    """rows G (n x J) so that d = -2 G lnP; reference log-times."""
    J = len(x)
    if kind == "FWD":
        G = np.zeros((J - 1, J)); ref = 0.5 * (x[1:] + x[:-1])
        for k in range(J - 1):
            G[k, k + 1] = 1 / (x[k + 1] - x[k]); G[k, k] = -G[k, k + 1]
    else:
        G = np.zeros((J - 2, J)); ref = x[1:-1].copy()
        for k in range(1, J - 1):
            G[k - 1, k + 1] = 1 / (x[k + 1] - x[k - 1]); G[k - 1, k - 1] = -G[k - 1, k + 1]
    return G, ref


def plw_rows(x):
    J = len(x); G = np.zeros((J - 2, J))
    for k in range(1, J - 1):
        xi = x[k - 1:k + 2]; xb = xi.mean(); G[k - 1, k - 1:k + 2] = (xi - xb) / ((xi - xb) ** 2).sum()
    return G, x[1:-1].copy()


def f_exp(t, a, b, c): return a + b * np.exp(-t / c)
def f_rat(t, a, b, c): return a + b / (c + t)


def fit(model, t, y, s, tref):
    t = np.asarray(t, float)
    if model == "EXP":
        f, p0, bd = f_exp, (y[-1], y[0] - y[-1], np.sqrt(t[0] * t[-1])), ([-5, -10, 1.0], [10, 10, 1e5])
    else:
        f, p0, bd = f_rat, (y[-1], (y[0] - y[-1]) * t[0], t[0]), ([-5, -1e6, 0.0], [10, 1e6, 1e5])
    p0 = np.clip(p0, np.array(bd[0]) + 1e-6, np.array(bd[1]) - 1e-6)
    p, _ = curve_fit(f, t, y, p0=p0, sigma=s, bounds=bd, maxfev=20000)
    return f(np.asarray(tref, float), *p)


def gauss_c(cov, rng, n=NGAUSS):
    sd = np.sqrt(np.maximum(np.diag(cov), 1e-300)); R = cov / np.outer(sd, sd)
    w, V = np.linalg.eigh(R); Lm = V * np.sqrt(np.maximum(w, 0))
    Z = rng.standard_normal((n, len(sd))) @ Lm.T
    return float(np.quantile(np.abs(Z).max(1), 0.95)), sd


def sc(tag, dhat, se, c, dtrue, dpop):
    se = np.maximum(se, 1e-9); e = dhat - dtrue; ep = dhat - dpop
    return dict(est=tag, abstain=0, n=len(dhat), cov_simult=int((np.abs(e) <= c * se).all()), cov_point=float((np.abs(e) <= 1.96 * se).mean()),
                cov_pop_simult=int((np.abs(ep) <= c * se).all()), maxbias_pop=float(np.abs(dpop - dtrue).max()),
                hw=float(c * se.mean()), se_mean=float(se.mean()), max_err=float(np.abs(e).max()), maxz=float((np.abs(e) / se).max()),
                decl_drop=int(((dhat[1:] - dhat[0]) + c * np.sqrt(se[1:] ** 2 + se[0] ** 2) < -L.DELTA).any()))


def run_dataset(c, wpn, ds):
    ss = np.random.SeedSequence([22, 112526, c["id"], wpn, ds]); ch = ss.spawn(9); rg = [np.random.default_rng(s) for s in ch]
    ts, N, J = c["ts"], c["N"], c["J"]
    Cc, m = c["graph"].sample_blocks(rg[1], wpn * N, ts, L.NBLOCK); U = Cc / m
    nb = U.shape[0]; Wt = nb * m; floor = 0.5 / Wt
    base = dict(cell=c["id"], fam=c["fam"], L=c["L"], wpn=wpn, ds=ds, J=J)
    rows = []
    # (1) LocQuad, A's code, fixed window
    wl = A.window_len; A.window_len = (lambda *a, **k: J)
    try:
        r = A.est_E1b([U], m, ts, N, rg[6], dict(q_exact=c["q_exact"], d_exact=c["d_exact"]), 2, 1.0, 200, L.THR, "LQ")
    except Exception as ex:
        r = dict(est="LQ", abstain=1, why=repr(ex)[:80])
    finally:
        A.window_len = wl
    rows.append(dict(base, **{k: v for k, v in r.items() if np.isscalar(v)}))
    x = np.log(ts[:J].astype(float)); p = np.maximum(U.mean(0)[:J], floor); lp = np.log(p)
    lq = np.log(c["q_exact"](ts[:J]))
    Sig = np.cov(U[:, :J], rowvar=False) / nb / np.outer(p, p)                 # delta-method cov of ln P_hat
    Pb = np.maximum(L.boot_means([U], BBOOT, rg[2])[:, :J], floor); lPb = np.log(Pb)
    grp = np.arange(nb) % NJK
    lpj = np.stack([np.log(np.maximum(U[grp != g, :J].mean(0), floor)) for g in range(NJK)])
    # (2) finite differences + (3a) power-law window
    fdcache = {}
    for kind in ("FWD", "CEN", "PLW"):
        G, ref = plw_rows(x) if kind == "PLW" else fd_rows(x, kind)
        dhat = -2 * G @ lp; dtrue = c["d_exact"](np.exp(ref)); dpop = -2 * G @ lq
        if kind == "FWD": fdcache.update(G=G, ref=ref, dhat=dhat, cov=4 * G @ Sig @ G.T)
        if kind in ("FWD", "CEN"):
            cd, sd = gauss_c(4 * G @ Sig @ G.T, rg[3]); rows.append(dict(base, **sc(kind + "_DELTA", dhat, sd, cd, dtrue, dpop)))
            Db = -2 * lPb @ G.T; seb = np.maximum(Db.std(0, ddof=1), 1e-9); cb = float(np.quantile((np.abs(Db - dhat) / seb).max(1), 0.95))
            rows.append(dict(base, **sc(kind + "_BOOT", dhat, seb, cb, dtrue, dpop)))
        else:
            Dj = -2 * lpj @ G.T; covj = (NJK - 1) / NJK * ((Dj - Dj.mean(0)).T @ (Dj - Dj.mean(0)))
            cj, sdj = gauss_c(covj, rg[4]); rows.append(dict(base, **sc("PLW_JK", dhat, sdj, cj, dtrue, dpop)))
    # (3b) CDT-style global fits to FWD points, evaluated at the FWD reference times
    G, ref = fdcache["G"], fdcache["ref"]; tref = np.exp(ref); dtrue = c["d_exact"](tref)
    s0 = np.sqrt(np.maximum(np.diag(fdcache["cov"]), 1e-12))
    for model in ("EXP", "RAT"):
        try:
            dhat = fit(model, tref, fdcache["dhat"], s0, tref)
            dpop = fit(model, tref, -2 * G @ lq, s0, tref)
            Dj = np.stack([fit(model, tref, -2 * G @ lpj[g], s0, tref) for g in range(NJK)])
            covj = (NJK - 1) / NJK * ((Dj - Dj.mean(0)).T @ (Dj - Dj.mean(0)))
            cj, sdj = gauss_c(covj + 1e-14 * np.eye(len(tref)), rg[5])
            rows.append(dict(base, **sc(model + "_JK", dhat, sdj, cj, dtrue, dpop)))
        except Exception as ex:
            rows.append(dict(base, est=model + "_JK", abstain=1, why=repr(ex)[:80]))
    # (5) MonoLP (A's code; full grid as constraints, fixed window J)
    if ds < NLP:
        t0 = time.time()
        try:
            qhat, lo, hi, Ps, binfo = A8.make_box(U, m, rg[7])
            dmin, dmax, st, gi = A8.e7_gated(ts, lo, hi, N, list(range(J)))
            r = dict(base, est="MLP", abstain=int(st != 0))
            if st == 0:
                dt = c["d_exact"](ts[:J]); cov = (dt >= dmin[:J] - 1e-12) & (dt <= dmax[:J] + 1e-12)
                j = A9.e7j_decide(ts, lo, hi, N, J, gi["natoms"])
                r.update(cov_simult=int(cov.all()), cov_point=float(cov.mean()), hw=float(0.5 * (dmax[:J] - dmin[:J]).mean()),
                         decl_drop=int(j["drop"]) if j.get("drop") is not None else np.nan, j_infeasible=j["j_infeasible"])
            r["t_lp"] = time.time() - t0; rows.append(r)
        except Exception as ex:
            rows.append(dict(base, est="MLP", abstain=1, why=repr(ex)[:80]))
    return rows


CC = None


def worker(task):
    cid, wpn, lo, hi = task; out = []
    for ds in range(lo, hi):
        out += run_dataset(CC[cid], wpn, ds)
    return out


def exact_table(cc):
    """(4) exact route: grid secant targets vs pointwise d, and the cost of the exact computation."""
    rows = []
    for c in cc.values():
        g, ts, J = c["graph"], c["ts"], c["J"]
        x = np.log(ts[:J].astype(float)); lq = np.log(c["q_exact"](ts[:J]))
        for kind in ("FWD", "CEN", "PLW"):
            G, ref = plw_rows(x) if kind == "PLW" else fd_rows(x, kind)
            sec = -2 * G @ lq; dp = c["d_exact"](np.exp(ref))
            rows.append(dict(cell=c["id"], fam=c["fam"], L=c["L"], N=c["N"], kind=kind, max_abs_grid_bias=float(np.abs(sec - dp).max()),
                             mean_abs_grid_bias=float(np.abs(sec - dp).mean()), d_first=float(dp[0]), d_last=float(dp[-1])))
        # matrix-power (vector propagation from the origin; exact because tori are vertex-transitive) vs spectrum
        S = g.ssym(); v = np.zeros(c["N"]); v[0] = 1.0; t0 = time.time(); qmp = {}; tt = 0
        for t in ts[:J]:
            while tt < t: v = S @ v; tt += 1
            qmp[int(t)] = v[0]
        rows[-1].update(matpow_seconds=time.time() - t0, matpow_vs_spectrum_maxrel=float(max(abs(qmp[int(t)] / q - 1) for t, q in zip(ts[:J], c["q_exact"](ts[:J])))))
    return rows


def feasibility():
    """cost of the exact/spectrum route on a NON-vertex-transitive graph of size N: dense eigh, and trace by N propagations (measured, extrapolated)."""
    out = []
    rng = np.random.default_rng(7)
    for N in (512, 1024, 2048, 4096) if not SMOKE else (256,):
        g = L.rrg(N, 3, rng); M = g.ssym().toarray()
        t0 = time.time(); np.linalg.eigvalsh(M); te = time.time() - t0
        S = g.ssym(); V = np.eye(N)[:, :64]; t0 = time.time()
        for _ in range(1000): V = S @ V
        tp = (time.time() - t0) * N / 64
        out.append(dict(N=N, eigh_seconds=te, trace_by_propagation_T1000_seconds_extrap=tp))
    return out


def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    global CC
    t00 = time.time()
    CC = {i: cell(f, Lv, d, 900 + i) for i, (f, Lv, d) in enumerate(CELLS)}
    meta = [dict(id=c["id"], fam=c["fam"], L=c["L"], N=c["N"], J=c["J"], tlast=int(c["ts"][c["J"] - 1]), ngrid=len(c["ts"]), exact_drop=c["drop"]) for c in CC.values()]
    pd.DataFrame(meta).to_csv(os.path.join(OUT, "cells.csv"), index=False); print(meta, flush=True)
    json.dump(dict(runner_sha256=sha(__file__), frozen={f: sha(os.path.join(os.path.dirname(HERE), f)) for f in ("p22lib.py", "p22amend.py", "p22amend8.py", "p22amend9.py")},
                   ND=ND, NLP=NLP, BUDGETS=BUDGETS), open(os.path.join(OUT, "provenance.json"), "w"), indent=1)
    pd.DataFrame(exact_table(CC)).to_csv(os.path.join(OUT, "exact_grid_bias.csv"), index=False)
    pd.DataFrame(feasibility()).to_csv(os.path.join(OUT, "feasibility.csv"), index=False)
    step = 5 if not SMOKE else ND
    tasks = [(cid, w, a, min(a + step, ND)) for cid in CC for w in BUDGETS for a in range(0, ND, step)]
    tasks.sort(key=lambda t: -CC[t[0]]["N"] * t[1])
    rows = []
    with mp.get_context("fork").Pool(NCPU) as pool:
        for i, r in enumerate(pool.imap_unordered(worker, tasks)):
            rows += r
            if i % 10 == 0: print(time.strftime("%H:%M:%S"), f"{i+1}/{len(tasks)}", flush=True)
    df = pd.DataFrame(rows); df.to_csv(os.path.join(OUT, "rows.csv"), index=False)
    print("done", len(df), "rows", round(time.time() - t00), "s", flush=True)


if __name__ == "__main__":
    main()
