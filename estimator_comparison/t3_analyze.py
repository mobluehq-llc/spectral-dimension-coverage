#!/usr/bin/env python3
"""estimator_comparison T3 scoring (bars in PLAN_T3.md). Reads t3_out/arm*_rows.csv, prints tables."""
import os, json, numpy as np, pandas as pd
from scipy.stats import beta
O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "t3_out")
def cp(k, n):
    return (0.0 if k == 0 else beta.ppf(0.025, k, n - k + 1)) * 100, (1.0 if k == n else beta.ppf(0.975, k + 1, n - k)) * 100
def cov(s):
    s = s.fillna(0).astype(int); k, n = int(s.sum()), len(s); lo, hi = cp(k, n); return 100 * k / n, lo, hi, n
def verdict(tab):
    keys = sorted(tab); a, b = tab[keys[0]], tab[keys[-1]]
    if b[2] < a[1]: return "DECLINES"
    return "HOLDS" if all(tab[k][0] >= 90 for k in keys) else "MIXED"
pd.set_option("display.width", 220)
if os.path.exists(f"{O}/arm1_rows.csv"):
    d = pd.read_csv(f"{O}/arm1_rows.csv"); cells = pd.read_csv(f"{O}/arm1_cells.csv").set_index("id")
    print("== ARM 1: simultaneous coverage %, pooled over the two tori (abstain = miss)")
    for g in ("A", "R11", "INT"):
        for e in ("LQ_A", "LQ_NF", "LQ_DT", "FWD_DELTA"):
            x = d[(d.grid == g) & (d.est == e)]; tab = {w: cov(x[x.wpn == w].cov_simult) for w in (8, 32, 128)}
            print(f"{g:4s} {e:10s}", "  ".join(f"{w}:{t[0]:5.1f} [{t[1]:4.1f},{t[2]:5.1f}] n={t[3]}" for w, t in tab.items()), verdict(tab),
                  f"h={x.h.mean():.2f}" if "h" in x and x.h.notna().any() else "", f"hw128={x[x.wpn==128].hw.mean():.3f}", f"abst={x.abstain.mean():.3f}")
    print(d.groupby(["grid", "est"])[["t_est", "t_sample"]].mean().round(3).to_string())
if os.path.exists(f"{O}/arm2_rows.csv"):
    d = pd.read_csv(f"{O}/arm2_rows.csv"); print("\n== ARM 2 cells"); print(pd.read_csv(f"{O}/arm2_cells.csv").round(4).to_string())
    print("== ARM 2: simultaneous coverage %, pooled over 4 ensembles")
    for des in ("S8", "TR"):
        for e in ("ALD_JK", "RAT_JK_RESEL", "RAT_JK_FIXSEL", "PERGEOM_MEAN", "MLP"):
            x = d[(d.design == des) & (d.est == e)]; tab = {M: cov(x[x.M == M].cov_simult) for M in (10, 40, 160)}
            extra = ""
            if e == "ALD_JK": extra = "vs dbar_g: " + " ".join(f"{100*x[x.M==M].cov_simult_dbar.mean():.1f}" for M in (10, 40, 160))
            if e == "PERGEOM_MEAN": extra = "vs d_mean: " + " ".join(f"{100*x[x.M==M].cov_simult_dmean.mean():.1f}" for M in (10, 40, 160))
            if e == "MLP": extra = "box_cov: " + " ".join(f"{100*x[x.M==M].box_cov.mean():.1f}" for M in (10, 40, 160)) + f" t_lp={x.t_lp.mean():.2f}"
            print(f"{des} {e:14s}", "  ".join(f"M{M}:{t[0]:5.1f} [{t[1]:4.1f},{t[2]:5.1f}] n={t[3]}" for M, t in tab.items()), verdict(tab),
                  f"hw160={x[x.M==160].hw.mean():.3f}", extra)
    print(d.groupby(["cell", "est"]).cov_simult.mean().unstack().round(3).to_string())
if os.path.exists(f"{O}/arm3_rows.csv"):
    d = pd.read_csv(f"{O}/arm3_rows.csv", keep_default_na=False, na_values=[""]); print("\n== ARM 3 cells"); print(pd.read_csv(f"{O}/arm3_cells.csv", keep_default_na=False).to_string())
    print("== ARM 3: declaration rate % of a drop > 0.25 [CP], coverage %, width, abstain, runtime s")
    for (kind, dims, w, e), x in d.groupby(["kind", "dims", "wpn", "est"]):
        k = int(x.decl_neg.fillna(0).sum()); n = len(x); lo, hi = cp(k, n)
        print(f"{kind:4s} {dims:10s} wpn={w:5d} {e:9s} decl={100*k/n:5.1f} [{lo:4.1f},{hi:5.1f}] n={n:3d} cov={100*x.cov_simult.fillna(0).mean():5.1f} "
              f"hw={x.hw.mean():.3f} abst={x.abstain.mean():.3f} t={x.t_est.mean():.3f}")
    nul = d[d.kind == "null"]
    for e, x in nul.groupby("est"):
        ok = all(cp(int(y.decl_neg.fillna(0).sum()), len(y))[1] <= 10 for _, y in x.groupby(["dims", "wpn"]))
        print(f"LEVEL-VALID {e}: {ok}")
if os.path.exists(f"{O}/arm4_rows.csv"):
    d = pd.read_csv(f"{O}/arm4_rows.csv"); print("\n== ARM 4"); print(json.dumps(json.load(open(f"{O}/arm4_meta.json")), indent=0)[:900])
    print(d.pivot(index="t", columns="method", values="rel_se").round(5).to_string())
    print(d.pivot(index="t", columns="method", values="q").to_string())
    print(d.groupby("method")[["seconds", "units"]].first().to_string())
