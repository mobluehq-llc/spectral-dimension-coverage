#!/usr/bin/env python3
"""Score t2_out/rows.csv against the bars in T2_PLAN.md. Prints the verdict table (pasted into T2_RESULTS.md)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import numpy as np, pandas as pd
from p22lib import cp
O = os.path.join(HERE, "t2_out"); d = pd.read_csv(os.path.join(O, "rows.csv"))
d["cov_simult"] = d["cov_simult"].fillna(0)            # failed fit / abstention = miss
out = []
for (e, w), g in d.groupby(["est", "wpn"]):
    k, n = int(g.cov_simult.sum()), len(g); lo, hi = cp(k, n)
    out.append(dict(est=e, wpn=w, n=n, fail=int(g.abstain.sum()), cov=100 * k / n, lo=100 * lo, hi=100 * hi,
                    cov_pop=100 * g.cov_pop_simult.mean() if "cov_pop_simult" in g else np.nan, hw=g.hw.median(), se=g.se_mean.median() if "se_mean" in g else np.nan,
                    power=100 * g.decl_drop.mean() if "decl_drop" in g else np.nan))
T = pd.DataFrame(out); T.to_csv(os.path.join(O, "summary.csv"), index=False)
print(T.round(1).to_string(index=False))
ver = {}
for e, g in T.groupby("est"):
    g = g.set_index("wpn"); dec = g.loc[128, "hi"] < g.loc[8, "lo"]
    ver[e] = "DECLINES" if dec else ("HOLDS" if (g["cov"] >= 90).all() else "MIXED")
print("\nverdicts:", ver)
loc = ["FWD_DELTA", "FWD_BOOT", "CEN_DELTA", "CEN_BOOT", "PLW_JK"]
a = "SUPPORTED" if ver["LQ"] == "DECLINES" and all(ver[x] == "HOLDS" for x in loc) else ("CONTRADICTED" if any(ver[x] == "DECLINES" for x in loc) else "UNRESOLVED")
glob = ["EXP_JK", "RAT_JK"]; c128 = T[T.wpn == 128].set_index("est")["cov"]
b = "SUPPORTED" if all(ver[x] == "HOLDS" for x in loc + glob) else ("CONTRADICTED (global fits)" if any(ver[x] == "DECLINES" or c128[x] < 80 for x in glob) else "UNRESOLVED")
rep = ver["LQ"] == "DECLINES" and c128["LQ"] < 20
print("claim (a):", a, "| claim (b):", b, "| reproduction:", "PASS" if rep else "FAIL")
# P4: per cell, se at wpn 128 vs exact grid bias, extrapolated budget where bias = se (se ∝ wpn^-1/2)
eb = pd.read_csv(os.path.join(O, "exact_grid_bias.csv"))
for kind, est in (("FWD", "FWD_DELTA"), ("CEN", "CEN_DELTA"), ("PLW", "PLW_JK")):
    for cid, g in d[(d.est == est) & (d.wpn == 128)].groupby("cell"):
        b_ = float(eb[(eb.cell == cid) & (eb.kind == kind)].max_abs_grid_bias.iloc[0]); se = g.se_mean.median()
        print(f"P4 {est} cell {cid}: grid bias {b_:.4f}, median mean-se at 128 {se:.3f}, wpn where se = bias ~ {128 * (se / b_) ** 2:.3g}")
print(eb.to_string(index=False)); print(pd.read_csv(os.path.join(O, "feasibility.csv")).to_string(index=False))
m = d[d.est == "MLP"]; print("MLP t_lp median s:", m.t_lp.median())
