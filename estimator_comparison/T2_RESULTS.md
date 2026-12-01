# estimator_comparison Task 2 — RESULTS (CONFIRMATORY for the bars in T2_PLAN.md; P4 extrapolation and feasibility EXPLORATORY)

Plan + runner committed and pushed in 9e5a995 before the run (runner sha256 48959933…, matches `t2_out/provenance.json`).
Run on one compute server, 12 processes, OMP_NUM_THREADS=1, 558 s, 19,680 rows (`t2_out/rows.csv`; scoring `t2_analyze.py`, output
`t2_out/analysis.txt`, `t2_out/summary.csv`). Disclosure from the plan applies: a 3-dataset smoke had been seen.
Cells: C256×C16, C512×C16, C128×C8×C8, C256×C8×C8; 200 datasets each; fixed exact windows. MLP on 40 per cell.

## Simultaneous coverage of the exact pointwise d(t), nominal 95%, pooled (n = 800 per budget; MLP 160)
| arm | 8 wpn | 32 | 128 | own population target (8/32/128) | drop power at 128 | verdict |
|---|---|---|---|---|---|---|
| LQ (A's smoother, reproduction) | 17.2 | 4.0 | 0.0 | 94.0 / 92.6 / 92.8 | — | DECLINES |
| FWD finite diff, delta | 93.6 | 95.5 | 94.1 | 93.6 / 95.5 / 94.1 | 99.6 | HOLDS |
| FWD finite diff, bootstrap | 93.6 | 95.4 | 93.8 | | 99.9 | HOLDS |
| CEN finite diff, delta | 93.8 | 94.5 | 91.8 | 93.5 / 94.4 / 95.6 | 100 | HOLDS |
| CEN finite diff, bootstrap | 93.1 | 93.6 | 90.2 | 92.9 / 94.0 / 94.2 | 100 | HOLDS |
| PLW 3-point window fit, jackknife | 87.6 | 89.0 | 87.9 | 87.9 / 89.4 / 91.1 | 100 | MIXED (flat, < 90) |
| CDT fit a+b·e^{-t/c}, jackknife | 47.9 | 18.2 | 0.5 | 85.2 / 89.9 / 89.1 | 100 | DECLINES |
| CDT fit a+b/(c+t), jackknife | 27.0 | 3.8 | 0.0 | 86.8 / 88.0 / 90.2 | 100 | DECLINES |
| MonoLP (A) | 100 | 98.8 | 99.4 | — | 62.9 (joint test) | HOLDS |
CP intervals in `summary.csv`. No fit failed. Drop power at 8 wpn: FWD 42%, CEN 77%, PLW 80%.

Registered verdicts: reproduction PASS. Claim (a) "specific to the smoother": UNRESOLVED by the literal rule (PLW is MIXED:
flat at 88–89%, not declining); no unsmoothed local arm declines. Claim (b) "practitioners' estimators avoid it": CONTRADICTED for
the global functional fits (both decline to ~0%), supported for raw finite differences.

## Exact route (4)
Matrix-power return probability equals the spectrum to ≤ 1.2e-13 relative (0.01–0.06 s per cell): the target is well defined and
exactly computable here. Grid-discretisation bias of the secant vs the pointwise d(t), max over window: FWD 0.006 (2D→1D) / 0.012
(3D→1D); CEN and PLW 0.026 / 0.047. It is budget-free, so the unsmoothed arms will also undercover once se falls below it:
extrapolating se ∝ wpn^{-1/2} (EXPLORATORY) that happens near 400–1,400 wpn for CEN/PLW and 3×10^4–9×10^4 wpn for FWD.
Each is unbiased for its own secant target; the mechanism is the same as LQ's, only smaller.
Feasibility (non-vertex-transitive random 3-regular, one core): dense eigh N=512 0.008 s, 1024 0.04 s, 2048 0.26 s, 4096 2.7 s
(O(N^3): ~1 h near N≈60k, memory 8N² bytes ≈ 29 GB). Exact trace by N propagations to t=1000: 0.2 s → 15 s from N=512 → 4096 (O(N²T)).

## Plain verdict: the referee is PARTLY RIGHT
- Right: the collapse is a property of the estimator's fixed bias, not of walker inference as such. The plain finite-difference
  log-derivative of the same sampled P(t), with delta or bootstrap errors, keeps ~91–95% at every budget with near-full power at 128 wpn.
  And where the spectrum or exact P(t) is available (any graph we can store up to tens of thousands of nodes) there is no noise
  and no coverage problem at all.
- Not right as a blanket statement: the CDT-style practice of fitting a global functional form to d_s(t) collapses exactly like the
  smoother (48→18→0.5% and 27→4→0%), because the form is misspecified through a real crossover. The unsmoothed differences also carry
  a fixed grid bias and lose coverage at large enough budgets. The issue is any fixed-bias estimator, of which smoothing and global
  fits are two common cases.
- Our paper overstated the generality: its title and page 1 imply walker-based d_s(t) inference fails as walkers grow; that is true of
  the smoother (and of global fits) but not of the simplest estimator.

## What page 1 of A should say (proposal, not applied)
State the regime: noisy return probabilities (walk sampling on graphs too large for spectra, or ensemble-averaged returns). Say the
exact/spectrum route makes the question moot where feasible. Recast the headline: undercoverage is the expected fixed-bias property
(as the referee says), shown for a smoothing band and for global functional fits of d_s(t) as used in CDT-style analyses; an unsmoothed
finite difference keeps nominal coverage at these budgets at the cost of width, and its own grid bias bounds the budget at which it
would fail. Consider retitling away from "More walkers, worse error bars" as a general claim.
