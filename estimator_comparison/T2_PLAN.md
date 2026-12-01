# estimator_comparison Task 2 — pre-registered estimator test (PLAN, written 2026-11-25 before the full run)

Runner `t2_estimators.py`, sha256 `489599336f9c5ff081f01d2dbc8359a62a7cedd978c93ab5d11879015c2b141e`.
Frozen Paper A code imported unedited: p22lib a4517f3e…, p22amend f496087a…, p22amend8 6b0964bf…, p22amend9 57eaa31d….
Run on one compute server only, OMP_NUM_THREADS=1, 12 processes.

**Disclosure.** Before this plan was written, one smoke run (3 datasets per cell-budget, MonoLP on 2) was done on that server to
check the code runs. Its seeds are the seeds of datasets 0–2 of the full run, so those 36 of 2400 datasets were seen. The smoke
showed LQ at 0–8% and FD near 100% coverage, and the global fits below 50%. The predictions below were written after seeing that
(n = 12 per estimator-budget), so they are not blind; the bars are what makes the test, and they were set before the full run.

## What is tested
An external referee's critique (2026-11-25), paraphrased: the undercoverage may be a property of the smoothing estimator rather than of inference from sampled walks. [Name and verbatim quote redacted 2026-11-30; see ../estimator_comparison/REDACTION_NOTE.md.]
benchmark, whose bias at the crossover remains fixed while the statistical error decreases … not the way the spectral dimension
is usually determined in practice, where it is typically obtained from the spectrum or from exact return probabilities."
Implied claims: (a) the undercoverage is specific to the smoother; (b) practitioners' estimators avoid it; (c) the exact route
(spectrum / exact return probabilities) makes the inference problem disappear.

## Design
Cells (A's families, realised crossovers, fixed windows = grid times with exact N q >= 6, A's grid 24·2^j ∪ 34·2^j, generation cap
N q >= 4.5): C256×C16, C512×C16 (2D→1D); C128×C8×C8, C256×C8×C8 (3D→1D). Budgets 8, 32, 128 walkers per node; 200 datasets per
cell-budget (2400); A's exact multinomial torus sampler, 200 walker blocks; seeds SeedSequence([22,112526,cell,wpn,ds]).
Arms on the same walkers: (1) LQ = A's LocQuad (reproduction); (2) FWD and CEN finite-difference log-derivatives of sampled P, no
smoothing, errors by delta method (Gaussian max-t on the block covariance) and block bootstrap (B=200, max-t); (3) PLW 3-point
sliding power-law window fit, and CDT-style global fits d = a + b e^{-t/c} (EXP) and d = a + b/(c+t) (RAT) to the FWD points,
jackknife over 20 walk batches with a Gaussian max-t band; (4) exact: secant of exact q on the grid vs exact pointwise d
(grid-discretisation bias), and matrix-power return probability vs spectrum, with cost; (5) MonoLP (A8.e7_gated) and the joint
crossover test (A9.e7j_decide) on the first 40 datasets per cell-budget.
Primary target: exact pointwise d at each arm's own reference times (A's target). Secondary: the arm's own population target
(same arm on exact q). Endpoint: nominal-95% simultaneous coverage pooled over the 4 cells (800 datasets per budget; 160 for MLP),
Clopper–Pearson 95%. Failed fits count as misses (reported also separately).

## Bars (per arm, pooled)
- DECLINES: coverage at 128 < coverage at 8 with non-overlapping CP intervals.
- HOLDS: coverage >= 90% at all three budgets and no DECLINE.
- Otherwise MIXED.
- Claim (a) "specific to the smoother" is SUPPORTED if LQ DECLINES and every unsmoothed local arm (FWD_*, CEN_*, PLW_JK) HOLDS;
  CONTRADICTED if any unsmoothed local arm DECLINES; else UNRESOLVED.
- Claim (b) "practitioner estimators avoid it" is SUPPORTED if all of FWD_*, CEN_*, PLW_JK, EXP_JK, RAT_JK HOLD; CONTRADICTED for the
  global fits if EXP_JK or RAT_JK DECLINES or is below 80% at 128.
- Reproduction passes if LQ DECLINES and LQ at 128 < 20%.

## Predictions (stated, not blind, see disclosure)
P1 LQ reproduces (DECLINES, 128 < 20%). P2 FWD/CEN/PLW HOLD at these budgets because their grid bias (exact, budget-free; FWD ≤ 0.012,
CEN/PLW ≤ 0.05 from the exact table) is far below their se; they are wide, so their drop-detection power is lower than LQ's. P3 EXP and
RAT are misspecified through the crossover and DECLINE (fixed misfit bias, shrinking jackknife error): the same mechanism as LQ.
P4 the unsmoothed arms keep their bias but would undercover only at budgets where se < bias; extrapolating se ∝ wpn^{-1/2}, report the
wpn at which max grid bias = se. P5 MonoLP covers >= 95% at all budgets. P6 matrix-power q equals the spectrum to < 1e-10 relative.

## Feasibility (reported)
Dense eigh time at N = 512–4096 (random 3-regular graph) and the extrapolated cost of an exact trace by N vector propagations to t = 1000.
