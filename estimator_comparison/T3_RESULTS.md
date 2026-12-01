# estimator_comparison Task 3 — RESULTS (arms 1–3 CONFIRMATORY for the bars in PLAN_T3.md; arm 4 and all "why" readings EXPLORATORY)

> **Errata (2026-11-30):** see REDACTION_NOTE.md; the paper and supplement supersede the figures below where they differ.

Plan + runner committed before the runs: 7cd6ba6 (sha 49f762a6…, arms 1, 2, 4), amendment 1 d0d64fc (sha 015f47a8…, arm 3
scope cut, written before any arm-3 result was read). One compute server, OMP_NUM_THREADS=1, 10+1 processes, server load 27–35 of 32 from
other work. Runtimes: arm 1 962 s, arm 2 1,225 s, arm 3 5,498 s (plus a 25 min aborted first attempt, `run_arm3_aborted.log`), arm 4 2,855 s.
Raw rows `t3_out/arm*_rows.csv`; scoring `t3_analyze.py` writes `t3_out/analysis.txt`. The plan's smoke disclosure applies.
**Scope cuts:** no random-triangulation ensemble; arm 3 ran 200/60/20 datasets at 128/1024/4096 wpn, not 200/100/40.

## Arm 1: how much of the smoother collapse comes from the grid or from the h ≥ 0.7 floor? (simultaneous coverage %, 2 tori pooled)
| grid (points in window) | LQ_A (A, floor) 8/32/128 | LQ_NF (no floor) | LQ_DT (derivative-tuned h) | FWD finite diff |
|---|---|---|---|---|
| A (12 / 9) | 28 / 6 / 0 DECLINES | 32 / 17 / 19 DECLINES | 37 / 26 / 25 DECLINES | 94 / 95 / 96 HOLDS |
| ratio 1.1 (41 / 30) | 18 / 0 / 0 DECLINES | 40 / 40 / 38 MIXED | 42 / 39 / 39 MIXED | 95 / 92 / 96 HOLDS |
| every integer t (1065 / 361) | 1 / 0 / 0 | **93 / 93 / 94 HOLDS** (CV picks h = 0.10) | 52 / 55 / 52 MIXED | 94 / 93 / 91 HOLDS |
n = 400 per entry (120 on the integer grid). Half-widths at 128 wpn, integer grid: LQ_NF 0.54, LQ_A 0.07, FWD 95 (unusable).
Registered reading: **floor-induced on the integer grid** (LQ_A fails, LQ_NF holds); **not grid-induced** (LQ_A fails on every grid);
on the two coarse grids no bandwidth rule holds. Plainly: the collapse is the floor, but removing the floor only helps when the
grid is dense enough for a bandwidth of ~0.1 in log t, and then the "smoother" is close to a local difference quotient with about
7x A's width. My derivative-tuned rule (minimise slope MSE against held-out differences) picks h ≈ 0.9 and still undercovers,
as an MSE-optimal bandwidth should: it trades bias for variance, and bias is what breaks coverage.

## Arm 2: ensemble setting (4 percolation ensembles, 600-geometry pools, coverage %, M = 10/40/160 geometries)
| arm | 8 sampled starts per geometry | exact trace per geometry |
|---|---|---|
| ALD (adjacent log differences), geometry jackknife | 84 / 91 / 95 MIXED | 88 / 94 / 95 MIXED |
| a+b/(c+t), window re-selected inside jackknife | 84 / 90 / 90 MIXED | 88 / 84 / **67 DECLINES** |
| a+b/(c+t), window frozen | 83 / 89 / 89 MIXED | 87 / 83 / **66 DECLINES** |
| mean of per-geometry ALD (vs its own target) | 85 / 91 / 91 MIXED | 88 / 94 / 95 MIXED |
| MonoLP on the mean curve | 100 / 100 / 100 HOLDS | 100 / 100 / 100 HOLDS |
n = 800 (MonoLP 160). MonoLP box coverage of q̄: 92.5 / 99.4 / 99.4 and 95.6 / 99.4 / 100. MonoLP half-width at M = 160: 0.39 / 0.15
(ALD 0.04 / 0.01). LP time 0.3 s.
- The CDT-style global fit declines again once noise is small (exact traces, M = 160), now on ensembles: the same fixed-bias
  mechanism as in T2. Redoing window selection inside the resampling changes nothing (66.6 vs 65.5%); the bias is in the form.
- Adjacent differences undercover at small M (84–88% at M = 10): a delete-one jackknife with 10 configurations is too few.
- **d of the mean curve vs mean of per-geometry d:** they differ by at most 0.005–0.015 here (`arm2_cells.csv`). That is invisible at
  M ≤ 40 but not at M = 160 with exact traces: the mean-of-dimensions band covers d_mean in only 88%, and the mean-curve band covers
  d̄_g in 87%. They are different targets; a paper must say which one it reports.
- **Sampling design that justifies the box:** geometries iid from the ensemble (here: with replacement from a fixed pool, so exactly
  iid) and start nodes iid uniform within each geometry. Then the per-geometry rows are iid with mean q̄(t), a completely monotone
  mixture, and the bootstrap max-t box is asymptotically valid. A's exact binomial guarantee does **not** carry over (rows are
  not Bernoulli counts); at M = 10 the box covered q̄ only 92.5% (nominal 97.5%), though the d band still covered 100%. One
  ensemble constraint detail is withheld in this release (see REDACTION_NOTE.md).
- Limitation: these windows are short (8–13 grid points) and d moves little in them (e.g. 1.16→1.17 at 2D criticality, 1.44→1.76
  for 3D supercritical), so arm 2 tests coverage, not crossover detection.

## Arm 3: size and level for drops just below and just above 0.25 (MonoLP joint test and max-t change tests)
Cells: null drop 0.219 (C256×C58) and 0.240 (C384×C68); alt 0.271 (C256×C56) and 0.286 (C384×C66); windows of 13–14 points to
t = 1536–2176. **False declarations: 0 in every null cell-budget for every arm, except FWD 2/200 (1.0%) at 128 wpn.**
**Power: 0 for every arm at every budget, including 4096 walkers per node (~1e8 walkers).**
| arm | half-width at 128 / 1024 / 4096 wpn | coverage (alt cells, 4096) | abstain | time/dataset |
|---|---|---|---|---|
| MonoLP | 0.34–0.40 / 0.16–0.18 / 0.09–0.11 | 100% | 0–5% (C384 cells) | 0.9–1.7 s |
| CEN, bootstrap max-t | 0.15–0.17 / 0.05–0.06 / 0.03 | 90–95% | 0 | 3 ms |
| FWD, bootstrap max-t | 0.29–0.35 / 0.10–0.12 / 0.05–0.06 | 90% | 0 | 3 ms |
| LQ_A | 0.05–0.06 / 0.02 / 0.01 | 0% | 0 | 4 ms |
Registered verdict LEVEL-VALID: **not met for any arm, formally** — with 0 declarations the CP upper bound is 1.8% at n = 200 but
6.0% and 16.8% at the cut n = 60 and 20, above the 10% bar. That failure is the scope cut, not an observed false declaration.
Two findings matter more than the bar:
1. The certified test cannot tell 0.27 from 0.24 at these budgets: its smallest upper bound on the drop (minU) averaged −0.09 to
   −0.11 at 4096 wpn, and it must reach −0.25. Margins of a few hundredths need far more data than A's examples.
2. The finite-difference tests are not testing the same quantity: their reference times (midpoints / interior points) see an exact
   drop of only 0.05–0.08 in these windows, because most of the 0.22–0.29 drop lies between the last two grid points. A drop test
   built on differences silently tests a smaller drop than the pointwise one. (Reading added after the run.)

## Arm 4: scale, one 3D percolation cluster N = 1,174,514 (L = 140, p = 0.45), 900 s single core each (EXPLORATORY)
| method | units in 900 s | relative SE of q(t) at t = 24 / 192 / 768 |
|---|---|---|
| sampled walks (uniform starts) | 56.3 M walkers | 0.06% / 0.16% / 0.40% |
| sparse propagation, exact P_x(t) from sampled starts | 288 starts | 3.2% / 5.2% / 5.4% |
| stochastic Lanczos quadrature (Rademacher, m = 120) | 145 probes | **0.03% / 0.09% / 0.20%** |
The three agree within their errors except PROP at small t (biased low by ~5% at t = 24, i.e. ~1.5 SE, from very heterogeneous
start nodes). Lanczos depth is not a concern (m = 120 vs 240 differ by 9e-14). Exact routes: dense eigh ~2 years and 11 TB;
trace by N propagations ~82 days. So at N ~ 1e6 the exact route is gone and **every** method is a sampling method. SLQ needs
about 4x less runtime than walks for the same SE, and both beat exact per-start propagation by ~30x in SE. SLQ probe values are
iid, so A's box applies to them with a bootstrap (not binomial) guarantee, as in arm 2.

## Plain summary
- Remove A's bandwidth floor and use every integer time, and the smoother covers (93–94%), but only by becoming nearly a
  difference quotient, 7x wider. On A's own grid nothing rescues it. the referee is right that it is the smoother; the floor is the
  specific part, and it cannot be removed on a coarse grid.
- In an ensemble (CDT/EDT practice) the global a+b/(c+t) fit collapses as data grow (88→67%), even with window selection redone
  inside the jackknife. Adjacent differences are near nominal once there are 40+ configurations. MonoLP stays at 100% but is 10x wider.
- d of the mean curve and the mean of per-geometry dimensions are different targets; the gap is small here but detectable.
- Near the 0.25 margin no method, certified or not, could detect a 0.27–0.29 drop even with 1e8 walkers; none falsely declared a
  0.22–0.24 one. Certification costs power near the threshold.
- At a million nodes there is no exact route; SLQ is the efficient estimator of the trace and is where a box like A's belongs.
