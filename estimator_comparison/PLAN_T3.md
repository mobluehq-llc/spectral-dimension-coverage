# estimator_comparison Task 3 — pre-registered follow-up (PLAN, written 2026-11-26 before the full runs)

Runner `t3_runner.py`, sha256 `49f762a679a5e1d130a6d1915d92fdde19f526272743caba264295eaab8cc64e`.
Frozen Paper A code imported unedited (p22lib a4517f3e…, p22amend f496087a…, p22amend8 6b0964bf…, p22amend9 57eaa31d…).
One compute server only, OMP_NUM_THREADS=1, 10 worker processes (+1 for arm 4). Sources: T2 (the T2 branch), the Gemini and ChatGPT
replies in an internal review folder.

**Disclosure.** Smoke runs (1–2 datasets per cell-budget, separate seeds are NOT used: smoke datasets are datasets 0–1 of the full
run) were done to check the code runs and time it. They showed: arm 1 LQ_A near 0% on all three grids, LQ_NF/LQ_DT higher on the
integer grid; arm 2 all arms near nominal at n≈24; arm 3 no arm declares a 0.27 drop at 32/128 walkers per node (hence the larger
budgets below). Two code changes followed the smoke (arm-3 budgets; grouped jackknife for the ensemble rational fit, for runtime).
Predictions are therefore not blind; the bars are fixed here before the full run.

## Arm 1 — grid and bandwidth floor (T2 tori C256×C16, C128×C8×C8)
Grids over the same t range [24, A-window end]: A (24·2^j ∪ 34·2^j), R11 (24·1.1^k rounded), INT (every integer t).
Budgets 8/32/128 wpn; 200 datasets (A, R11), 60 (INT). Arms: LQ_A (A's LocQuad, h ≥ 0.7 floor, CV), LQ_NF (same, floor removed:
h ∈ {0.1 … 4.0}), LQ_DT (derivative-tuned h: on A's own CV half only, split again, h minimising mean squared distance of the
smoother's slope on one sub-half to central differences of the other), FWD_DELTA (reference). Target: exact pointwise d at grid
times; simultaneous 95% coverage.
Bars: an arm HOLDS if coverage ≥ 90% at all budgets; DECLINES if 128 < 8 with non-overlapping CP intervals. The collapse is called
**floor-induced** on a grid if LQ_A declines and LQ_NF or LQ_DT holds; **grid-induced** if LQ_A holds on R11 or INT; **neither**
(intrinsic to smoothing at CV/derivative-tuned bandwidths) if LQ_A, LQ_NF and LQ_DT all fail to hold on all grids.

## Arm 2 — ensemble setting (percolation clusters)
Ensembles (largest cluster, site percolation, open boundaries): P2c 2D L=64 p=0.592746; P2s 2D L=40 p=0.70; P3c 3D L=20 p=0.3116;
P3s 3D L=14 p=0.45. Random-triangulation ensemble: CUT (not feasible in this budget). Per ensemble a pool of R=600 geometries with
exact eigendecomposition gives exact per-start return probabilities P_x(t). Sampling design: a dataset draws M ∈ {10, 40, 160}
geometries iid (with replacement) from the pool and, per geometry, either 8 uniform start nodes (S8) or the exact trace (TR).
Rows are iid with mean q̄(t) = pool mean of tr(S_g^t)/N_g, a completely monotone mixture; this iid-geometry design is what justifies
the bootstrap box (asymptotic, not A's exact binomial guarantee). 200 datasets per cell; MonoLP on the first 40.
Targets: d of the mean curve d_mean(t) = −2t q̄'/q̄ (exact from the pool), and the mean of per-geometry dimensions d̄_g(t); the gap
between them is reported. Arms: ALD_JK (adjacent log differences of the mean curve, delete-one-geometry jackknife, Gaussian max-t),
RAT_JK_RESEL (a+b/(c+t) to ALD points, fit start k∈{0,1,2} chosen by min χ²/dof, selection redone inside each delete-a-group
jackknife replicate, 20 groups), RAT_JK_FIXSEL (selection frozen), PERGEOM_MEAN (mean of per-geometry ALD, scored against d̄_g and
d_mean), MLP (A8.make_box with geometry rows + A8.e7_gated; one constraint detail withheld in this release, see REDACTION_NOTE.md).
Bars as arm 1 over M. Also report box coverage of q̄.

## Arm 3 — size and level (drop margin 0.25)
Tori (A's grid/window rules): null C256×C58 (exact drop 0.219, J=13), C384×C68 (0.240, J=14); alt C256×C56 (0.271), C384×C66 (0.286).
Budgets 128/1024/4096 wpn with 200/100/40 datasets. Declarations of a drop > 0.25: MLP joint test (A9.e7j_decide), LQ_A, FWD_BOOT,
CEN_BOOT (max-t change test in p22lib.score). Report false-declaration rate (null), power (alt), simultaneous coverage, width,
abstentions, runtime. Bar: a test is LEVEL-VALID if the CP upper bound of false declarations ≤ 10% in every null cell-budget.

## Arm 4 — scale (EXPLORATORY)
One 3D site-percolation largest cluster, L=140, p=0.45 (N ≈ 1.1e6). Matched 900 s single-core each: WALK (uniform-start sampled
walks), PROP (exact P_x(t) by sparse propagation from sampled starts), SLQ (Rademacher probes, 120-step Lanczos, full reorth.;
depth check vs 240). Report relative SE of q(t) and FWD d(t) per method, and the extrapolated cost of exact routes.
(C_1e5×C_16 is not used: a torus has a closed-form spectrum, so it cannot show where sampling is needed.)

Labels: arms 1–3 CONFIRMATORY for the bars above; everything else EXPLORATORY.

## Amendment 1 (2026-11-26 04:15 UTC, before any arm-3 result was read) — scope cut for runtime
The arm-3 run measured ~2.8 min per 2-dataset task at 4096 wpn on a loaded server (load ≈ 32), i.e. > 5 h for arm 3 alone. It was
stopped (by PID) after 21 of 680 tasks; no arm-3 rows were written or read. Runner amended only to accept `--nd3`
(sha256 `015f47a8dc2202c4eb84fa4eb0d2e4db453196888b36267dcc3b09457b6e707a`); arm 3 reruns with 128/1024/4096 wpn at
200/60/20 datasets per cell (seeds unchanged, so the datasets are a prefix of the planned ones). Bars unchanged; the CP intervals
at 1024 and 4096 are wider accordingly. Arms 1, 2 and 4 had already completed under the original sha 49f762a6….
