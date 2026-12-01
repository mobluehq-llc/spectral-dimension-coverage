# Redaction note (2026-11-30)

This folder holds the estimator comparison (T2) and the follow-up arms (T3) of paper A, v1.3. Before release, three kinds of edit were made to the files as committed in the author's private repository. No number, table or result changed.

1. **A person's name and a verbatim quote were removed.** The T2 study was prompted by a critique an external researcher sent privately on 2026-11-25. His name and the quoted wording are replaced by "the referee" and a one-line paraphrase in T2_PLAN.md, T2_RESULTS.md, PRACTICE_SURVEY.md, PLAN_T3.md and T3_RESULTS.md, and in the docstrings of the scripts. The folder was renamed to `estimator_comparison/`, and internal branch, folder and machine names in the text were generalised.

2. **One constraint detail of the ensemble arm (T3 arm 2, MonoLP on the mean curve) is withheld in this release.** It will be published in a later release. In `t3_runner.py` the line that sets it calls `ENSEMBLE_STATIONARY_N`, which raises an error in this copy. The same detail is replaced by a pointer to this note in `PLAN_T3.md` (a registered plan, so its hash differs from the registered one) and in `T3_RESULTS.md`. The stored arm-2 outputs in `t3_out/` are the original, unedited results. Only that one MonoLP column of arm 2 cannot be regenerated from this copy; every other arm and estimator can.

3. **The script hashes therefore differ from the registered ones.** The registered hashes of the unedited runners, quoted in the plans and the supplement, are:
   - `t2_estimators.py`: 489599336f9c5ff081f01d2dbc8359a62a7cedd978c93ab5d11879015c2b141e
   - `t3_runner.py`: 015f47a8dc2202c4eb84fa4eb0d2e4db453196888b36267dcc3b09457b6e707a
   - `t3_analyze.py`: 72a78829086ef8fc0d7c99c491265d3d47c0d59fc841314a9cf3554c7536c14e

   The unedited files are at commit 7be3063 (T3) and c8d743e (T2) of the author's private repository. They can be made available to a reviewer on request.

The hashes of the shipped, edited copies are:
- `t2_estimators.py`: 3e2f9982c49ebe24d750d47f5067709654ee71fca66150391163ad4fbefccaf3
- `t3_runner.py`: 9e44f42c8b0b99ff2087acc02ec4b6a8f04894f7e49acc1d193b9e8c966b457c
- `t3_analyze.py`: 2706047cd40207d66b2154434ce715972fc0b5b0a84268b3f62c185394eb248c

## Errata to T3_RESULTS.md (the paper's figures supersede it)
- **Arm 3 level bar:** 6.0% at 60 datasets is BELOW the 10% bar; only the 20-dataset cells (16.8%) fail.
- **Difference contrasts:** they are 0.05-0.08 for central (CEN) and 0.12-0.16 for forward (FWD) differences, not 0.05-0.08 for both.
- **Ensemble width:** the MonoLP band is 9-13 times wider than adjacent differences at M=160, not "10x".
- **Pooled ensemble decline:** it comes from one ensemble (P2c); see the supplement, Sec. S8.
