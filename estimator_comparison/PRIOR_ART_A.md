# PRIOR_ART_A.md — Task P: prior art for A's MonoLP and crossover test, plus survey check (2026-11-25)

Scope: Paper A (p22, v18). This builds on `../PRIORART_MONOLP.md`, which records full-text readings of
2408.11766 and 2606.09791 made on 11-24. This pass re-opened both abstract pages on 11-25. The earlier full-text
labels still stand. Nothing here was sent outward. Searches used Crossref, the arXiv API and web search.

## 1. The two named papers

**Lawrence, "Model-free spectral reconstruction via Lagrange duality", arXiv:2408.11766.**
- *What it does:* it treats a Euclidean correlator as an integral of a positive spectral density. The data constraint is a
  Mahalanobis (chi^2-type) bound, with the threshold set by a bootstrap. It bounds *linear* functionals (integrals) of rho,
  i.e. smeared spectral densities and smeared real-time evolution, via Lagrange duality.
- *How close it is to MonoLP:* the skeleton is the same, namely positivity plus a data-compatible region plus min/max of a
  functional. The differences are these:
  (a) A's target, d(t) = 2t * int s e^{-st} dnu / int e^{-st} dnu, is a *ratio*, so A needs a Charnes-Cooper transform.
  (b) A's region is a box built from walker counts, not a Gaussian ellipsoid.
  (c) Lawrence has no crossover or change test.
  (d) Lawrence works on lattice correlators, not graph return probabilities.
- *What A must do:* cite it as the method source. A should say "adapts", never "introduces", positivity-constrained bounds.

**Mutzel and Tilloy, "Certified spectral functions from lattice Monte Carlo data", arXiv:2606.09791.**
- *What it does:* it takes the same problem as Lawrence and relaxes the dual into a convergent hierarchy of finite SDPs.
  This gives rigorous (certified) bounds even when the relaxation is not tight, and an infeasibility certificate
  flags implausible data. It covers linear functionals only and assumes reflection positivity and Gaussian errors.
- *How close it is to MonoLP:* this is the closest work on the "certified" side. MonoLP's outer relaxation, which guards
  against discretisation shortening the interval, plays the role of their certified relaxation. Their
  infeasibility certificate corresponds to MonoLP's "no band" outcome. The differences are the same as (a) to (d) above.
- *What A must do:* cite it for certified relaxation and for the infeasibility flag. A may not claim that certification or
  the empty-set warning is new.

## 2. Closer or adjacent work found

| Work | Relation to A |
|---|---|
| Stark, JGR 97 (1992), "strict bounds" | General construction: functional bounds over a constrained model class, with a finite outer relaxation. This **subsumes** the method in its linear form. Full text was not opened (paywalled). |
| O'Leary and Rust, SIAM J Sci Stat Comput 7 (1986) | Confidence intervals for linear functionals under inequality constraints. Adjacent. |
| Lehner, arXiv:2611.24374 (Nov 2026) | Positivity plus a delta-chi^2 region, linear functionals, **with coverage tests**. This is the closest work on validation. It also uses effective-mass-type positivity inequalities. A must cite it. A's coverage study is not new as a practice, only for this target. |
| Abbott et al., "Causal Bootstrap", arXiv:2605.20509 / PRD 10.1103/m9kj-y6t3 | Rigorous bounds on smeared observables over positive spectral densities, using an uncertainty ellipsoid. Adjacent and subsumes the linear case. |
| Lattice effective mass m_eff(t) = -d ln C/dt | For a positive measure, C is completely monotone, so ln C is convex and m_eff is non-increasing. A's d(t) is 2t * m_eff(t) in continuous form. This is folklore, so A's convexity bracket (E8) must not be claimed as new. **No paper was found that bounds m_eff(t), or the change m_eff(t1) - t-weighted m_eff(t2), by an LP over positive measures with a joint change test.** |
| Completely monotone (CM) regression / estimation | Balabdaoui and de Fournas-Labrosse (least-squares CM pmf) and the k-monotone density literature (Balabdaoui, Wellner) give estimation and consistency results. The monotone-regression CI literature (e.g. arXiv:2303.17988, 1407.3491, 1806.01928) covers monotone, not CM, functions, and shows that the naive bootstrap is inconsistent there. **No CM-regression confidence set for a derivative-ratio functional was found.** A should cite Bernstein's theorem plus the Balabdaoui line as the shape-constraint context. |
| Stieltjes / Hausdorff moment bounds (Chebyshev-Markov-Krein extremal bounds; Hankel positivity) | These are classical bounds on functionals given finitely many exact moments. A's data are Laplace-transform values (a "truncated Stieltjes-type" problem in s), and they come with noise. Adjacent: A's LP is a discretised, noisy version of a Markov-Krein extremal problem. A should mention the classical exact-data bound as the noiseless limit. No noisy-count version with a ratio target was found. |

Not found, given the search cap (so "none found", not "none exists"): any prior paper that (i) builds a confidence
set for the log-derivative of a graph return probability, or for its change between two times, from sampled walker counts,
or that (ii) uses such a set to certify a crossover (a drop above or below a threshold) with abstention.

## 3. What A may claim

- **Not new:** positivity-constrained LP/SDP enclosure; outer (certified) relaxation; the infeasibility "no band" flag;
  coverage-testing such bounds; convexity of ln C.
- **New, as far as the search found:** (1) the *target*, a ratio functional (the spectral dimension, 2t times the
  effective mass) and its two-time change, handled by Charnes-Cooper; (2) a *simultaneous box from binomial walker
  counts* in place of a Gaussian ellipsoid; (3) the *certified crossover/drop test* with abstention; (4) the *benchmark*
  showing that smoothing estimators undercover at the crossover while MonoLP holds coverage. This is the "adapts known
  machinery to a new target and a new decision test" claim. Page 1 should state it in those words.
- **Must cite:** Lawrence 2024; Mutzel and Tilloy 2026; Lehner 2026; Abbott et al. 2026; Stark 1992; and one
  CM / Bernstein reference.

## 4. PRACTICE_SURVEY.md corrections (checked 2026-11-25 against Crossref metadata and arXiv abstracts)

DOIs:
- #1 AJL: the DOI is correct. The Crossref title is "The Spectral Dimension of the Universe is Scale Dependent". The arXiv
  title (hep-th/0505113) is "Spectral Dimension of the Universe".
- #3 Cooperman et al., arXiv:1812.09331: **DOI 10.1103/PhysRevD.100.026014** (PRD 100, 026014, 2019). This replaces (check).
- #4 Loll and Ruijl: the DOI 10.1103/PhysRevD.92.084002 is **confirmed**.
- #5 Benedetti and Henson: the DOI is correct, but the paper concerns **three-dimensional** CDT, not 2D. Fix the community column.
- #10 Belenchia et al.: the DOI 10.1103/PhysRevD.93.044017 is **confirmed**.
- #11 Eichhorn, Surya and Versteegen: **DOI 10.1088/1361-6382/ab47cd** (CQG 36, 2019). This replaces (check).
- #15 cond-mat/9311032, "Markov chain analysis of random walks on disordered medium": **DOI 10.1103/PhysRevE.49.5032**.
- #18 Millan, Torres and Bianconi, arXiv:2006.10421: **the DOI given is WRONG**. 10.1103/PhysRevE.103.042310 resolves to an
  unrelated paper (Maddu et al.). The correct entry is "Complex networks with tuneable dimensions as a universality playground",
  **Phys. Rev. Research 3, 023015 (2021), DOI 10.1103/PhysRevResearch.3.023015**. ChatGPT's "Millan et al. 2021" row
  should use this.
- #20 Hamidouche et al., arXiv:1910.08869: no DOI is listed on arXiv. Cite the arXiv number only.
- #21 arXiv:1006.4005 is "Spectral dimensions of hierarchical scale-free networks with shortcuts", **DOI
  10.1103/PhysRevE.82.056110**. The authors are not "Zhang et al." as listed; check the byline before use. Its method is an exact
  **RG approach to the Gaussian model**, "confirmed by simulation". So the class is (i) with (iii) as a check, not "decimation of
  the spectrum".
- All other DOIs (#2, 6, 7, 8, 9, 12, 13, 14, 16, 17, 19, 22, 23) resolve on Crossref to the stated title, authors and journal.

[P] quotes (none of these may be presented as verbatim quotes):
- #1: the AJL abstract says only that they "measure the spectral dimension". The diffusion-from-random-simplices detail is
  not in the abstract. Keep it as a paraphrase and check the body before use.
- #5: the paraphrase "solve the diffusion equation exactly ... and average" agrees with the abstract's "expectation value of the
  spectral dimension on the ensemble". It remains a paraphrase, and the setting is 3D.
- #11: the abstract confirms diffusion on the induced spatial hypersurface from "numerical simulations of causal sets"
  (d=3 sprinklings). Whether it uses walkers or the exact heat kernel is not stated. Mark the class (ii)/(iii) as unresolved.
- #13 Calcagni, Eichhorn and Saueressig: **the paraphrase is off**. The paper constructs new diffusion equations with
  positive-semidefinite solutions (AS, Horava-Lifshitz, LQG) and recovers the known d_s. Replace the sentence with that. The class (i) still holds.
- #14, #17, #19, #22, #23: these were not checked against full texts this pass (books or paywalled). They remain [P].

Sources: arxiv.org/abs/2408.11766; arxiv.org/abs/2606.09791; arxiv.org/abs/2611.24374; arxiv.org/html/2605.20509;
arxiv.org/pdf/2303.17988; arxiv.org/pdf/1407.3491; arxiv.org/pdf/1806.01928; api.crossref.org; export.arxiv.org.
