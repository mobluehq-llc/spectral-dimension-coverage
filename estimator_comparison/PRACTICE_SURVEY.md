# Practice survey: how d_s is estimated, by community (Task 1, 2026-11-25)

Purpose: test the referee's claim that in practice d_s is "typically obtained from the spectrum or from exact
return probabilities", not from a smoothing estimator on sampled walks.

Method classes: (i) exact spectrum / Laplacian eigenvalues (incl. analytic); (ii) exact return probability
via matrix powers or exact diffusion on a fixed graph; (iii) Monte Carlo walkers with sampled P(t);
(iv, added) stochastic trace / Lanczos estimates of the heat trace (sampled, but not walks).

**Quote status.** Quotes marked [V] were checked against search snippets of the source on 2026-11-25.
Quotes marked [P] are close paraphrases from memory, NOT verified verbatim; they must be checked against the PDF
before any of this goes outward. DOIs marked (check) are from memory too.

| # | Community | Paper | DOI | Class | Method sentence | Errors / sizes |
|---|---|---|---|---|---|---|
| 1 | CDT 4D | Ambjorn, Jurkiewicz, Loll, PRL 95 171301 (2005) | 10.1103/PhysRevLett.95.171301 | (ii) on each config, averaged over (iii) MC ensemble and sampled start simplices | [P] return probability measured by diffusing from randomly chosen starting simplices, averaged over many configurations | N4 up to ~1.8e5 simplices; error band from config-to-config spread; d_s read from a fit over a sigma window |
| 2 | CDT 4D | Coumbe & Jurkiewicz, JHEP 03 (2015) 151 | 10.1007/JHEP03(2015)151 | (ii)+(iii) | [V] "the dimension of spacetime smoothly decreases from ~4 on large distance scales to ~3/2 on small distance scales" | fits of log-derivative across sigma; finite-volume corrections at large sigma |
| 3 | CDT scale setting | Cooperman et al., arXiv:1812.09331 | (check) | (ii)+(iii) | [V] estimator uses "a subset of K randomly selected starting simplices" because a typical CDT has ~1e5 simplices | sampled starts + finite ensemble are both statistical sources; N3 = 30850 |
| 4 | 2D locally causal DT | Loll, Ruijl, arXiv:1507.04566 | 10.1103/PhysRevD.92.084002 (check) | (iii) double sampling | [V] "for each randomly chosen triangulation we pick 10 times a triangle randomly as starting point", >=400 triangulations | sampled starts x sampled configs |
| 5 | CDT 2D | Benedetti & Henson, PRD 80 124036 (2009) | 10.1103/PhysRevD.80.124036 | (ii) exact diffusion on sampled triangulations | [P] solve the discrete diffusion equation exactly on each generated triangulation and average | small-sigma lattice artefacts discussed; smoothing over even/odd steps |
| 6 | CDT toy 4D | Kommu, CQG 29 105003 (2012) / arXiv:1202.2710 | 10.1088/0264-9381/29/10/105003 | (ii)+(iii) | [V] return probability from averaging the return kernel over D-simplices; d_s from the log derivative | ensemble average |
| 7 | EDT 4D | Laiho & Coumbe, PRL 107 161301 (2011) | 10.1103/PhysRevLett.107.161301 | (ii)+(iii) | [V] spectral dimension "runs from a value of ~3/2 at short distance to ~4 at large distance scales" | fit of P(sigma) to a functional form; lattice-spacing extrapolation |
| 8 | EDT 4D | Laiho, Bassler, Coumbe, Du, Neelakanta, PRD 96 064015 (2017) | 10.1103/PhysRevD.96.064015 | (ii)+(iii) | [V] d_s defined by the log derivative of the return probability after sigma diffusion steps | continuum extrapolation; fits over windows |
| 9 | Causal sets | Eichhorn & Mizera, CQG 31 125007 (2014) | 10.1088/0264-9381/31/12/125007 | (iii) simulated random walks | [V] spectral dimension computed from the return probability of a random walker, d = -2 dlnP/dln s | sprinklings of modest size (walks; links graph) |
| 10 | Causal sets | Belenchia, Benincasa, Marciano, Modesto, PRD 93 044017 (2016) / arXiv:1507.00330 | 10.1103/PhysRevD.93.044017 (check) | (i) analytic, continuum nonlocal d'Alembertian | [V] universal reduction to 2 from nonlocal continuum d'Alembertians | no sampling |
| 11 | Causal sets (spatial) | Eichhorn, Surya, Versteegen, CQG 36 235013 (2019) / arXiv:1905.13498 | (check) | (iii) walks on induced spatial graphs | [P] random walks on the spatial hypersurface graph | sprinkling ensembles |
| 12 | Asymptotic safety | Lauscher & Reuter, JHEP 10 (2005) 050 | 10.1088/1126-6708/2005/10/050 | (i) analytic from propagator scaling | [V] "the spectral dimension equals 2 microscopically ... exact consequence of asymptotic safety" | none (analytic) |
| 13 | AS / multi-approach | Calcagni, Eichhorn, Saueressig, PRD 87 124028 (2013) | 10.1103/PhysRevD.87.124028 | (i) analytic heat-kernel | [P] spectral dimension computed from the heat trace of the RG-improved propagator | none |
| 14 | Fractals | Alexander & Orbach, J Phys Lett 43 L625 (1982) | 10.1051/jphyslet:019820043017062500 | (i) theory, density of states | [P] fracton density of states rho(w) ~ w^(d_s-1) | none |
| 15 | Percolation | Markov-chain analysis, arXiv:cond-mat/9311032 | (check) | (i) second eigenvalue vs cluster size | [V] extract d_s from scaling of the second-largest eigenvalue; "a very efficient and accurate method" | exact sparse eigensolve on MC-grown clusters |
| 16 | Percolation (math) | Kozma & Nachmias, Invent Math 178 635 (2009) / arXiv:0806.1442 | 10.1007/s00222-009-0208-4 | proof | [V] IIC d_s = 4/3 in high dimensions | none |
| 17 | Percolation simulations | ben-Avraham & Havlin, Diffusion and Reactions in Fractals (CUP 2000) | 10.1017/CBO9780511605826 | (iii) and exact enumeration | [P] practice reviewed: exact enumeration of P(t) on clusters for moderate t; MC walkers for large t | sizes up to ~1e6-1e8 sites where exact enumeration is costly |
| 18 | Networks | Millan, Torres, Bianconi, arXiv:2006.10421 (PRE 2021) | 10.1103/PhysRevE.103.042310 (check) | (i) AND (iii) compared | [V] d_s "obtained by the finite-size scaling of the Laplacian spectrum (LS) ... by the power-law return probability of the random walk (Fit) and by the collapse of the return probability (PC)"; ~1e5 walkers | fits over windows; small-t distorted by local structure |
| 19 | Networks | Burioni & Cassi, J Phys A 38 R45 (2005) | 10.1088/0305-4470/38/8/R01 | (i)/(ii) theory | [P] d_s defined via the spectral density at low eigenvalues or the return probability on graphs | review |
| 20 | Random geometric graphs | Hamidouche, Calderoni, Kao (Eurecom), arXiv:1910.08869 | (check) | (i) eigenvalue density | [V] "The spectral dimension depends on the eigenvalue density (ED) of the RGG normalized Laplacian in the neighborhood of the minimum eigenvalues" | none |
| 21 | Networks (hierarchical) | Zhang et al., arXiv:1006.4005 | (check) | (i) exact decimation of spectrum | [P] spectral dimension from exact renormalisation of Laplacian eigenvalues | exact |
| 22 | Large-graph / GSP | Ubaru, Chen, Saad, SIAM J Matrix Anal Appl 38 1075 (2017) | 10.1137/16M1104974 | (iv) stochastic Lanczos quadrature | [P] tr f(A) estimated by Hutchinson random probes plus Lanczos quadrature | used when n >> 1e5; error from probe count, Monte-Carlo-like |
| 23 | GSP / graph comparison | Tsitsulin et al., NetLSD, KDD 2018 | 10.1145/3219819.3219991 | (i) small graphs; (iv)/approx for large | [P] heat trace signature; exact eigendecomposition for small graphs, approximations for large ones | approximation error, no CI |

## Verdict
- **the referee is right for**: asymptotic safety (analytic, class i), continuum causal-set work (i), fractal and
  percolation theory (i), many network/RGG papers (i), and percolation numerics that solve eigenproblems (i). There
  is no sampling error there and A's undercoverage question does not arise.
- **the referee is half-right for CDT and EDT**, the field that made d_s famous. On each configuration the diffusion is
  usually exact (ii), but practice samples both the configurations (MCMC) and the start simplices, then reads d_s
  from a log-derivative or a fit over a sigma window. That is a sampled-plus-smoothed estimator, and the structure
  is close to A's: fixed fit bias at the crossover while statistical error shrinks with more samples. Error bars come
  from spread across configurations, sometimes jackknife or bootstrap; no source found sets the window by a
  bias-aware rule. Unverified: whether any CDT paper reports coverage.
- **Pure sampled walks (iii) are real practice** in causal-set random walks (Eichhorn-Mizera), network papers that
  fit P(t) from ~1e5 walkers, and large percolation clusters. In large-graph GSP, stochastic trace estimation (iv)
  stands in for exact spectra. These are the settings where A's problem actually applies.
- **Fair conclusion**: A benchmarks an estimator that is a real practice, but it is not the dominant method in
  the communities the referee probably had in mind. A should say which communities it applies to and should not imply
  that spectra or exact return probabilities share the defect. Any spectral reading that uses finite-size fits
  still carries a fixed crossover bias, but A has not tested that.

Open checks before use: verify every [P] quote and (check) DOI against the PDFs.
