# Methodology

This article documents where `howbig`’s numbers come from: the simulated
networks, how each method is scored, how the grid is used, and how the
answers were checked. The design follows the simulation study in the
tutorial manuscript (Section 5); method and perturbation names are the
manuscript’s.

## Simulated networks

Each simulated design starts from two networks: group 1, and group 2,
which equals group 1 plus a localized change.

**Group 1** is built in four steps:

1.  **Modules.** Features are split into modules of 25. Each module is a
    Barabási-Albert preferential-attachment graph with m = 1 new edge(s)
    per node (m = 1 gives a tree with 24 edges per module, the
    manuscript’s main design).
2.  **Between-module edges.** Pairs in different modules connect with
    probability 0.01 × 5 / M for M modules, which keeps each node’s
    expected number of cross-module neighbors roughly constant as p
    grows.
3.  **Edge weights.** Weights are drawn from an empirical,
    metabolomics-derived distribution of partial correlations, excluding
    \|weight\| ≤ 0.035.
4.  **Precision matrix.** Each off-diagonal entry is divided by 1.5
    times its row’s absolute sum (Danaher et al. 2014), the matrix is
    symmetrized, the diagonal is set to 1, and the diagonal is boosted
    if needed to make the matrix positive definite.

**Group 2** applies one of three perturbations (see
[`vignette("choosing-a-perturbation")`](https://mljaniczek.github.io/howbig/articles/choosing-a-perturbation.md)):

| `perturbation` | What changes | Setting in the source study |
|----|----|----|
| `"deletion"` | All edges within module 1 are deleted (then rows are renormalized, which also changes module-1 nodes’ cross-module edges) | A |
| `"magnitude"` | Off-diagonal precision entries in module 1 are scaled by γ = 1.5; no edges appear or disappear | C |
| `"deletion_magnitude"` | Module 1 deleted **and** module 2 scaled by 1.5 | B |

Scaling is applied after the precision matrix is built, so the row-sum
normalization cannot cancel it. In the manuscript’s final design, any
positive-definiteness boost under Magnitude is applied equally to both
groups, so partial correlations change only inside the scaled module;
this installation uses a per-group or shared boost.

**Ground truth.** An edge is differential when the two groups’ precision
entries differ: \|θ₁ − θ₂\| \> τ. The manuscript uses τ = 10⁻¹⁰, a floor
for floating-point noise; this installation uses τ = 10^{-10}. This
definition counts strength changes as well as edges that appear or
disappear.

**Data.** Each group’s samples are drawn from a zero-mean multivariate
normal with that group’s covariance (the inverse precision).

### Differential edges are rare, and rarer as p grows

Because the change is confined to one or two modules, the share of
feature pairs that are truly differential falls sharply with p. That is
the main reason designs with many features need large samples. Computed
with the package’s own generator:

| Features (p) | Feature pairs | Differential pairs (mean) | Share differential |
|-------------:|:--------------|--------------------------:|:-------------------|
|           50 | 1,225         |                        40 | 3.27%              |
|          100 | 4,950         |                        47 | 0.94%              |
|          250 | 31,125        |                        52 | 0.17%              |
|          500 | 124,750       |                        54 | 0.04%              |

## Methods

Each method runs with the configuration it had in the simulation study:

| Method | Package | Configuration | Edge score for ranking |
|----|----|----|----|
| FGL | JGL | Fused penalty; λ₁ then λ₂ chosen by BIC over a data-adaptive 10-value grid | \|Θ̂₁ − Θ̂₂\| |
| GGL | JGL | Group penalty; same tuning | \|Θ̂₁ − Θ̂₂\| |
| DSS-FGL | spikeyglass | Fused doubly spike-and-slab; 3-step spike ladder | \|Θ̂₁ − Θ̂₂\| |
| DSS-GGL | spikeyglass | Group doubly spike-and-slab; same ladder | \|Θ̂₁ − Θ̂₂\| |
| scale-multiGGM | multiGGM (`method = "ssvs"`) | 2 chains × (5,000 burn-in + 1,000 saved) | \|Θ̂₁ − Θ̂₂\| of posterior means (the earlier grid masked them to edges with inclusion probability ≥ 0.05) |
| mGHS | multiGGM (`method = "mghs"`) | 10,000 iterations, 5,000 burn-in | \|Θ̂₁ − Θ̂₂\| of posterior means |
| DiffNetFDR, ONDSA | DiffNetFDR, ONDSA | The packages’ own tests | Test statistic |
| JRF | iJRFNet | 1,000 trees, mtry = √(p − 1) | \|importance₁ − importance₂\| |
| InvCov | (base R) | Inverse sample covariance; undefined when n ≤ p | \|Θ̂₁ − Θ̂₂\| |

[`howbig_methods()`](https://mljaniczek.github.io/howbig/reference/howbig_methods.md)
lists which methods are in the current grid and which can be simulated
on demand (DiffNetFDR and ONDSA cannot yet).

## Scoring

**FDR-controlled calls.** Power needs a set of edges each method
*declares* differential at the FDR target:

- **Permutation-null methods** (FGL, GGL, DSS-FGL, DSS-GGL, JRF,
  InvCov). One representative network pair is generated per design. For
  each of B permutations, data are drawn from it, group labels are
  shuffled (keeping group sizes), and the method is refit with its own
  tuning. The edge scores from all permutations are pooled into one null
  distribution. Each observed edge score gets an empirical p-value
  against the pool, and the Benjamini-Hochberg procedure is applied at
  the target. The grid used B = 100;
  [`simulate_power()`](https://mljaniczek.github.io/howbig/reference/simulate_power.md)
  defaults to 30.
- **Bayesian methods** (scale-multiGGM, mGHS). Edges are ranked by the
  posterior probability that their precision entries differ by more than
  c = 0.10, P(\|θ₁ − θ₂\| \> c \| data), and the largest top set whose
  average (1 − probability) stays at or below the target is declared;
  tied probabilities are kept or dropped together. (The earlier grid
  used scale-multiGGM’s posterior probability that an edge is present in
  exactly one group.)
- **DiffNetFDR and ONDSA** use their own FDR procedures.

From those calls, per replicate:

- **Sensitivity (power)** = true differential edges declared / all true
  differential edges (0 for a replicate with no calls).
- **Achieved FDR** = the mean false discovery proportion over all
  replicates. A replicate’s false discovery proportion is V / max(R, 1):
  the declared edges that are not truly differential (V) divided by all
  declared edges (R), and 0 for a replicate that declares nothing. This
  is the standard definition, FDR = E\[V / max(R, 1)\], as in the
  manuscript.
- **AUPR**, a threshold-free secondary measure of the edge ranking. The
  manuscript reports average precision; the earlier grid used the
  trapezoid area under the precision-recall curve.

Each replicate draws a fresh network and data. The reported value is the
mean over replicates, with the 10th-90th percentile range showing how
much power varies between networks.

## The grid

``` r

howbig_grid_info()
#> howbig simulation grid
#>   Grid: dina_simulation results simulation_results_20261206_142056.rds,
#>     built 2026-12-14; 100 replicates per design.
#>   224 cells; methods: FGL, GGL, DSS-FGL, DSS-GGL, DiffNetFDR, ONDSA, scale-multiGGM, mGHS, InvCov
#>   perturbations: Deletion, Magnitude, Deletion + Magnitude
#>   scenarios: ar1_band, ba_scale_free, baseline, censored_25, censored_5, censored_50, danaher, danaher_cov06, erdos_renyi, uniform_weights
#>   FDR target 0.05; truth |delta theta| > 1e-10
```

The grid holds two sweeps that cross, plus single designs:

- **sample-size sweep:** n varies at p = 250 (Deletion);
- **feature-size sweep:** p varies at n = 1000 (Deletion);
- **perturbation sweep, scenarios and design variants:** in the
  manuscript’s final design these sit at p = 100, n = 1000 (the anchor):
  Magnitude and Deletion + Magnitude; other module topologies, uniform
  edge weights and detection-limit censoring
  ([`howbig_scenarios()`](https://mljaniczek.github.io/howbig/reference/howbig_scenarios.md));
  and p = 2n, p = n and unequal groups (500 vs 1500).

``` r

head(howbig_coverage("FGL"), 12)
#>    method perturbation scenario   p    n   n2 sensitivity_mean
#> 1     FGL     deletion baseline  50 1000 1000       0.85648131
#> 2     FGL     deletion baseline 100   50   50       0.02940469
#> 3     FGL     deletion baseline 100  100  100       0.16833933
#> 4     FGL     deletion baseline 100  500 1500       0.61001442
#> 5     FGL     deletion baseline 100 1000 1000       0.69118301
#> 6     FGL     deletion baseline 200 1000 1000       0.61059555
#> 7     FGL     deletion baseline 250  100  100       0.08212062
#> 8     FGL     deletion baseline 250  250  250       0.26926391
#> 9     FGL     deletion baseline 250  500  500       0.40657644
#> 10    FGL     deletion baseline 250 1000 1000       0.58040713
#> 11    FGL     deletion baseline 250 2000 2000       0.67379105
#> 12    FGL     deletion baseline 250 5000 5000       0.78515762
#>    achieved_fdr_mean aupr_mean n_reps
#> 1         0.15567653 0.8835411    100
#> 2         0.02850000 0.1646097    100
#> 3         0.05063514 0.3252962    100
#> 4         0.04676417 0.7214163    100
#> 5         0.04059908 0.7774051    100
#> 6         0.05321761 0.6976986    100
#> 7         0.03580159 0.1893791    100
#> 8         0.05995003 0.3751463    100
#> 9         0.05836382 0.5100657    100
#> 10        0.05769575 0.6575000    100
#> 11        0.06543416 0.7391519    100
#> 12        0.06686436 0.8274860    100
```

Cells with fewer than 20 replicates are flagged when queried, and cells
without a scored sensitivity fall back to AUPR with a note.

## Interpolation

Queries **on a sweep**, between grid points, are interpolated with a
monotone (Fritsch-Carlson) spline on log(n) or log(p). Interpolation
never extrapolates past the ends of a sweep, never combines the two
sweeps, and is not applied to other perturbations, scenarios or unequal
group sizes.

That restriction is deliberate and was tested on the earlier grid:

| Check | Result (earlier grid) |
|----|----|
| Leave-one-out along the feature-size sweep (AUPR) | mean absolute error 0.007 |
| Leave-one-out along the sample-size sweep (AUPR) | 0.03 overall; JRF up to 0.20 (its curve bends sharply) |
| Predicting an off-sweep design (p = 125, n = 100) by combining the two sweeps | errors around 0.20, consistently too optimistic |
| Interpolated vs freshly simulated, p = 150, n = 1000, FGL | sensitivity 0.65 vs 0.65 (± 0.02) |

So interpolation along a sweep is trustworthy, while combining sweeps to
predict other designs is not; `howbig` simulates those instead. These
checks will be rerun on the production grid.

## On-demand simulation

[`simulate_power()`](https://mljaniczek.github.io/howbig/reference/simulate_power.md)
runs the pipeline above for any design, with the same network family and
scoring choices as the shipped grid, so grid and simulated answers
describe the same networks. On the earlier grid it reproduced grid cells
within Monte Carlo error (InvCov, p = 100, n = 1000: 0.49 in the grid,
0.48 simulated; FGL: 0.70 vs 0.68 ± 0.02).

Implementation notes:

- **Reproducible.** Every replicate and permutation sets its own seed
  from `seed`, so results are identical however many `cores` are used.
- **Parallel-safe.** Workers are separate R processes rather than forks.
  Forking after a multithreaded linear-algebra library (such as Apple
  Accelerate) has started can crash the workers.
- **Runtime estimates** come from a per-method regression of log fit
  time on log(p) and log(n), fit to the simulation study’s timings.

## Source

The simulation design, generators and scoring are ported from the
simulation study for the tutorial on differential network analysis
(manuscript in preparation; `citation("howbig")`). Results were wrangled
with [`ggmtools`](https://github.com/mljaniczek/ggmtools).

Danaher, P., Wang, P., & Witten, D. M. (2014). The joint graphical lasso
for inverse covariance estimation across multiple classes. *Journal of
the Royal Statistical Society: Series B*, 76(2), 373-397.
