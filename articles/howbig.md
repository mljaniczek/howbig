# Get started with howbig

``` r

library(howbig)
```

## The question

Differential network analysis compares two groups (say, tumor and normal
tissue) and asks which edges in a graphical model differ between them.
`howbig` answers the planning question that comes first: **how many
samples do I need to find those edges?**

### What “power” means here

In a differential network, almost every possible edge is *not*
differential. With 500 features there are 124,750 feature pairs, and in
the simulations behind `howbig` only about 54 of them differ. A method
that calls nothing differential still has a false positive rate near
zero, so FPR-based summaries say little.

`howbig` defines **power as sensitivity**: the share of truly
differential edges a method detects while controlling the false
discovery rate (FDR) at a target, 5% by default. It always reports the
FDR the method **actually achieved** next to it, because not every
method controls FDR in every setting, and the number of truly
differential edges, because their rarity drives everything else.

## What you need to know

| Input | Argument | Typical knowledge |
|----|----|----|
| Number of features | `p` | Usually known approximately |
| Samples per group | `n` | A budget range |
| Kind of change | `perturbation` | `"deletion"` (a module’s edges disappear), `"magnitude"` (a module’s edges strengthen) or `"deletion_magnitude"`; see [`vignette("choosing-a-perturbation")`](https://mljaniczek.github.io/howbig/articles/choosing-a-perturbation.md) |
| FDR target | `fdr` | 0.05 by default |
| Method | `method` | The method you plan to use |

The methods use the names from the manuscript:

``` r

howbig_methods()[, c("method", "category", "in_grid", "can_simulate", "calls")]
#>            method             category in_grid can_simulate             calls
#> 1             FGL Penalized likelihood    TRUE         TRUE  permutation null
#> 2             GGL Penalized likelihood    TRUE         TRUE  permutation null
#> 3         DSS-FGL Penalized likelihood    TRUE         TRUE  permutation null
#> 4         DSS-GGL Penalized likelihood    TRUE         TRUE  permutation null
#> 5      DiffNetFDR       Direct testing    TRUE        FALSE own FDR procedure
#> 6           ONDSA       Direct testing    TRUE        FALSE own FDR procedure
#> 7  scale-multiGGM             Bayesian    TRUE         TRUE     posterior FDR
#> 8            mGHS             Bayesian    TRUE         TRUE     posterior FDR
#> 9             JRF        Nonparametric   FALSE         TRUE  permutation null
#> 10         InvCov            Reference    TRUE         TRUE  permutation null
```

The source study’s internal names (`JGL_BIC` for FGL, `SSJGL` for
DSS-FGL, `multiGGM` for scale-multiGGM, and so on) are accepted too, as
are the older perturbation names `"structural"`, `"magnitude"` and
`"both"`. A typo gets a suggestion:

``` r

power_for(p = 250, n = 1000, method = "GLL")
#> Error:
#> ! Unknown method "GLL". Did you mean "GGL"?
#> Valid choices: "FGL", "GGL", "DSS-FGL", "DSS-GGL", "DiffNetFDR", "ONDSA", "scale-multiGGM", "mGHS", "JRF", "InvCov".
#> See howbig_methods() for what each one is.
```

## Power for a design

``` r

power_for(p = 250, n = 1000, method = "FGL")
#> howbig power estimate  [in grid]
#> With 1000 samples per group and 250 features, FGL would detect about
#> 58% of truly differential edges, while keeping the false discovery rate
#> near 5% (achieved: 5.8%).
#> 
#>   Power (sensitivity) at FDR 0.05:  0.58  (10th-90th percentile 0.47-0.69)
#>   Achieved FDR:                    0.058
#>   AUPR (threshold-free):           0.66
#>   Truly differential edges: about 52 of 31,125 feature pairs (0.17%).
#>   Perturbation: Deletion (every edge in one 25-feature module is
#>     removed in group 2).
#>   Source: a simulated design in the grid, 100 replicates.
#>   Grid: dina_simulation results simulation_results_20261206_142056.rds,
#>     built 2026-12-14; 100 replicates per design.
```

The first sentence is the answer. Below it:

- **Power (sensitivity) at FDR 0.05**: mean power across simulated
  replicates, with the 10th-90th percentile range. The range shows how
  much power varies from one network to another, not uncertainty in the
  mean.
- **Achieved FDR**: the false discovery rate the method actually
  reached: the share of its calls that were wrong, averaged over the
  simulated replicates (a replicate with no calls counts as 0, the
  standard definition). It is flagged when it is more than twice the
  target.
- **AUPR**: area under the precision-recall curve for the method’s
  ranking of edges, a threshold-free measure of how well it separates
  differential edges from the rest.
- **Truly differential edges**: how many pairs differ in the simulated
  networks, and what share of all pairs that is.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows where the
design sits on the method’s power curve:

``` r

plot(power_for(p = 250, n = 1000, method = "FGL"))
```

![Power curve for FGL over samples per group at p = 250, with a band for
the 10th to 90th percentile and the design n = 1000
marked.](howbig_files/figure-html/power-plot-1.png)

### Calibration is part of the answer

Change the kind of change and a method may miss its FDR target. `howbig`
says so in plain words:

``` r

power_for(p = bad$p, n = bad$n, method = bad$method,
          perturbation = bad$perturbation)
#> howbig power estimate  [in grid]
#> With 100 samples per group and 250 features, scale-multiGGM would
#> detect about 29% of truly differential edges, but it would not keep the
#> false discovery rate near 5% (achieved: 77.8%).
#> 
#>   Power (sensitivity) at FDR 0.05:  0.29  (10th-90th percentile 0.19-0.40)
#>   Achieved FDR:                    0.778  <- above target
#>   AUPR (threshold-free):           0.18
#>   Truly differential edges: about 52 of 31,125 feature pairs (0.17%).
#>   Perturbation: Deletion (every edge in one 25-feature module is
#>     removed in group 2).
#>   Source: a simulated design in the grid, 100 replicates.
#>   Grid: dina_simulation results simulation_results_20261206_142056.rds,
#>     built 2026-12-14; 100 replicates per design.
#>   Note: scale-multiGGM's achieved FDR (78%) is well above the 5%
#>     target: about 8 in every 10 edges it calls differential would be
#>     false, so its power looks better than it is.
```

## Comparing methods

[`howbig_compare()`](https://mljaniczek.github.io/howbig/reference/howbig_compare.md)
answers the same question for every method at once, one row per method,
and flags methods whose achieved FDR is well above target:

``` r

cmp <- howbig_compare(p = 250, n = 1000, perturbation = "deletion")
cmp
#> howbig method comparison
#> Design: 250 features, 1000 samples per group, Deletion perturbation,
#> FDR target 5%.
#> Truly differential edges: about 52 of 31,125 feature pairs (0.17%).
#> Among methods that keep the FDR near target, FGL has the highest power
#> (58%).
#> 
#>  method         power            achieved_fdr aupr source 
#>  FGL            0.58 (0.47-0.69) 0.058        0.66 in grid
#>  GGL            0.53 (0.41-0.64) 0.043        0.71 in grid
#>  DSS-FGL        0.50 (0.40-0.62) 0.039        0.61 in grid
#>  DSS-GGL        0.50 (0.38-0.62) 0.049        0.65 in grid
#>  DiffNetFDR     0.42 (0.30-0.55) 0.042        0.52 in grid
#>  ONDSA          0.37 (0.28-0.50) 0.043        0.48 in grid
#>  scale-multiGGM 0.56 (0.46-0.70) 0.091        0.69 in grid
#>  mGHS           0.55 (0.45-0.68) 0.065        0.72 in grid
#>  InvCov         0.32 (0.21-0.42) 0.056        0.41 in grid
#> Grid: dina_simulation results simulation_results_20261206_142056.rds,
#> built 2026-12-14; 100 replicates per design.
```

``` r

plot(cmp)
```

![Power curves of every method over samples per group at p = 250, one
panel, with the design n = 1000 marked on each curve; methods whose
achieved FDR is above target are
dashed.](howbig_files/figure-html/compare-plot-1.png)

## Sample size for a target power

[`n_for()`](https://mljaniczek.github.io/howbig/reference/n_for.md)
inverts the calculation:

``` r

n_for(p = 250, power = 0.8, method = "FGL")
#> howbig sample-size estimate  [OFF GRID]
#> To detect about 80% of truly differential edges with FGL and 250
#> features, howbig could not find the required sample size.
#> 
#>   Target: power 0.80 at FDR 0.05
#>   Truly differential edges: about 52 of 31,125 feature pairs (0.17%).
#>   Perturbation: Deletion.
#>   Note: even the largest simulated sample size (5000 per group) gives
#>     only 79% power, so more than 5000 per group is needed.
#>   To answer it by simulation (slow; several simulate_power() runs), run:
#>     n_for(p = 250, power = 0.8, method = "FGL", perturbation = "deletion", n_range = c(5000, 20000), simulate = TRUE)
```

The curves behind that answer show how slowly power grows with sample
size, and that methods plateau at different levels. The same numbers as
a table:

|                | n = 100 | n = 250 | n = 500 | n = 1000 | n = 2000 | n = 5000 |
|:---------------|--------:|--------:|--------:|---------:|---------:|---------:|
| FGL            |    0.08 |    0.27 |    0.41 |     0.58 |     0.67 |     0.79 |
| GGL            |    0.04 |    0.24 |    0.36 |     0.53 |     0.63 |     0.76 |
| DSS-FGL        |    0.08 |    0.25 |    0.35 |     0.50 |     0.62 |     0.70 |
| DSS-GGL        |    0.03 |    0.22 |    0.34 |     0.50 |     0.60 |     0.71 |
| DiffNetFDR     |    0.05 |    0.17 |    0.27 |     0.42 |     0.55 |     0.69 |
| ONDSA          |    0.01 |    0.10 |    0.22 |     0.37 |     0.51 |     0.66 |
| scale-multiGGM |    0.29 |    0.40 |    0.47 |     0.56 |     0.59 |     0.61 |
| mGHS           |    0.24 |    0.39 |    0.47 |     0.55 |     0.58 |     0.60 |
| InvCov         |      \- |    0.01 |    0.07 |     0.32 |     0.49 |     0.66 |

Power at FDR 0.05, p = 250, Deletion {.table}

## When the grid can’t answer

The grid covers two **sweeps** that cross: sample size varies at p =
250, and the number of features varies at n = 1000. Other perturbations,
scenarios and design variants were simulated at single designs (see
[`howbig_coverage()`](https://mljaniczek.github.io/howbig/reference/howbig_coverage.md)
and the coverage figure in the README).

A query **on a sweep** between grid points is interpolated:

``` r

power_for(p = 150, n = 1000, method = "FGL")
#> howbig power estimate  [interpolated]
#> With 1000 samples per group and 150 features, FGL would detect about
#> 64% of truly differential edges, while keeping the false discovery rate
#> near 5% (achieved: 4.1%).
#> 
#>   Power (sensitivity) at FDR 0.05:  0.64  (10th-90th percentile 0.52-0.77)
#>   Achieved FDR:                    0.041
#>   AUPR (threshold-free):           0.73
#>   Truly differential edges: about 50 of 11,175 feature pairs (0.45%).
#>   Perturbation: Deletion (every edge in one 25-feature module is
#>     removed in group 2).
#>   Source: interpolated along the feature-size sweep (n = 1000) of the
#>     grid.
#>   Grid: dina_simulation results simulation_results_20261206_142056.rds,
#>     built 2026-12-14; 100 replicates per design.
```

Interpolation stays on the sweeps because that is where it has been
checked (re-simulating an interpolated design on the earlier grid gave
the same answer within Monte Carlo error; see the [methodology
article](https://mljaniczek.github.io/howbig/articles/methodology.md)).
Anywhere else, `howbig` declines to guess, names the nearest simulated
design, and prints the exact call to simulate yours:

``` r

power_for(p = 150, n = 1500, method = "FGL")
#> howbig power estimate  [OFF GRID]
#> howbig can't answer this design from the simulation grid: p = 150 with
#> n = 1500 is on neither sweep (sample size varies at p = 250; features
#> vary at n = 1000).
#> 
#>   Truly differential edges: about 50 of 11,175 feature pairs (0.45%).
#>   Perturbation: Deletion (every edge in one 25-feature module is
#>     removed in group 2).
#>   Nearest simulated design for FGL: p = 200, n = 1000 (Deletion, power
#>     61%).
#>   To simulate your exact design (roughly 18 min on one core), run:
#>     power_for(p = 150, n = 1500, method = "FGL", perturbation = "deletion", simulate = TRUE)
#>   Source: not available from the grid.
```

The same happens for unequal group sizes other than the simulated 500 /
1500 at p = 100 (in that order: group 1 is the reference group) and for
FDR targets other than 0.05.

## How sensitive is the answer to your assumptions?

The main grid assumes sparse, module-structured networks and Gaussian
data. At the p = 100, n = 1000 anchor the study also simulated other
assumptions
([`howbig_scenarios()`](https://mljaniczek.github.io/howbig/reference/howbig_scenarios.md)),
and the `scenario` argument shows how an answer changes under them:

``` r

power_for(p = 100, n = 1000, method = "mGHS", scenario = "censored_50")
#> howbig power estimate  [in grid]
#> With 1000 samples per group and 100 features, mGHS would detect about
#> 0% of truly differential edges, while keeping the false discovery rate
#> near 5% (achieved: 0.0%).
#> 
#>   Power (sensitivity) at FDR 0.05:  0.00  (10th-90th percentile 0.00-0.02)
#>   Achieved FDR:                    0.000
#>   AUPR (threshold-free):           0.77
#>   Truly differential edges: about 46 of 4,950 feature pairs (0.94%).
#>   Perturbation: Deletion (every edge in one 25-feature module is
#>     removed in group 2).
#>   Scenario: Censored 50% (detection limit).
#>   Source: a simulated design in the grid, 100 replicates.
#>   Grid: dina_simulation results simulation_results_20261206_142056.rds,
#>     built 2026-12-14; 100 replicates per design.
```

Across methods, some assumptions matter a lot:

|                 |  FGL |  GGL | DSS-FGL | scale-multiGGM | mGHS | DiffNetFDR |
|:----------------|-----:|-----:|--------:|---------------:|-----:|-----------:|
| baseline        | 0.69 | 0.64 |    0.63 |           0.63 | 0.63 |       0.54 |
| uniform_weights | 0.76 | 0.70 |    0.67 |           0.67 | 0.66 |       0.57 |
| ba_scale_free   | 0.55 | 0.46 |    0.51 |           0.50 | 0.47 |       0.41 |
| erdos_renyi     | 0.56 | 0.47 |    0.52 |           0.51 | 0.49 |       0.43 |
| ar1_band        | 0.11 | 0.02 |    0.06 |           0.07 | 0.03 |       0.05 |
| censored_5      | 0.66 | 0.61 |    0.59 |           0.55 | 0.53 |       0.52 |
| censored_25     | 0.64 | 0.59 |    0.40 |           0.18 | 0.16 |       0.47 |
| censored_50     | 0.57 | 0.52 |    0.18 |           0.01 | 0.00 |       0.41 |
| danaher         | 0.99 | 0.97 |    0.94 |           0.96 | 0.96 |       0.90 |
| danaher_cov06   | 0.10 | 0.08 |    0.09 |           0.08 | 0.08 |       0.06 |

Power at FDR 0.05 by scenario (p = 100, n = 1000, Deletion) {.table}

- **Censoring at a detection limit** is the biggest threat. At 50% the
  Bayesian methods find almost nothing and DSS-FGL loses most of its
  power, while FGL and GGL keep most of theirs.
- **Denser or random modules** (`ba_scale_free`, `erdos_renyi`) cost
  every method roughly 0.1-0.2.
- **A banded, non-modular network** (`ar1_band`): no method recovers the
  differences, and the Bayesian methods also miss their FDR target.
- **Danaher-style designs** are easy at full strength, but FGL misses
  its FDR target badly there; with the covariance scaled by 0.6 they
  become very hard for every method.
- Check the achieved FDR in each answer as well as the power: it moves
  with the scenario too.

## Simulating your design

`simulate = TRUE`, or
[`simulate_power()`](https://mljaniczek.github.io/howbig/reference/simulate_power.md)
directly, simulates the exact design. It generates fresh networks and
data the way the grid was built, fits the method, and scores its
FDR-controlled calls against the truth. Here is a small run with unequal
groups and a 10% FDR target. It uses the fast `InvCov` baseline and few
replicates so this page builds quickly:

``` r

simulate_power(p = 60, n = c(150, 350), method = "InvCov", fdr = 0.10,
               reps = 10, n_perm = 10, seed = 1, verbose = FALSE)
#> howbig power estimate  [simulated]
#> With 150 and 350 samples per group and 60 features, InvCov would detect
#> about 4% of truly differential edges, while keeping the false discovery
#> rate near 10% (achieved: 8.0%).
#> 
#>   Power (sensitivity) at FDR 0.10:  0.04  (10th-90th percentile 0.00-0.09)
#>   Monte Carlo SE of the mean:      0.016
#>   Achieved FDR:                    0.080
#>   AUPR (threshold-free):           0.22
#>   Truly differential edges: about 46 of 1,770 feature pairs (2.6%).
#>   Perturbation: Deletion (every edge in one 25-feature module is
#>     removed in group 2).
#>   Source: simulated for this exact design, 10 replicates
#>     (10-permutation null; 0.0 min).
```

For real use, keep the defaults (`reps = 20`, `n_perm = 30`) or raise
them, and watch the Monte Carlo SE: it is the uncertainty in the mean
power.

### Runtime

Every simulated replicate and every permutation for the null
distribution is a full model fit, and fit costs vary enormously by
method. Approximate median time per fit in the earlier simulation runs:

| Method           | p = 100 | p = 250    | p = 500    |
|------------------|---------|------------|------------|
| InvCov           | seconds | seconds    | seconds    |
| FGL, GGL         | ~6 s    | ~1.5 min   | ~15 min    |
| DSS-FGL, DSS-GGL | ~30 s   | ~5 min     | ~30-50 min |
| scale-multiGGM   | ~4 min  | ~1 hour    | \-         |
| JRF              | ~20 min | ~20-90 min | \-         |

Before starting,
[`simulate_power()`](https://mljaniczek.github.io/howbig/reference/simulate_power.md)
prints an estimated runtime and refuses to start if it exceeds
`max_minutes` (60 by default). Use `cores` to run fits in parallel
worker processes:

``` r

simulate_power(p = 150, n = 1500, method = "FGL", cores = 4)
```

Simulated results are cached for the session, so asking again is
instant. `n_for(..., simulate = TRUE)` searches several sample sizes, so
it costs several simulations.

## Assumptions to keep in mind

- Networks are built from sparse modules of 25 features with Gaussian
  data; the change is confined to one or two modules. A study expecting
  broader or more diffuse change will have different power.
- Methods use fixed tuning choices (BIC for FGL and GGL, a fixed spike
  ladder for DSS-FGL and DSS-GGL, fixed MCMC settings for the Bayesian
  methods). Different choices could change power.
- Treat the answers as a guide to the order of magnitude of the sample
  size needed, and simulate the exact design when a decision is close.
