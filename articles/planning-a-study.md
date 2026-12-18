# Planning a study: a worked example

The tutorial manuscript ends with a differential network analysis of
breast cancer gene expression from The Cancer Genome Atlas (TCGA): **126
genes** from three pathways, compared between **100 tumor** and **100
normal** samples, analyzed with GGL. The analysis found only a short
list of differential edges. This page uses `howbig` to ask two planning
questions about it.

## 1. Was this study powered?

A short list of differential edges can mean that little changed between
tumor and normal tissue, or that the study could not have detected the
change. Power tells these apart.

``` r

tcga <- power_for(p = 126, n = 100, method = "GGL", perturbation = "deletion")
tcga
#> howbig power estimate  [OFF GRID]
#> howbig can't answer this design from the simulation grid: p = 126 with
#> n = 100 is on neither sweep (sample size varies at p = 250; features
#> vary at n = 1000).
#> 
#>   Truly differential edges: about 49 of 7,875 feature pairs (0.62%).
#>   Perturbation: Deletion (every edge in one 25-feature module is
#>     removed in group 2).
#>   Nearest simulated design for GGL: p = 100, n = 100 (Deletion, power
#>     10%).
#>   To simulate your exact design (roughly 26 min on one core), run:
#>     power_for(p = 126, n = 100, method = "GGL", perturbation = "deletion", simulate = TRUE)
#>   Source: not available from the grid.
```

This design is off the grid: the sample-size sweep is at p = 250 and the
feature-size sweep at n = 1000, so `howbig` will not guess. The nearest
simulated designs with small samples already show the answer’s order of
magnitude:

``` r

cov <- howbig_coverage("GGL", "deletion")
small <- cov[cov$scenario == "baseline" & cov$n <= 250 & cov$n == cov$n2, ]
small[, c("p", "n", "sensitivity_mean", "achieved_fdr_mean", "aupr_mean")]
#>     p   n sensitivity_mean achieved_fdr_mean aupr_mean
#> 2 100  50       0.01507598        0.06683333 0.2063623
#> 3 100 100       0.10399190        0.03368635 0.4160039
#> 7 250 100       0.04044800        0.04866667 0.2240846
#> 8 250 250       0.23807988        0.07381569 0.4352506
```

With 250 or fewer samples per group, GGL’s power in these designs is at
most about 24%. So at 100 per group most truly differential edges would
be missed, and the absence of an edge from the call set is weak evidence
that it did not change. The exact answer for this design needs a
simulation, estimated at 26 min on one core for GGL at this size:

``` r

power_for(p = 126, n = 100, method = "GGL", perturbation = "deletion",
          simulate = TRUE)
```

The same reasoning applies to the smaller PI3K-only analysis (p = 28).
Fewer features means each changed module is a larger share of the
network, so power is higher, but p = 28 is below the grid’s smallest
feature count and also needs `simulate = TRUE`.

## 2. How many samples would we need?

With 1000 samples per group the grid can answer directly, because p =
126 lies on the feature-size sweep:

``` r

power_for(p = 126, n = 1000, method = "GGL")
#> howbig power estimate  [interpolated]
#> With 1000 samples per group and 126 features, GGL would detect about
#> 60% of truly differential edges, while keeping the false discovery rate
#> near 5% (achieved: 4.0%).
#> 
#>   Power (sensitivity) at FDR 0.05:  0.60  (10th-90th percentile 0.52-0.73)
#>   Achieved FDR:                    0.040
#>   AUPR (threshold-free):           0.82
#>   Truly differential edges: about 49 of 7,875 feature pairs (0.62%).
#>   Perturbation: Deletion (every edge in one 25-feature module is
#>     removed in group 2).
#>   Source: interpolated along the feature-size sweep (n = 1000) of the
#>     grid.
#>   Grid: dina_simulation results simulation_results_20261206_142056.rds,
#>     built 2026-12-14; 100 replicates per design.
```

``` r

plot(power_for(p = 126, n = 1000, method = "GGL"))
```

![GGL power against the number of features at n = 1000 samples per
group, with p = 126
marked.](planning-a-study_files/figure-html/p-plot-1.png)

Even with ten times the samples, GGL would detect about 60% of the
differential edges. To find the sample size for 80% power at p = 126,
[`n_for()`](https://mljaniczek.github.io/howbig/reference/n_for.md)
needs to simulate, because the grid’s sample-size sweep is at p = 250:

``` r

n_for(p = 126, power = 0.8, method = "GGL")
#> howbig sample-size estimate  [OFF GRID]
#> To detect about 80% of truly differential edges with GGL and 126
#> features, howbig could not find the required sample size.
#> 
#>   Target: power 0.80 at FDR 0.05
#>   Truly differential edges: about 49 of 7,875 feature pairs (0.62%).
#>   Perturbation: Deletion.
#>   Note: not answerable from the grid: the grid's sample-size sweep is
#>     at p = 250, not p = 126.
#>   To answer it by simulation (slow; several simulate_power() runs), run:
#>     n_for(p = 126, power = 0.8, method = "GGL", perturbation = "deletion", simulate = TRUE)
```

The sample-size sweep at p = 250 gives a conservative reference, since
more features make the problem harder:

``` r

n_for(p = info$n_arm_p, power = 0.8, method = "GGL")
#> howbig sample-size estimate  [OFF GRID]
#> To detect about 80% of truly differential edges with GGL and 250
#> features, howbig could not find the required sample size.
#> 
#>   Target: power 0.80 at FDR 0.05
#>   Truly differential edges: about 52 of 31,125 feature pairs (0.17%).
#>   Perturbation: Deletion.
#>   Note: even the largest simulated sample size (5000 per group) gives
#>     only 76% power, so more than 5000 per group is needed.
#>   To answer it by simulation (slow; several simulate_power() runs), run:
#>     n_for(p = 250, power = 0.8, method = "GGL", perturbation = "deletion", n_range = c(5000, 20000), simulate = TRUE)
```

## 3. Which method?

The method matters as much as the sample size. Here is every method at
the design where the two sweeps cross, which the grid answers for all of
them:

``` r

howbig_compare(p = 250, n = 1000, perturbation = "deletion")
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

Methods marked `!` call too many false edges at this design; prefer a
method that keeps the achieved FDR near the 5% target even if its power
is lower.

## What this means for the TCGA analysis

- If the simulated power at 100 per group is low, as the small-sample
  designs above suggest, a short call set is expected even if a
  pathway’s wiring changed.
- Analyzing fewer genes, for example one pathway instead of three,
  raises power more cheaply than collecting more samples.
- These estimates assume the simulation’s network model (sparse 25-gene
  modules, Gaussian data, a change confined to one module), so they are
  a guide to the order of magnitude rather than a property of these
  data.
