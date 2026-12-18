# Power (sensitivity) for a given design

Estimates the power of a differential network analysis at a given sample
size and number of features, where **power is the sensitivity**: the
share of truly differential edges a method calls differential while
controlling the false discovery rate (FDR) at a target. The FDR the
method actually achieved is reported alongside, because several methods
do not control it in every setting.

## Usage

``` r
power_for(
  p,
  n,
  method,
  perturbation = "deletion",
  fdr = .HOWBIG_FDR_TARGET,
  scenario = "baseline",
  simulate = FALSE,
  ...
)
```

## Arguments

- p:

  Number of features (genes, metabolites, ...).

- n:

  Samples per group; a single number, or `c(n1, n2)` for unequal groups.

- method:

  Method name, as in the manuscript: `"FGL"`, `"GGL"`, `"DSS-FGL"`,
  `"DSS-GGL"`, `"scale-multiGGM"`, `"mGHS"`, `"DiffNetFDR"`, `"ONDSA"`,
  `"JRF"` or `"InvCov"`. The source study's internal names (`"JGL_BIC"`,
  `"SSJGL"`, ...) also work. See
  [`howbig_methods()`](https://mljaniczek.github.io/howbig/reference/howbig_methods.md).

- perturbation:

  The kind of change you expect between groups: `"deletion"` (a module's
  edges disappear), `"magnitude"` (a module's edges strengthen; nothing
  appears or disappears) or `"deletion_magnitude"` (both, in different
  modules), as in the manuscript. The older names `"activation"`,
  `"deletion_activation"`, `"structural"` and `"both"` also work. See
  [`vignette("choosing-a-perturbation")`](https://mljaniczek.github.io/howbig/articles/choosing-a-perturbation.md).

- fdr:

  Target false discovery rate. The grid is scored at `0.05`; other
  targets require simulation.

- scenario:

  Data-generating scenario; `"baseline"` (the main design) unless you
  want one of the variants in
  [`howbig_scenarios()`](https://mljaniczek.github.io/howbig/reference/howbig_scenarios.md),
  which are available only where they were simulated.

- simulate:

  If `TRUE`, answer off-grid designs by on-demand simulation (slow). If
  `FALSE` (default), they are flagged instead.

- ...:

  Passed to
  [`simulate_power()`](https://mljaniczek.github.io/howbig/reference/simulate_power.md)
  when simulating (e.g. `reps`, `n_perm`, `cores`, `seed`).

## Value

An object of class `howbig_power`: a list with the sensitivity estimate
and its 10th-90th percentile range across simulated networks, the
achieved FDR, the AUPR, the number and share of truly differential
edges, where the answer came from (`provenance`), and notes. Printing it
gives a plain-language summary;
[plot()](https://mljaniczek.github.io/howbig/reference/plot.howbig_power.md)
draws the power curve.

## Details

Answers come from a precomputed simulation grid where possible. Designs
that were simulated are returned exactly; designs between two points of
the sample-size or feature-size sweep are interpolated. Anything else
(other combinations of `p` and `n`, unequal group sizes, FDR targets
other than the grid's 0.05) is flagged as off-grid, with the nearest
simulated design and the exact call to simulate yours. With
`simulate = TRUE` it is answered by on-demand simulation (see
[`simulate_power()`](https://mljaniczek.github.io/howbig/reference/simulate_power.md)).

## Examples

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
power_for(p = 250, n = 1500, method = "FGL")   # interpolated
#> howbig power estimate  [interpolated]
#> With 1500 samples per group and 250 features, FGL would detect about
#> 64% of truly differential edges, while keeping the false discovery rate
#> near 5% (achieved: 6.2%).
#> 
#>   Power (sensitivity) at FDR 0.05:  0.64  (10th-90th percentile 0.52-0.76)
#>   Achieved FDR:                    0.062
#>   AUPR (threshold-free):           0.71
#>   Truly differential edges: about 52 of 31,125 feature pairs (0.17%).
#>   Perturbation: Deletion (every edge in one 25-feature module is
#>     removed in group 2).
#>   Source: interpolated along the sample-size sweep (p = 250) of the
#>     grid.
#>   Grid: dina_simulation results simulation_results_20261206_142056.rds,
#>     built 2026-12-14; 100 replicates per design.
power_for(p = 150, n = 1500, method = "FGL")   # off the grid: flagged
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
