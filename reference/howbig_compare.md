# Compare methods side by side for one design

Runs
[`power_for()`](https://mljaniczek.github.io/howbig/reference/power_for.md)
for every method in the grid (or the ones you list) at the same design
and returns one tidy row per method: power, its 10th-90th percentile
range, the achieved FDR, the AUPR, and where the answer came from.
Methods whose achieved FDR is well above the target (more than twice it)
are flagged, because their power is partly bought with false calls.

## Usage

``` r
howbig_compare(
  p,
  n,
  perturbation = "deletion",
  fdr = .HOWBIG_FDR_TARGET,
  scenario = "baseline",
  methods = NULL,
  simulate = FALSE,
  ...
)
```

## Arguments

- p:

  Number of features (genes, metabolites, ...).

- n:

  Samples per group; a single number, or `c(n1, n2)` for unequal groups.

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

- methods:

  Methods to compare; defaults to every method in the grid.

- simulate:

  Passed to
  [`power_for()`](https://mljaniczek.github.io/howbig/reference/power_for.md).
  With `TRUE`, off-grid designs are simulated for every method, which
  can take hours.

- ...:

  Passed to
  [`power_for()`](https://mljaniczek.github.io/howbig/reference/power_for.md)
  (and on to
  [`simulate_power()`](https://mljaniczek.github.io/howbig/reference/simulate_power.md)).

## Value

A data frame of class `howbig_compare`, one row per method, with columns
`method`, `power`, `power_lo`, `power_hi`, `achieved_fdr`,
`fdr_above_target`, `aupr`, `source` and `n_reps`. The design and the
number of truly differential edges are attached as attributes. Printing
it gives a short summary;
[plot()](https://mljaniczek.github.io/howbig/reference/plot.howbig_compare.md)
draws every method's power curve in one panel.

## Examples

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
