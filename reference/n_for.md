# Required sample size for a target power

Inverts
[`power_for()`](https://mljaniczek.github.io/howbig/reference/power_for.md):
finds the smallest number of samples per group that reaches a target
power (sensitivity) with `p` features.

## Usage

``` r
n_for(
  p,
  power = 0.8,
  method,
  perturbation = "deletion",
  fdr = .HOWBIG_FDR_TARGET,
  scenario = "baseline",
  simulate = FALSE,
  n_range = c(100, 5000),
  n_points = 5L,
  ...
)
```

## Arguments

- p:

  Number of features (genes, metabolites, ...).

- power:

  Target power (sensitivity), between 0 and 1.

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

  If `TRUE`, answer off-grid designs by simulation (slow: `n_points`
  full
  [`simulate_power()`](https://mljaniczek.github.io/howbig/reference/simulate_power.md)
  runs).

- n_range, n_points:

  Samples per group searched when simulating.

- ...:

  Passed to
  [`simulate_power()`](https://mljaniczek.github.io/howbig/reference/simulate_power.md)
  (e.g. `reps`, `n_perm`, `cores`).

## Value

An object of class `howbig_n`: the required `n` per group, where the
answer came from, the `n` range searched, the power curve used, and
notes. Printing it gives a plain-language summary;
[plot()](https://mljaniczek.github.io/howbig/reference/plot.howbig_n.md)
draws the curve with the answer marked.

## Details

From the grid, the inversion uses the sample-size sweep, which exists at
one feature count (see
[`howbig_grid_info()`](https://mljaniczek.github.io/howbig/reference/howbig_grid_info.md))
for the Deletion perturbation at FDR 0.05. Other designs are flagged as
off-grid, with the exact call to simulate them; with `simulate = TRUE`
they are answered by simulating power at `n_points` log-spaced sample
sizes across `n_range`, smoothing the curve to be monotone, and
inverting it.

## Examples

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
