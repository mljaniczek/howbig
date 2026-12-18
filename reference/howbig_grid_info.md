# Provenance of the built-in grid

Says where the simulation grid behind `howbig`'s answers came from: the
source study and its version, when the grid was built, how many
replicates each design has, and the scoring choices (FDR target,
ground-truth threshold, Bayesian calling rule).

## Usage

``` r
howbig_grid_info()
```

## Value

A list, printed as a short summary.

## Examples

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
