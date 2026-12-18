# Data-generating scenarios

Lists the scenarios in the simulation study: the main design
(`"baseline"`) and the variants run at the p = 100, n = 1000 anchor
(other module topologies, uniform edge weights, detection-limit
censoring, and Danaher-style designs). Scenario cells are answered only
where they were simulated; they are never interpolated.

## Usage

``` r
howbig_scenarios()
```

## Value

A data frame, one row per scenario, with whether the current grid has
it.

## Examples

``` r
howbig_scenarios()
#>           scenario             sweep
#> 1         baseline              main
#> 2    ba_scale_free          topology
#> 3      erdos_renyi          topology
#> 4         ar1_band          topology
#> 5  uniform_weights      edge weights
#> 6       censored_5 data distribution
#> 7      censored_25 data distribution
#> 8      censored_50 data distribution
#> 9          danaher            design
#> 10   danaher_cov06            design
#>                                          description in_grid
#> 1  Gaussian data, BA-tree modules, empirical weights    TRUE
#> 2                   BA scale-free modules (m_pa = 2)    TRUE
#> 3                                Erdos-Renyi modules    TRUE
#> 4                           AR(1) band (non-modular)    TRUE
#> 5                               Uniform edge weights    TRUE
#> 6                      Censored 5% (detection limit)    TRUE
#> 7                     Censored 25% (detection limit)    TRUE
#> 8                     Censored 50% (detection limit)    TRUE
#> 9                                      Danaher-style    TRUE
#> 10                   Danaher-style, covariance x 0.6    TRUE
```
