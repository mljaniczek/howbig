# Methods `howbig` knows about

Lists the differential network methods by the names used in the tutorial
manuscript, with a one-line description, how each one calls differential
edges, whether it is in the current simulation grid, and whether
`howbig` can simulate it on demand. The source study's internal names
(for example `JGL_BIC` for FGL) are accepted everywhere as aliases.

## Usage

``` r
howbig_methods()
```

## Value

A data frame, one row per method.

## Examples

``` r
howbig_methods()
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
#>                          also_accepted
#> 1  JGL_BIC, JGL, fused graphical lasso
#> 2   JGL_BIC_GGL, group graphical lasso
#> 3                                SSJGL
#> 4                            SSJGL_GGL
#> 5                                     
#> 6                                     
#> 7             multiGGM, scale_multiGGM
#> 8                                     
#> 9                                 iJRF
#> 10                  inverse covariance
#>                                                                                    description
#> 1  Fused graphical lasso: joint estimation that pulls the two networks' edge weights together.
#> 2     Group graphical lasso: joint estimation that encourages the two networks to share edges.
#> 3                                                 Doubly spike-and-slab fused graphical lasso.
#> 4                                                 Doubly spike-and-slab group graphical lasso.
#> 5                              Direct test of each edge's difference with its own FDR control.
#> 6                              Direct test of each edge's difference with its own FDR control.
#> 7      Bayesian joint model with a spike-and-slab prior (fitted with multiGGM, method "ssvs").
#> 8        Bayesian joint model with a graphical horseshoe prior (multiple graphical horseshoe).
#> 9                                 Joint random forests: compares variable-importance networks.
#> 10                        Unregularized inverse covariance; a baseline, undefined when n <= p.
```
