# Coverage of the built-in grid

Returns the designs `howbig` can answer directly (before any
interpolation or simulation), one row per method and simulated setting.
Use it to see what the grid covers before you ask.

## Usage

``` r
howbig_coverage(method = NULL, perturbation = NULL)
```

## Arguments

- method:

  Optional method name to filter to (manuscript labels such as `"GGL"`;
  see
  [`howbig_methods()`](https://mljaniczek.github.io/howbig/reference/howbig_methods.md)).

- perturbation:

  Optional perturbation to filter to.

## Value

A data frame of grid cells: method, perturbation, scenario, `p`,
per-group `n` (and `n2` for the second group), mean sensitivity at the
grid's FDR target, mean achieved FDR, mean AUPR, and the number of
replicates behind each cell.

## Examples

``` r
cov <- howbig_coverage()
head(cov)
#>   method perturbation scenario   p    n   n2 sensitivity_mean achieved_fdr_mean
#> 1    FGL     deletion baseline  50 1000 1000       0.85648131        0.15567653
#> 2    FGL     deletion baseline 100   50   50       0.02940469        0.02850000
#> 3    FGL     deletion baseline 100  100  100       0.16833933        0.05063514
#> 4    FGL     deletion baseline 100  500 1500       0.61001442        0.04676417
#> 5    FGL     deletion baseline 100 1000 1000       0.69118301        0.04059908
#> 6    FGL     deletion baseline 200 1000 1000       0.61059555        0.05321761
#>   aupr_mean n_reps
#> 1 0.8835411    100
#> 2 0.1646097    100
#> 3 0.3252962    100
#> 4 0.7214163    100
#> 5 0.7774051    100
#> 6 0.6976986    100
# Which designs were simulated for GGL?
unique(howbig_coverage("GGL")[, c("perturbation", "p", "n")])
#>          perturbation   p    n
#> 1            deletion  50 1000
#> 2            deletion 100   50
#> 3            deletion 100  100
#> 4            deletion 100  500
#> 5            deletion 100 1000
#> 6            deletion 200 1000
#> 7            deletion 250  100
#> 8            deletion 250  250
#> 9            deletion 250  500
#> 10           deletion 250 1000
#> 11           deletion 250 2000
#> 12           deletion 250 5000
#> 13           deletion 300 1000
#> 14           deletion 500 1000
#> 24          magnitude 100 1000
#> 25 deletion_magnitude 100 1000
```
