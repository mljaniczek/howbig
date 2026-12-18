# Plot a power estimate

Draws the method's power curve from the simulation grid (over samples
per group where the grid has a sample-size sweep at your `p`), with the
10th-90th percentile band across simulated networks and your design
marked. Uses ggplot2 when it is installed, base graphics otherwise.

## Usage

``` r
# S3 method for class 'howbig_power'
plot(x, engine = c("auto", "ggplot2", "base"), ...)
```

## Arguments

- x:

  A `howbig_power` object from
  [`power_for()`](https://mljaniczek.github.io/howbig/reference/power_for.md).

- engine:

  `"auto"` (ggplot2 if installed), `"ggplot2"` or `"base"`.

- ...:

  Unused.

## Value

A ggplot object (ggplot2 engine), or `x` invisibly (base).

## Examples

``` r
plot(power_for(p = 250, n = 1500, method = "FGL"))
```
