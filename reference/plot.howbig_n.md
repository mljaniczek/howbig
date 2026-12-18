# Plot a sample-size estimate

Draws the power curve used to find the sample size, with the target
power and the required `n` marked.

## Usage

``` r
# S3 method for class 'howbig_n'
plot(x, engine = c("auto", "ggplot2", "base"), ...)
```

## Arguments

- x:

  A `howbig_n` object from
  [`n_for()`](https://mljaniczek.github.io/howbig/reference/n_for.md).

- engine:

  `"auto"` (ggplot2 if installed), `"ggplot2"` or `"base"`.

- ...:

  Unused.

## Value

A ggplot object (ggplot2 engine), or `x` invisibly (base).

## Examples

``` r
plot(n_for(p = 250, power = 0.6, method = "FGL"))
```
