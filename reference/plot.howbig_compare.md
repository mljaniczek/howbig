# Plot a method comparison

Draws every method's power curve in one panel, with your design marked
on each curve. Methods whose achieved FDR is well above the target are
drawn dashed.

## Usage

``` r
# S3 method for class 'howbig_compare'
plot(x, engine = c("auto", "ggplot2", "base"), ...)
```

## Arguments

- x:

  A `howbig_compare` object from
  [`howbig_compare()`](https://mljaniczek.github.io/howbig/reference/howbig_compare.md).

- engine:

  `"auto"` (ggplot2 if installed), `"ggplot2"` or `"base"`.

- ...:

  Unused.

## Value

A ggplot object (ggplot2 engine), or `x` invisibly (base).

## Examples

``` r
plot(howbig_compare(p = 250, n = 1000))
```
