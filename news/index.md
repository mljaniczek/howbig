# Changelog

## howbig 0.0.0.9000

### Manuscript alignment and friendlier output

- Achieved FDR now uses the standard definition, as in the manuscript:
  the mean over all replicates of the false discovery proportion V /
  max(R, 1), so a replicate with no calls counts as 0. Previously such
  replicates were left out of the mean, which overstated FDR in designs
  where methods often call nothing (for example InvCov when n \<= p, and
  small-sample designs). 35 of the 224 grid cells change; power does
  not.
- The second perturbation is now called Magnitude (`"magnitude"`), and
  the combined one Deletion + Magnitude (`"deletion_magnitude"`),
  matching the manuscript. The earlier names `"activation"` and
  `"deletion_activation"` still work.
- Methods and perturbations use the manuscript’s names: FGL, GGL,
  DSS-FGL, DSS-GGL, scale-multiGGM, mGHS, DiffNetFDR, ONDSA, JRF,
  InvCov; and `"deletion"`, `"magnitude"`, `"deletion_magnitude"`. Older
  names (`JGL_BIC`, `SSJGL`, `multiGGM`, `"structural"`, `"activation"`,
  `"both"`) still work. Unknown names list the choices and suggest the
  closest one.
- [`print()`](https://rdrr.io/r/base/print.html) leads with a
  plain-language sentence, always reports how many edges truly differ
  and what share of feature pairs that is, and states where the answer
  came from and where the grid came from.
- Off-grid answers name the nearest simulated design and print the exact
  `simulate = TRUE` call, with a runtime estimate.
- New
  [`howbig_compare()`](https://mljaniczek.github.io/howbig/reference/howbig_compare.md):
  one row per method with power, achieved FDR, AUPR and source, flagging
  methods whose achieved FDR is well above target.
- New [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods
  for power, sample-size and comparison results (ggplot2 if installed,
  base graphics otherwise).
- New
  [`howbig_methods()`](https://mljaniczek.github.io/howbig/reference/howbig_methods.md),
  [`howbig_scenarios()`](https://mljaniczek.github.io/howbig/reference/howbig_scenarios.md)
  and
  [`howbig_grid_info()`](https://mljaniczek.github.io/howbig/reference/howbig_grid_info.md).
- `scenario` argument for the anchor-design variants (censoring, other
  topologies, uniform weights, Danaher-style), answered where simulated.
- New vignettes: “Which perturbation matches my study?” and “Planning a
  study” (the manuscript’s TCGA example). README and vignette numbers
  are computed from the grid, and marked provisional while it is the
  interim one.
- `data-raw/build_sysdata.R` rebuilds the grid from the production
  results in one run, using an editable name map
  (`data-raw/name_map.csv`), and stores provenance (source commit, build
  date, replicates per design).
- The simulator follows the shipped grid’s scoring choices: truth
  threshold, shared positive-definiteness boost for Magnitude, the
  Bayesian rule P(\|delta theta\| \> c), average precision; mGHS can be
  simulated.

### Earlier

- [`power_for()`](https://mljaniczek.github.io/howbig/reference/power_for.md)
  and
  [`n_for()`](https://mljaniczek.github.io/howbig/reference/n_for.md)
  answer power and sample-size questions from a precomputed simulation
  grid, interpolating along its swept axes.
- [`simulate_power()`](https://mljaniczek.github.io/howbig/reference/simulate_power.md)
  simulates designs the grid does not cover.
- The shipped grid is interim and will be replaced by the production
  grid.
