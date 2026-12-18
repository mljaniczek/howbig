# Simulate power for a design

Runs an on-demand simulation for a single design cell: generate networks
and data under the grid's data-generating family, fit the method, and
score its FDR-controlled differential calls. Use this directly to answer
designs the grid does not cover (other `p`, unequal group sizes, other
FDR targets), or via `power_for(..., simulate = TRUE)`.

## Usage

``` r
simulate_power(
  p,
  n,
  method,
  perturbation = "deletion",
  fdr = 0.05,
  reps = 20L,
  n_perm = 30L,
  cores = 1L,
  seed = 1L,
  max_minutes = 60,
  scenario = "baseline",
  verbose = TRUE
)
```

## Arguments

- p:

  Number of features (genes, metabolites, ...).

- n:

  Per-group sample size; a single number, or `c(n1, n2)` for unequal
  groups.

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

  Target false-discovery rate for the differential calls.

- reps:

  Number of simulated replicates (fresh network + data each).

- n_perm:

  Number of label permutations for the null (ignored for the Bayesian
  methods). The manuscript used 100; the default of 30 is enough for the
  pooled null to resolve p-values at FDR 0.05 and is about three times
  faster.

- cores:

  Parallel worker processes. Workers are fresh R sessions (PSOCK), not
  forks, so they are safe with multithreaded BLAS such as Apple
  Accelerate; `howbig` must be installed for `cores > 1`.

- seed:

  Base seed; results are reproducible for a given seed regardless of
  `cores`.

- max_minutes:

  Refuse to start if the estimated runtime exceeds this many minutes.
  The estimate comes from per-fit timings of the production grid runs;
  raise this to run long designs deliberately.

- scenario:

  Data-generating scenario. Only `"baseline"` can be simulated in this
  version.

- verbose:

  Print progress messages.

## Value

A `howbig_power` object with `provenance = "simulated"`.

## Details

Inference matches how the grid was scored. Frequentist methods are
called against a pooled label-permutation null (one representative
network, `n_perm` permutations, Benjamini-Hochberg). The Bayesian
methods (scale-multiGGM, mGHS) call the largest set of edges whose
posterior expected FDR is at most `fdr`, using the posterior probability
that the precision entries differ by more than c (c = 0.10 in the
manuscript).

Simulation is slow: each replicate and each permutation is a full method
fit. Start with small `reps` / `n_perm` to gauge runtime.

## Examples

``` r
if (FALSE) { # \dontrun{
simulate_power(p = 100, n = 500, method = "GGL", reps = 10)
} # }
```
