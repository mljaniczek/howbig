
<!-- README.md is generated from README.Rmd. Please edit that file -->

# howbig

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

**How big a sample do you need to find what changed in a network?**

`howbig` gives power and sample-size calculations for differential
network analysis: comparing two groups’ estimated graphical models to
find the edges that differ. It is a network-native, method-aware
analogue to [pwr](https://cran.r-project.org/package=pwr).

Its answers are empirical. They come from the simulation study in our
tutorial on differential network analysis, which ran 9 methods across
sample sizes, numbers of features, and kinds of differential signal,
plus an on-demand simulator for designs the study didn’t cover. That
evidence shows things a formula would hide:

-   **Required sample sizes are large.** With 250 features, FGL needs
    more than 5,000 samples per group to detect 80% of the differential
    edges.
-   **Method choice matters, and no method wins everywhere.**
-   **Some methods lose FDR control under some kinds of change.**
    `howbig` reports the false discovery rate a method actually
    achieves, next to its power, so that problem is visible.

## Installation

    # install.packages("remotes")
    remotes::install_github("mljaniczek/howbig")

Looking up and interpolating the grid needs nothing else. To *simulate*
a method you also need its package; `dependencies = TRUE` installs them
all (several come from GitHub):

    remotes::install_github("mljaniczek/howbig", dependencies = TRUE)

## Example

You need four things: roughly how many features you’ll measure (`p`),
the number of samples per group (`n`), the method you plan to use, and
what kind of change you expect between groups. Method and perturbation
names are the ones used in the manuscript (see `howbig_methods()` and
`vignette("choosing-a-perturbation")`).

    library(howbig)

    power_for(p = 250, n = 1000, method = "FGL", perturbation = "deletion")
    #> howbig power estimate  [in grid]
    #> With 1000 samples per group and 250 features, FGL would detect about
    #> 58% of truly differential edges, while keeping the false discovery rate
    #> near 5% (achieved: 5.8%).
    #> 
    #>   Power (sensitivity) at FDR 0.05:  0.58  (10th-90th percentile 0.47-0.69)
    #>   Achieved FDR:                    0.058
    #>   AUPR (threshold-free):           0.66
    #>   Truly differential edges: about 52 of 31,125 feature pairs (0.17%).
    #>   Perturbation: Deletion (every edge in one 25-feature module is
    #>     removed in group 2).
    #>   Source: a simulated design in the grid, 100 replicates.
    #>   Grid: dina_simulation results simulation_results_20261206_142056.rds,
    #>     built 2026-12-14; 100 replicates per design.

*Power* here is **sensitivity**: the share of truly differential edges a
method detects while controlling the false discovery rate at 5%. Note
how few edges actually differ: with 250 features, about 52 of 31,125
feature pairs. That rarity is why large samples are needed.

To go the other way, ask for the sample size that reaches a target
power:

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

Compare every method at the same design, and plot their power curves:

    cmp <- howbig_compare(p = 250, n = 1000, perturbation = "deletion")
    cmp
    #> howbig method comparison
    #> Design: 250 features, 1000 samples per group, Deletion perturbation,
    #> FDR target 5%.
    #> Truly differential edges: about 52 of 31,125 feature pairs (0.17%).
    #> Among methods that keep the FDR near target, FGL has the highest power
    #> (58%).
    #> 
    #>  method         power            achieved_fdr aupr source 
    #>  FGL            0.58 (0.47-0.69) 0.058        0.66 in grid
    #>  GGL            0.53 (0.41-0.64) 0.043        0.71 in grid
    #>  DSS-FGL        0.50 (0.40-0.62) 0.039        0.61 in grid
    #>  DSS-GGL        0.50 (0.38-0.62) 0.049        0.65 in grid
    #>  DiffNetFDR     0.42 (0.30-0.55) 0.042        0.52 in grid
    #>  ONDSA          0.37 (0.28-0.50) 0.043        0.48 in grid
    #>  scale-multiGGM 0.56 (0.46-0.70) 0.091        0.69 in grid
    #>  mGHS           0.55 (0.45-0.68) 0.065        0.72 in grid
    #>  InvCov         0.32 (0.21-0.42) 0.056        0.41 in grid
    #> Grid: dina_simulation results simulation_results_20261206_142056.rds,
    #> built 2026-12-14; 100 replicates per design.
    plot(cmp)

<img src="man/figures/README-compare-1.png" alt="Power against samples per group for each method in the grid at p = 250, with the design n = 1000 marked on each curve." width="100%" />

## What the grid covers

Before you ask, see what was simulated. Each point below is a simulated
design (for the Deletion perturbation in the main scenario unless
labeled); answers between points of the two sweeps are interpolated, and
anything else is simulated on request.

    cov <- howbig_coverage("FGL")
    cov[, c("perturbation", "scenario", "p", "n", "n2", "sensitivity_mean", "n_reps")]
    #>          perturbation        scenario   p    n   n2 sensitivity_mean n_reps
    #> 1            deletion        baseline  50 1000 1000       0.85648131    100
    #> 2            deletion        baseline 100   50   50       0.02940469    100
    #> 3            deletion        baseline 100  100  100       0.16833933    100
    #> 4            deletion        baseline 100  500 1500       0.61001442    100
    #> 5            deletion        baseline 100 1000 1000       0.69118301    100
    #> 6            deletion        baseline 200 1000 1000       0.61059555    100
    #> 7            deletion        baseline 250  100  100       0.08212062    100
    #> 8            deletion        baseline 250  250  250       0.26926391    100
    #> 9            deletion        baseline 250  500  500       0.40657644    100
    #> 10           deletion        baseline 250 1000 1000       0.58040713    100
    #> 11           deletion        baseline 250 2000 2000       0.67379105    100
    #> 12           deletion        baseline 250 5000 5000       0.78515762    100
    #> 13           deletion        baseline 300 1000 1000       0.55165118    100
    #> 14           deletion        baseline 500 1000 1000       0.51946436    100
    #> 15           deletion        ar1_band 100 1000 1000       0.11416667    100
    #> 16           deletion   ba_scale_free 100 1000 1000       0.55026646    100
    #> 17           deletion     censored_25 100 1000 1000       0.63525941    100
    #> 18           deletion      censored_5 100 1000 1000       0.66347277    100
    #> 19           deletion     censored_50 100 1000 1000       0.56765678    100
    #> 20           deletion         danaher 100 1000 1000       0.99375000    100
    #> 21           deletion   danaher_cov06 100 1000 1000       0.10196667    100
    #> 22           deletion     erdos_renyi 100 1000 1000       0.56450113    100
    #> 23           deletion uniform_weights 100 1000 1000       0.75746581    100
    #> 24          magnitude        baseline 100 1000 1000       0.81875000    100
    #> 25 deletion_magnitude        baseline 100 1000 1000       0.70279455    100

<img src="man/figures/README-coverage-1.png" alt="Scatter plot of the simulated designs: features p against samples per group n, log scale. The sample-size sweep is a vertical line of points at one p and the feature-size sweep a horizontal line at n = 1000; other perturbations, scenarios and design variants appear as separately marked points." width="100%" />

Interpolation happens only *along* a sweep: between sample sizes at p =
250, or between feature counts at n = 1000. `howbig` does not
interpolate between the two sweeps; it simulates instead.

## How answers are produced

Every answer states where it came from:

| Provenance   | Meaning                                                                                                                   | Speed            |
|--------------|---------------------------------------------------------------------------------------------------------------------------|------------------|
| in grid      | A simulated design (typically 100 replicates)                                                                             | instant          |
| interpolated | Between two designs of the sample-size or feature-size sweep                                                              | instant          |
| simulated    | A fresh simulation of your exact design                                                                                   | minutes to hours |
| off grid     | Not answerable from the grid; `howbig` says why, names the nearest simulated design, and gives the call to simulate yours | \-               |

    power_for(p = 150, n = 1500, method = "FGL")
    #> howbig power estimate  [OFF GRID]
    #> howbig can't answer this design from the simulation grid: p = 150 with
    #> n = 1500 is on neither sweep (sample size varies at p = 250; features
    #> vary at n = 1000).
    #> 
    #>   Truly differential edges: about 50 of 11,175 feature pairs (0.45%).
    #>   Perturbation: Deletion (every edge in one 25-feature module is
    #>     removed in group 2).
    #>   Nearest simulated design for FGL: p = 200, n = 1000 (Deletion, power
    #>     61%).
    #>   To simulate your exact design (roughly 18 min on one core), run:
    #>     power_for(p = 150, n = 1500, method = "FGL", perturbation = "deletion", simulate = TRUE)
    #>   Source: not available from the grid.

Rerunning with `simulate = TRUE` simulates that design, as do unequal
group sizes (`n = c(600, 1400)`) and FDR targets other than 5%. Each
simulation estimates its runtime before it starts and refuses to start
runs longer than `max_minutes`.

The grid’s provenance travels with it:

    howbig_grid_info()
    #> howbig simulation grid
    #>   Grid: dina_simulation results simulation_results_20261206_142056.rds,
    #>     built 2026-12-14; 100 replicates per design.
    #>   224 cells; methods: FGL, GGL, DSS-FGL, DSS-GGL, DiffNetFDR, ONDSA, scale-multiGGM, mGHS, InvCov
    #>   perturbations: Deletion, Magnitude, Deletion + Magnitude
    #>   scenarios: ar1_band, ba_scale_free, baseline, censored_25, censored_5, censored_50, danaher, danaher_cov06, erdos_renyi, uniform_weights
    #>   FDR target 0.05; truth |delta theta| > 1e-10

## Learn more

-   [Get
    started](https://mljaniczek.github.io/howbig/articles/howbig.html):
    power, sample size, comparison and simulation.
-   [Which perturbation matches my
    study?](https://mljaniczek.github.io/howbig/articles/choosing-a-perturbation.html)
-   [Planning a
    study](https://mljaniczek.github.io/howbig/articles/planning-a-study.html):
    a worked example based on the manuscript’s TCGA breast cancer
    analysis.
-   [Methodology](https://mljaniczek.github.io/howbig/articles/methodology.html):
    how the networks are generated, how each method is scored, and how
    `howbig` was validated.

Results are summarized and wrangled with the
[`ggmtools`](https://github.com/mljaniczek/ggmtools) package; the
methods are fitted with `JGL`, `spikeyglass`, `multiGGM` and `iJRFNet`.
To cite `howbig`, run `citation("howbig")`.
