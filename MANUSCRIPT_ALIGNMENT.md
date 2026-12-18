# howbig vs the manuscript: remaining differences and open decisions

Checked against `dina_draft_text/main.tex` (Sections 5 and 7, the TCGA
power paragraph) and `supp_methods.tex` (`supp:howbig`, `supp:designs`) at
commit `ca1def7`, and against `dina_simulation` at `944b2bf`
(`00_figure_config.R`, `00_helper_functions.R`, `15_compute_null.R`,
`03_estimate.R`, `run_finalized_production.sh`). 23 Nov 2026.

Most of the differences below are differences in the **shipped grid**,
which comes from an earlier version of the study. The rebuild script
(`data-raw/build_sysdata.R`) already uses the manuscript's choices, and the
simulator reads them from the grid, so those differences go away when the
grid is rebuilt from the production results. Items marked **DECIDE** need
Margaret.

## 1. Names

| Manuscript | howbig now | Old name (still accepted) | Notes |
|---|---|---|---|
| FGL | FGL | `JGL_BIC` | |
| GGL | GGL | `JGL_BIC_GGL` | |
| DSS-FGL | DSS-FGL | `SSJGL` | |
| DSS-GGL | DSS-GGL | `SSJGL_GGL` | |
| scale-multiGGM | scale-multiGGM | `multiGGM` | Same model: multiGGM `method = "ssvs"` (SSVS + MRF coupling, Shaddox et al. 2018) with the same hyperparameters and run length as dina_simulation's `multiGGM` config (2 chains, 5,000 burn-in, 1,000 saved, v0 = 0.0004, ...). Renamed. Its *scoring* in the current grid differs; see section 2. |
| mGHS | mGHS | | Not in the current grid (flagged as off grid). Simulation wrapper added (multiGGM `method = "mghs"`, source-study settings); smoke-tested at p = 20 only. |
| DiffNetFDR, ONDSA | DiffNetFDR, ONDSA | | Not in the current grid; no simulation wrapper (packages not installed on this machine). |
| JRF | JRF | | In the current grid, but not in the manuscript's Section 7 roster. **DECIDE** (see 4.1). |
| InvCov | InvCov | | |
| Deletion | `"deletion"` | `"structural"` | |
| Magnitude | `"magnitude"` | `"activation"` | renamed from Activation to match the manuscript |
| Deletion + Magnitude | `"deletion_magnitude"` | `"deletion_activation"`, `"both"` | |

## 2. Definitions: current grid vs manuscript

| Item | Manuscript | Current grid | After rebuild |
|---|---|---|---|
| Ground truth | \|Δθ\| > τ, τ = 10⁻¹⁰ | τ = 0.01 | τ = 10⁻¹⁰ (grid metadata and simulator). At p = 100 Deletion this adds the induced cross-module changes (manuscript: about 21 of 46 true differences). |
| Bayesian call rule | P(\|θ₁ − θ₂\| > c), c = 0.10, precision scale | scale-multiGGM: P(edge in exactly one group) (`pip_diff_edge`) | c = 0.10 (production scoring, `05c --bayes-diff-delta 0.10`); simulator uses `multiGGM::diff_summary(scale = "precision")`. |
| Bayesian ranking score | \|Δθ̂\| of posterior means | PIP-masked posterior means (mask 0.05) | posterior means |
| Tied posterior probabilities | selected or dropped together | not handled | handled in the simulator now |
| AUPR | average precision (`diff_AP`) | trapezoid (`diff_AUPR`) | build script uses `diff_AP` (falls back to `diff_AUPR` with a message) |
| Achieved FDR | mean false discovery proportion over all replicates, V / max(R, 1) (0 when a replicate makes no call) | mean over replicates with ≥ 1 call | matches the manuscript: the build script sets FDR and sensitivity to 0 for replicates with 0 calls (`diff_ncalls_inference`); the simulator uses V / max(R, 1). (Dec 2026) |
| Magnitude PD boost | shared by both groups (`-sb` settings) | group 2 only | generator follows `howbig_family$pd_boost` (shared for Magnitude, per group for Deletion) |
| Main topology | BA tree, m_pa = 1 (`SF-` settings) | BA tree, m_pa = 1 | BA tree. Earlier notes said the ship target was SF2- (m_pa = 2); the manuscript and the production run use SF- for every main setting and SF2- only in the topology sweep, so the rebuild follows the manuscript. **DECIDE: confirm.** |
| Perturbation anchor | p = 100, n = 1000 | p = 250, n = 1000 | p = 100 (from the name map). Magnitude questions at p = 250 become off grid. |
| Sample-size sweep | n = 100 ... 5000 at p = 250 | n = 250 ... 5000 at p = 250 | includes n = 100 |
| Feature-size sweep | p = 50 ... 500 at n = 1000 | same | same |
| Permutation null | B = 100, pooled, BH | B = 100 (grid) | same; `simulate_power()` defaults to `n_perm = 30` for speed (documented). **DECIDE** whether to default to 100. |
| Scenarios | censoring 5/25/50%; topology BA scale-free, ER, AR(1); uniform weights; Danaher-style; p = 2n, p = n, unequal groups | none (baseline only) | `censored_5/25/50`, `ba_scale_free`, `erdos_renyi`, `ar1_band`, `uniform_weights`, `danaher`, `danaher_cov06`; p = 2n and p = n are baseline cells at p = 100, n = 50/100; unequal groups is `n = c(500, 1500)`. Answered only where simulated; never interpolated; simulation supports baseline only. |
| No-difference control | reported as share of replicates with any call | absent | excluded from the grid (power undefined); the build script stores `any_call_share` for every cell if someone wants to expose it later |
| Differential-edge counts | grid stores them (`supp:howbig`) | absent | stored (`n_diff_mean`, `n_pairs`); until then `howbig` estimates them from its generator |

## 3. Manuscript text vs simulation code (not howbig)

- **Permutation null.** Section 5 says the labels are permuted "in one
  representative data set, simulated from one representative network".
  `15_compute_null.R` (`.one_permutation`) draws a **fresh data set** from the
  one representative network for each permutation (`set.seed(k * 7919)`,
  `gen_dat()`), then permutes. `howbig`'s simulator does the same as the code.
  **DECIDE:** fix the sentence, or the code.
- **`supp:howbig` achieved FDR** (`supp_methods.tex`, ~line 428) says
  `howbig`'s achieved FDR "currently averages only the replicates with at
  least one call". Out of date as of Dec 2026: `howbig` now uses the
  manuscript's definition, so that sentence can be removed.
- **`supp:howbig`** says the grid holds "the number of replicates that
  completed": the build script stores `n_reps` (and `n_reps_fdr`, the
  replicates with a scored FDR; equal to `n_reps` now that no-call
  replicates count as 0).

## 4. Decisions for Margaret

1. **JRF in the grid?** Section 7 lists nine methods without JRF;
   `data-raw/name_map.csv` sets `include = FALSE` for JRF to match. Flip the
   switch to keep it.
2. **The Section 7 worked example is off grid.** `power_for(p = 100,
   n = 500, ...)`, `n_for(p = 100, ...)` and `howbig_compare(p = 100,
   n = 500, ...)` all fall off the grid: the sample-size sweep is at
   p = 250, and p = 100 has only n = 50, 100 and 1000. As written they print
   "off grid" (with the simulate call). Options: (a) move the example to
   p = 250 (sample-size sweep) or to p = 100, n = 1000; (b) keep it and add
   `simulate = TRUE` (minutes for GGL, hours for the Bayesian methods in
   `howbig_compare()`); (c) add a p = 100 sample-size sweep to production.
3. **TCGA paragraph.** `power_for(p = 126, n = 100, method = "GGL",
   simulate = TRUE)` works; the pre-flight estimate is about 25 min on one
   core (runtime model from the earlier runs). The PI3K-only design
   (p = 28) also needs `simulate = TRUE`, since 28 is below the feature
   sweep.
4. **Main topology** (section 2): confirm the BA tree.
5. **`simulate_power()` default `n_perm`**: 30 (current) or 100 (manuscript).
6. **`inst/CITATION`**: placeholders for title, authors, journal, year, DOI.
7. Section 7's description of the TCGA sample sizes says "100 tumor and
   100 normal"; the planning vignette uses that.

## 5. Rebuilding the grid

When the production runs are merged on the production machine:

```bash
Rscript data-raw/build_sysdata.R \
  --results ../dina_simulation/results/simulation_results.RData --check
Rscript data-raw/build_sysdata.R \
  --results ../dina_simulation/results/simulation_results.RData
```

Then `devtools::test()`, `devtools::build_readme()`, and rebuild the
vignettes. No new export is needed from dina_simulation: the merged file
from `05d_merge_results.R` has every column the script reads (listed at the
top of the script). Optional: have `05d_merge_results.R` save
`attr(results, "source_commit")` so the commit survives copying the file to
another machine (otherwise pass `--commit`).

The script was tested end to end on the earlier results (written to a
scratch location, not to `R/sysdata.rda`), and the package was run against
the resulting new-format grid.
