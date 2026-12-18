# data-raw/manuscript_simulations.R  (added 12 Dec 2026)
#
# The simulated numbers quoted in the manuscript's howbig section and in
# Supplementary Section supp:howbig, from simulate_power() with the grid's
# scoring choices (100 permutations for the null, as in the grid):
#   p150      FGL, p = 150, n = 1000: interpolated vs freshly simulated
#   regrid    FGL, p = 100, n = 1000: re-simulating a grid setting
#   hmean     FGL, p = 100, n = 750: balanced groups of the harmonic-mean
#             size of the grid's unequal design (500, 1500)
#   tcga126   GGL, p = 126, n = 100: the TCGA three-pathway design
#   tcga28    GGL, p = 28,  n = 100: the TCGA PI3K-only design
# Each run is saved as data-raw/manuscript_sims/<name>.rds and skipped when
# that file exists, so an interrupted run resumes.
#
# Usage, from the package root (the current howbig must be installed where
# the parallel workers find it, e.g. R_LIBS=<lib>):
#   Rscript data-raw/manuscript_simulations.R [cores] [names]

args <- commandArgs(TRUE)
cores <- if (length(args)) as.integer(args[1]) else 4L
suppressMessages(library(howbig))
runs <- list(
  p150    = list(p = 150, n = 1000, method = "FGL"),
  regrid  = list(p = 100, n = 1000, method = "FGL"),
  hmean   = list(p = 100, n = 750,  method = "FGL"),
  tcga126 = list(p = 126, n = 100,  method = "GGL"),
  tcga28  = list(p = 28,  n = 100,  method = "GGL"))
if (length(args) > 1) runs <- runs[strsplit(args[2], ",")[[1]]]
out_dir <- file.path("data-raw", "manuscript_sims")
dir.create(out_dir, showWarnings = FALSE)
for (nm in names(runs)) {
  f <- file.path(out_dir, paste0(nm, ".rds"))
  if (file.exists(f)) { message(nm, ": done earlier"); next }
  r <- runs[[nm]]
  t0 <- Sys.time()
  res <- simulate_power(p = r$p, n = r$n, method = r$method, perturbation = "deletion",
                        reps = 20L, n_perm = 100L, cores = cores, seed = 1L,
                        max_minutes = Inf, verbose = FALSE)
  attr(res, "minutes") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(res, f)
  message(sprintf("%s: power %.3f, achieved FDR %.3f, AUPR %.3f (%.0f min)", nm,
                  res$sensitivity, res$achieved_fdr, res$aupr, attr(res, "minutes")))
}
