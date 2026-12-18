# Internal utilities: shared constants and small helpers.

`%||%` <- function(x, y) if (is.null(x)) y else x

# Default FDR target (the manuscript's alpha). The grid's own scoring
# target is read from its metadata by .fdr_target().
.HOWBIG_FDR_TARGET <- 0.05

# Monotone (or linear, for 2 points) interpolation of `y` at `at`, with NO
# extrapolation: returns NA when `at` falls outside the finite support.
# `x` is expected already on the interpolation scale (e.g. log(n)).
.interp <- function(x, y, at) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 2L) return(NA_real_)
  o <- order(x); x <- x[o]; y <- y[o]
  if (at < min(x) - 1e-9 || at > max(x) + 1e-9) return(NA_real_)
  if (length(x) == 2L) return(stats::approx(x, y, xout = at)$y)
  stats::splinefun(x, y, method = "monoH.FC")(at)
}

# Is achieved FDR far enough above target to warn the user? "Well above"
# means more than twice the target (0.10 at the default 0.05), the same
# line the manuscript's figures mark.
.miscalibrated <- function(achieved_fdr, target = .HOWBIG_FDR_TARGET) {
  is.finite(achieved_fdr) && achieved_fdr > 2 * target
}

# Plain-language consequence of an FDR above target.
.fdr_warning_text <- function(method, achieved_fdr, target) {
  sprintf(paste0(
    "%s's achieved FDR (%.0f%%) is well above the %.0f%% target: about %d in ",
    "every 10 edges it calls differential would be false, so its power ",
    "looks better than it is."),
    method, 100 * achieved_fdr, 100 * target,
    max(1L, as.integer(round(10 * achieved_fdr))))
}

# Format a design's group sizes.
.fmt_n <- function(n) {
  if (length(n) == 2L && n[1] != n[2]) sprintf("%g and %g", n[1], n[2])
  else sprintf("%g", n[1])
}

# Exact call a user can paste to simulate an off-grid design.
.simulate_call <- function(fun = "power_for", p, n, method, perturbation,
                           fdr = .HOWBIG_FDR_TARGET, extra = NULL) {
  n_txt <- if (length(n) == 2L && n[1] != n[2])
    sprintf("c(%g, %g)", n[1], n[2]) else sprintf("%g", n[1])
  args <- c(sprintf("p = %g", p),
            if (fun == "n_for") sprintf("power = %s", n_txt)
            else sprintf("n = %s", n_txt),
            sprintf("method = \"%s\"", method),
            sprintf("perturbation = \"%s\"", perturbation),
            if (!isTRUE(all.equal(fdr, .HOWBIG_FDR_TARGET)))
              sprintf("fdr = %g", fdr),
            extra, "simulate = TRUE")
  sprintf("%s(%s)", fun, paste(args, collapse = ", "))
}
