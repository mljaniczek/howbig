#' Compare methods side by side for one design
#'
#' Runs [power_for()] for every method in the grid (or the ones you list)
#' at the same design and returns one tidy row per method: power, its
#' 10th-90th percentile range, the achieved FDR, the AUPR, and where the
#' answer came from. Methods whose achieved FDR is well above the target
#' (more than twice it) are flagged, because their power is partly bought
#' with false calls.
#'
#' @inheritParams power_for
#' @param methods Methods to compare; defaults to every method in the grid.
#' @param simulate Passed to [power_for()]. With `TRUE`, off-grid designs are
#'   simulated for every method, which can take hours.
#' @param ... Passed to [power_for()] (and on to [simulate_power()]).
#'
#' @return A data frame of class `howbig_compare`, one row per method, with
#'   columns `method`, `power`, `power_lo`, `power_hi`, `achieved_fdr`,
#'   `fdr_above_target`, `aupr`, `source` and `n_reps`. The design and the
#'   number of truly differential edges are attached as attributes.
#'   Printing it gives a short summary; [plot()][plot.howbig_compare] draws
#'   every method's power curve in one panel.
#' @examples
#' howbig_compare(p = 250, n = 1000, perturbation = "deletion")
#' @export
howbig_compare <- function(p, n, perturbation = "deletion",
                           fdr = .HOWBIG_FDR_TARGET, scenario = "baseline",
                           methods = NULL, simulate = FALSE, ...) {
  perturbation <- .normalize_perturbation(perturbation)
  scenario <- .normalize_scenario(scenario)
  methods <- if (is.null(methods)) .grid_methods()
             else unique(vapply(methods, .normalize_method, character(1)))
  res <- lapply(methods, function(m)
    power_for(p = p, n = n, method = m, perturbation = perturbation,
              fdr = fdr, scenario = scenario, simulate = simulate, ...))
  out <- data.frame(
    method = methods,
    power = vapply(res, `[[`, numeric(1), "sensitivity"),
    power_lo = vapply(res, `[[`, numeric(1), "sensitivity_lo"),
    power_hi = vapply(res, `[[`, numeric(1), "sensitivity_hi"),
    achieved_fdr = vapply(res, `[[`, numeric(1), "achieved_fdr"),
    aupr = vapply(res, `[[`, numeric(1), "aupr"),
    source = vapply(res, function(r) r$provenance, character(1)),
    n_reps = vapply(res, function(r) as.numeric(r$n_reps), numeric(1)),
    stringsAsFactors = FALSE)
  out$fdr_above_target <- vapply(out$achieved_fdr, .miscalibrated, logical(1),
                                 target = fdr)
  out <- out[, c("method", "power", "power_lo", "power_hi", "achieved_fdr",
                 "fdr_above_target", "aupr", "source", "n_reps")]
  de <- .diff_edges(p, perturbation, scenario)
  structure(out, class = c("howbig_compare", "data.frame"),
            design = list(p = p, n = n, perturbation = perturbation,
                          scenario = scenario, fdr_target = fdr),
            n_diff = de$n_diff, n_pairs = de$n_pairs, diff_share = de$share,
            notes = unique(unlist(lapply(res, `[[`, "off_reason"))))
}

#' @export
print.howbig_compare <- function(x, digits = 2, ...) {
  d <- attr(x, "design")
  cat("howbig method comparison\n")
  .wrap(sprintf(
    "Design: %g features, %s samples per group, %s perturbation, FDR target %.0f%%.",
    d$p, .fmt_n(d$n), .pert_label(d$perturbation), 100 * d$fdr_target))
  .wrap(sprintf("Truly differential edges: %s.",
                .diff_edges_text(attr(x, "n_diff"), attr(x, "n_pairs"),
                                 attr(x, "diff_share"))))
  ok <- is.finite(x$power) & !x$fdr_above_target
  if (any(ok)) {
    best <- x[ok, ][which.max(x$power[ok]), ]
    .wrap(sprintf(paste0("Among methods that keep the FDR near target, %s has ",
                         "the highest power (%.0f%%)."),
                  best$method, 100 * best$power))
  }
  cat("\n")
  tab <- data.frame(
    method = x$method,
    power = ifelse(is.finite(x$power),
                   sprintf("%.2f (%.2f-%.2f)", x$power, x$power_lo, x$power_hi),
                   "-"),
    achieved_fdr = ifelse(is.finite(x$achieved_fdr),
                          sprintf("%.3f%s", x$achieved_fdr,
                                  ifelse(x$fdr_above_target, " !", "")), "-"),
    aupr = ifelse(is.finite(x$aupr), sprintf("%.2f", x$aupr), "-"),
    source = sub("simulate_required", "off grid", sub("_", " ", x$source)),
    stringsAsFactors = FALSE)
  print(tab, row.names = FALSE, right = FALSE)
  if (any(x$fdr_above_target)) {
    cat("\n")
    k <- sum(x$fdr_above_target)
    .wrap(sprintf(paste0("! Achieved FDR is more than twice the %.0f%% target for ",
                         "%s, so some of %s power comes from false calls. ",
                         "Prefer a method that keeps the FDR near target."),
                  100 * d$fdr_target,
                  paste(x$method[x$fdr_above_target], collapse = ", "),
                  if (k == 1) "its" else "their"))
  }
  if (any(x$source == "simulate_required")) {
    .wrap(sprintf("Off grid: %s. Use simulate = TRUE to simulate it.",
                  paste(attr(x, "notes"), collapse = "; ")))
  }
  .wrap(.grid_provenance_line())
  invisible(x)
}
