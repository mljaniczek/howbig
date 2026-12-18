#' Power (sensitivity) for a given design
#'
#' Estimates the power of a differential network analysis at a given sample
#' size and number of features, where **power is the sensitivity**: the
#' share of truly differential edges a method calls differential while
#' controlling the false discovery rate (FDR) at a target. The FDR the method
#' actually achieved is reported alongside, because several methods do not
#' control it in every setting.
#'
#' Answers come from a precomputed simulation grid where possible. Designs
#' that were simulated are returned exactly; designs between two points of
#' the sample-size or feature-size sweep are interpolated. Anything else
#' (other combinations of `p` and `n`, unequal group sizes, FDR targets
#' other than the grid's 0.05) is flagged as off-grid, with the nearest
#' simulated design and the exact call to simulate yours. With
#' `simulate = TRUE` it is answered by on-demand simulation (see
#' [simulate_power()]).
#'
#' @param p Number of features (genes, metabolites, ...).
#' @param n Samples per group; a single number, or `c(n1, n2)` for unequal
#'   groups.
#' @param method Method name, as in the manuscript: `"FGL"`, `"GGL"`,
#'   `"DSS-FGL"`, `"DSS-GGL"`, `"scale-multiGGM"`, `"mGHS"`,
#'   `"DiffNetFDR"`, `"ONDSA"`, `"JRF"` or `"InvCov"`. The source study's
#'   internal names (`"JGL_BIC"`, `"SSJGL"`, ...) also work. See
#'   [howbig_methods()].
#' @param perturbation The kind of change you expect between groups:
#'   `"deletion"` (a module's edges disappear), `"magnitude"` (a module's
#'   edges strengthen; nothing appears or disappears) or
#'   `"deletion_magnitude"` (both, in different modules), as in the
#'   manuscript. The older names `"activation"`, `"deletion_activation"`,
#'   `"structural"` and `"both"` also work. See
#'   `vignette("choosing-a-perturbation")`.
#' @param fdr Target false discovery rate. The grid is scored at `0.05`;
#'   other targets require simulation.
#' @param scenario Data-generating scenario; `"baseline"` (the main design)
#'   unless you want one of the variants in [howbig_scenarios()], which are
#'   available only where they were simulated.
#' @param simulate If `TRUE`, answer off-grid designs by on-demand
#'   simulation (slow). If `FALSE` (default), they are flagged instead.
#' @param ... Passed to [simulate_power()] when simulating (e.g. `reps`,
#'   `n_perm`, `cores`, `seed`).
#'
#' @return An object of class `howbig_power`: a list with the sensitivity
#'   estimate and its 10th-90th percentile range across simulated networks,
#'   the achieved FDR, the AUPR, the number and share of truly differential
#'   edges, where the answer came from (`provenance`), and notes. Printing it
#'   gives a plain-language summary; [plot()][plot.howbig_power] draws the
#'   power curve.
#' @examples
#' power_for(p = 250, n = 1000, method = "FGL")
#' power_for(p = 250, n = 1500, method = "FGL")   # interpolated
#' power_for(p = 150, n = 1500, method = "FGL")   # off the grid: flagged
#' @export
power_for <- function(p, n, method,
                      perturbation = "deletion",
                      fdr = .HOWBIG_FDR_TARGET,
                      scenario = "baseline",
                      simulate = FALSE, ...) {
  stopifnot(length(p) == 1L, length(n) %in% 1:2, is.numeric(p), is.numeric(n),
            p > 0, all(n > 0), is.numeric(fdr), fdr > 0, fdr < 1)
  method <- .normalize_method(method)
  perturbation <- .normalize_perturbation(perturbation)
  scenario <- .normalize_scenario(scenario)
  n_groups <- n                      # keep c(n1, n2) for the simulator
  n1 <- n[1]; n2 <- n[length(n)]

  # Reasons the grid cannot answer, independent of where (p, n) falls.
  grid_fdr <- .fdr_target()
  off_reason <- c(
    if (!method %in% .grid_methods())
      sprintf("%s is not in the current grid", method),
    if (!isTRUE(all.equal(fdr, grid_fdr)))
      sprintf("FDR target %.2f (the grid is scored at %.2f)", fdr, grid_fdr)
  )
  cls <- if (length(off_reason)) list(kind = "simulate_required")
         else .classify(method, p, n1, perturbation, scenario, n2)
  if (cls$kind == "simulate_required" && !length(off_reason)) {
    off_reason <- .off_grid_reason(p, n_groups, perturbation, scenario)
  }

  if (cls$kind == "simulate_required" && isTRUE(simulate)) {
    return(simulate_power(p = p, n = n_groups, method = method,
                          perturbation = perturbation, fdr = fdr,
                          scenario = scenario, ...))
  }

  vals <- if (cls$kind == "in_grid") {
    as.list(.grid_cell(method, p, n1, perturbation, scenario, n2))
  } else if (cls$kind == "interpolated") {
    .interp_cell(method, cls$axis, at = if (cls$axis == "n") n1 else p)
  } else {
    NULL
  }

  de <- .diff_edges(p, perturbation, scenario)
  res <- list(
    method = method, p = p, n = n_groups, perturbation = perturbation,
    scenario = scenario, fdr_target = fdr, provenance = cls$kind,
    axis = cls$axis %||% NA_character_,
    sensitivity = NA_real_, sensitivity_lo = NA_real_, sensitivity_hi = NA_real_,
    achieved_fdr = NA_real_, aupr = NA_real_, n_reps = NA_integer_,
    n_diff = de$n_diff, n_pairs = de$n_pairs, diff_share = de$share,
    nearest = NULL, simulate_call = NULL, off_reason = NULL,
    notes = character(0)
  )
  if (method == "InvCov" && min(n_groups) <= p) {
    res$notes <- c(res$notes, sprintf(
      "InvCov is undefined when a group has no more samples than features (n = %s, p = %g).",
      .fmt_n(n_groups), p))
  }

  if (is.null(vals)) {
    res$off_reason <- off_reason
    if (method %in% .grid_methods()) {
      nc <- .nearest_cell(method, p, n1, perturbation, scenario)
      if (!is.null(nc)) res$nearest <- as.list(nc)
    }
    if (.method_info(method)$simulate && scenario == "baseline") {
      res$simulate_call <- .simulate_call("power_for", p, n_groups, method,
                                          perturbation, fdr)
      res$simulate_minutes <- .estimate_minutes(method, p, n_groups,
                                                20L + if (method %in% .BAYES_METHODS) 0L else 30L,
                                                1L)
    }
    return(structure(res, class = "howbig_power"))
  }

  res$sensitivity    <- vals$sensitivity_mean
  res$sensitivity_lo <- vals$sensitivity_q10
  res$sensitivity_hi <- vals$sensitivity_q90
  res$achieved_fdr   <- vals$achieved_fdr_mean
  res$aupr           <- vals$aupr_mean
  res$n_reps         <- vals$n_reps

  if (is.finite(res$n_reps) && res$n_reps < 20) {
    res$notes <- c(res$notes, sprintf(
      "this design rests on only %d simulated replicates; treat it as rough.",
      res$n_reps))
  }
  # Metric hole: some cells have AUPR but no scored FDR-controlled calls.
  if (!is.finite(res$sensitivity) && is.finite(res$aupr)) {
    res$notes <- c(res$notes, paste0(
      "power at the FDR target was not scored for this design; AUPR is shown ",
      "as a threshold-free fallback. simulate_power() can estimate power here."))
  }
  if (.miscalibrated(res$achieved_fdr, res$fdr_target)) {
    res$notes <- c(res$notes, .fdr_warning_text(method, res$achieved_fdr,
                                                res$fdr_target))
  }
  structure(res, class = "howbig_power")
}

# Why a balanced/unbalanced (p, n) is off the grid, in words.
.off_grid_reason <- function(p, n, perturbation, scenario) {
  meta <- .grid_meta()
  if (length(n) == 2L && n[1] != n[2]) {
    return(sprintf("unequal groups (n = %g and %g) were simulated only at one design",
                   n[1], n[2]))
  }
  if (scenario != "baseline")
    return(sprintf("the %s scenario was simulated only at its own designs",
                   scenario))
  if (perturbation != "deletion")
    return(sprintf("%s was simulated only at its own designs, not along the sweeps",
                   .pert_label(perturbation)))
  sprintf(paste0("p = %g with n = %g is on neither sweep (sample size varies ",
                 "at p = %g; features vary at n = %g)"),
          p, n[1], meta$n_arm_p, meta$p_arm_n)
}

.provenance_text <- function(x) {
  meta <- .grid_meta()
  switch(x$provenance,
    in_grid = "a simulated design in the grid",
    interpolated = if (identical(x$axis, "n"))
      sprintf("interpolated along the sample-size sweep (p = %g) of the grid",
              meta$n_arm_p)
      else sprintf("interpolated along the feature-size sweep (n = %g) of the grid",
                   meta$p_arm_n),
    simulated = "simulated for this exact design",
    simulate_required = "not available from the grid")
}

# "about 24 of 31,125 feature pairs (0.08%)"
.diff_edges_text <- function(n_diff, n_pairs, share) {
  if (!is.finite(n_diff)) return(sprintf("unknown, out of %s feature pairs",
                                         format(n_pairs, big.mark = ",")))
  pct <- 100 * share
  sprintf("about %s of %s feature pairs (%s%%)",
          format(round(n_diff), big.mark = ","),
          format(n_pairs, big.mark = ","),
          formatC(pct, digits = if (pct < 0.1) 2 else if (pct < 1) 2 else 1,
                  format = "f"))
}

# The headline sentence for a power estimate.
.power_sentence <- function(x) {
  design <- sprintf("With %s samples per group and %g features", .fmt_n(x$n), x$p)
  if (x$provenance == "simulate_required") {
    return(sprintf("howbig can't answer this design from the simulation grid: %s.",
                   paste(x$off_reason, collapse = "; ")))
  }
  if (!is.finite(x$sensitivity)) {
    if (is.finite(x$aupr))
      return(sprintf(paste0("%s, power at the FDR target was not scored for %s; ",
                            "its AUPR (threshold-free ranking quality) is %.2f."),
                     design, x$method, x$aupr))
    return(sprintf("%s, no estimate is available for %s.", design, x$method))
  }
  pw <- sprintf("%s, %s would detect about %.0f%% of truly differential edges",
                design, x$method, 100 * x$sensitivity)
  if (!is.finite(x$achieved_fdr)) {
    sprintf("%s at a %.0f%% FDR target (achieved FDR not available).",
            pw, 100 * x$fdr_target)
  } else if (.miscalibrated(x$achieved_fdr, x$fdr_target)) {
    sprintf(paste0("%s, but it would not keep the false discovery rate near ",
                   "%.0f%% (achieved: %.1f%%)."),
            pw, 100 * x$fdr_target, 100 * x$achieved_fdr)
  } else {
    sprintf("%s, while keeping the false discovery rate near %.0f%% (achieved: %.1f%%).",
            pw, 100 * x$fdr_target, 100 * x$achieved_fdr)
  }
}

.wrap <- function(txt, indent = 0, exdent = indent) {
  cat(strwrap(txt, width = 0.9 * getOption("width", 80), indent = indent,
              exdent = exdent), sep = "\n")
}

#' @export
print.howbig_power <- function(x, ...) {
  tag <- switch(x$provenance,
                in_grid = "in grid", interpolated = "interpolated",
                simulated = "simulated", simulate_required = "OFF GRID")
  cat(sprintf("howbig power estimate  [%s]\n", tag))
  .wrap(.power_sentence(x))
  cat("\n")
  if (is.finite(x$sensitivity)) {
    cat(sprintf("  Power (sensitivity) at FDR %.2f:  %.2f  (10th-90th percentile %.2f-%.2f)\n",
                x$fdr_target, x$sensitivity, x$sensitivity_lo, x$sensitivity_hi))
    if (is.finite(x$sensitivity_mcse %||% NA_real_))
      cat(sprintf("  Monte Carlo SE of the mean:      %.3f\n", x$sensitivity_mcse))
    flag <- if (.miscalibrated(x$achieved_fdr, x$fdr_target)) "  <- above target"
            else ""
    cat(sprintf("  Achieved FDR:                    %.3f%s\n", x$achieved_fdr, flag))
  }
  if (is.finite(x$aupr))
    cat(sprintf("  AUPR (threshold-free):           %.2f\n", x$aupr))
  .wrap(sprintf("Truly differential edges: %s.",
                .diff_edges_text(x$n_diff, x$n_pairs, x$diff_share)), 2, 4)
  .wrap(sprintf("Perturbation: %s (%s).", .pert_label(x$perturbation),
                .HOWBIG_PERT_TABLE$description[
                  match(x$perturbation, .HOWBIG_PERT_TABLE$perturbation)]), 2, 4)
  if (!identical(x$scenario, "baseline"))
    .wrap(sprintf("Scenario: %s.", .scenario_label(x$scenario)), 2, 4)

  if (x$provenance == "simulate_required") {
    if (!is.null(x$nearest)) {
      nc <- x$nearest
      pw <- if (is.finite(nc$sensitivity_mean))
        sprintf("power %.0f%%", 100 * nc$sensitivity_mean)
        else sprintf("AUPR %.2f", nc$aupr_mean)
      .wrap(sprintf("Nearest simulated design for %s: p = %g, n = %s (%s, %s).",
                    x$method, nc$p, .fmt_n(c(nc$n, nc$n2)),
                    .pert_label(nc$perturbation), pw), 2, 4)
    }
    if (!is.null(x$simulate_call)) {
      cat(sprintf("  To simulate your exact design (roughly %s on one core), run:\n",
                  .fmt_minutes(x$simulate_minutes %||% 0)))
      cat("    ", x$simulate_call, "\n", sep = "")
    } else if (!.method_info(x$method)$simulate) {
      .wrap(sprintf("howbig cannot simulate %s yet.", x$method), 2, 4)
    }
  }

  src <- sprintf("Source: %s", .provenance_text(x))
  if (is.finite(x$n_reps) && x$provenance != "simulate_required") {
    src <- paste0(src, sprintf(", %d replicates", x$n_reps))
    if (x$provenance == "simulated")
      src <- paste0(src, sprintf(" (%s; %.1f min)",
                                 if (is.na(x$n_perm)) "posterior FDR"
                                 else sprintf("%d-permutation null", x$n_perm),
                                 x$runtime_sec / 60))
  }
  .wrap(paste0(src, "."), 2, 4)
  if (x$provenance %in% c("in_grid", "interpolated"))
    .wrap(.grid_provenance_line(), 2, 4)
  for (nt in x$notes) .wrap(paste("Note:", nt), 2, 4)
  invisible(x)
}
