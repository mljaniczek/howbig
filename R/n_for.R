#' Required sample size for a target power
#'
#' Inverts [power_for()]: finds the smallest number of samples per group
#' that reaches a target power (sensitivity) with `p` features.
#'
#' From the grid, the inversion uses the sample-size sweep, which exists at
#' one feature count (see [howbig_grid_info()]) for the Deletion
#' perturbation at FDR 0.05. Other designs are flagged as off-grid, with the
#' exact call to simulate them; with `simulate = TRUE` they are answered by
#' simulating power at `n_points` log-spaced sample sizes across `n_range`,
#' smoothing the curve to be monotone, and inverting it.
#'
#' @inheritParams power_for
#' @param power Target power (sensitivity), between 0 and 1.
#' @param simulate If `TRUE`, answer off-grid designs by simulation (slow:
#'   `n_points` full [simulate_power()] runs).
#' @param n_range,n_points Samples per group searched when simulating.
#' @param ... Passed to [simulate_power()] (e.g. `reps`, `n_perm`, `cores`).
#'
#' @return An object of class `howbig_n`: the required `n` per group,
#'   where the answer came from, the `n` range searched, the power curve
#'   used, and notes. Printing it gives a plain-language summary;
#'   [plot()][plot.howbig_n] draws the curve with the answer marked.
#' @examples
#' n_for(p = 250, power = 0.8, method = "FGL")
#' @export
n_for <- function(p, power = 0.8, method,
                  perturbation = "deletion",
                  fdr = .HOWBIG_FDR_TARGET,
                  scenario = "baseline",
                  simulate = FALSE, n_range = c(100, 5000), n_points = 5L,
                  ...) {
  stopifnot(length(p) == 1L, is.numeric(p), p > 0,
            length(power) == 1L, power > 0, power < 1)
  method <- .normalize_method(method)
  perturbation <- .normalize_perturbation(perturbation)
  scenario <- .normalize_scenario(scenario)
  meta <- .grid_meta()

  de <- .diff_edges(p, perturbation, scenario)
  res <- list(method = method, p = p, power = power,
              perturbation = perturbation, scenario = scenario,
              fdr_target = fdr, provenance = "simulate_required", n = NA_real_,
              achieved_fdr = NA_real_,
              n_range = c(NA_real_, NA_real_), curve = NULL,
              n_diff = de$n_diff, n_pairs = de$n_pairs, diff_share = de$share,
              simulate_call = NULL, notes = character(0))

  on_arm <- p == meta$n_arm_p && .on_sweeps(perturbation, scenario, 1, 1) &&
    isTRUE(all.equal(fdr, .fdr_target())) && method %in% .grid_methods()
  if (!on_arm) {
    if (isTRUE(simulate)) {
      if (scenario != "baseline")
        stop("Simulation is available only for the baseline scenario.",
             call. = FALSE)
      return(.n_for_simulated(res, n_range, n_points, ...))
    }
    why <- c(
      if (!method %in% .grid_methods())
        sprintf("%s is not in the current grid", method),
      if (p != meta$n_arm_p)
        sprintf("the grid's sample-size sweep is at p = %g, not p = %g",
                meta$n_arm_p, p),
      if (!.on_sweeps(perturbation, scenario, 1, 1))
        sprintf("the sample-size sweep uses the Deletion perturbation in the baseline scenario"),
      if (!isTRUE(all.equal(fdr, .fdr_target())))
        sprintf("the grid is scored at FDR %.2f", .fdr_target()))
    res$notes <- c(res$notes, paste0("not answerable from the grid: ",
                                     paste(why, collapse = "; "), "."))
    if (.method_info(method)$simulate && scenario == "baseline")
      res$simulate_call <- .simulate_call("n_for", p, power, method,
                                          perturbation, fdr)
    return(structure(res, class = "howbig_n"))
  }

  arm <- .arm_table(method, "n")
  arm <- arm[is.finite(arm$sensitivity_mean), ]
  if (nrow(arm) < 2L) {
    res$notes <- c(res$notes, "too few scored points on the sample-size sweep to invert.")
    return(structure(res, class = "howbig_n"))
  }
  arm <- arm[order(arm$n), ]
  res$n_range <- range(arm$n)
  s <- arm$sensitivity_mean
  res$curve <- data.frame(n = arm$n, sensitivity = s,
                          achieved_fdr = arm$achieved_fdr_mean)

  if (power <= min(s)) {
    res$n <- min(arm$n); res$provenance <- "in_grid"
    res$achieved_fdr <- arm$achieved_fdr_mean[1]
    res$notes <- c(res$notes, sprintf(
      "the target is already reached at the smallest simulated sample size (%g per group); fewer samples may suffice.",
      min(arm$n)))
    return(structure(res, class = "howbig_n"))
  }
  if (power > max(s)) {
    res$notes <- c(res$notes, sprintf(
      "even the largest simulated sample size (%g per group) gives only %.0f%% power, so more than %g per group is needed.",
      max(arm$n), 100 * max(s), max(arm$n)))
    if (.method_info(method)$simulate)
      res$simulate_call <- .simulate_call(
        "n_for", p, power, method, perturbation, fdr,
        extra = sprintf("n_range = c(%g, %g)", max(arm$n), 4 * max(arm$n)))
    return(structure(res, class = "howbig_n"))
  }

  f <- stats::splinefun(log(arm$n), s, method = "monoH.FC")
  root <- stats::uniroot(function(ln) f(ln) - power,
                         interval = log(range(arm$n)))$root
  res$n <- ceiling(exp(root))
  res$provenance <- if (res$n %in% arm$n) "in_grid" else "interpolated"
  res$achieved_fdr <- .interp(log(arm$n), arm$achieved_fdr_mean, log(res$n))
  if (.miscalibrated(res$achieved_fdr, fdr))
    res$notes <- c(res$notes, .fdr_warning_text(method, res$achieved_fdr, fdr))
  structure(res, class = "howbig_n")
}

# Simulated search: power at log-spaced n, isotonic smoothing (simulated
# points are noisy and power must be non-decreasing in n), linear inversion
# on log(n).
.n_for_simulated <- function(res, n_range, n_points, ...) {
  stopifnot(length(n_range) == 2L, n_range[1] < n_range[2], n_points >= 3)
  n_grid <- unique(round(exp(seq(log(n_range[1]), log(n_range[2]),
                                 length.out = n_points))))
  sims <- lapply(n_grid, function(nn) {
    message(sprintf("howbig: n_for simulating n = %g ...", nn))
    simulate_power(p = res$p, n = nn, method = res$method,
                   perturbation = res$perturbation, fdr = res$fdr_target,
                   ...)
  })
  sens <- vapply(sims, function(s) s$sensitivity, numeric(1))
  afdr <- vapply(sims, function(s) s$achieved_fdr, numeric(1))
  ok <- is.finite(sens)
  mono <- rep(NA_real_, length(sens))
  if (sum(ok) >= 2L) mono[ok] <- stats::isoreg(log(n_grid[ok]), sens[ok])$yf
  res$curve <- data.frame(n = n_grid, sensitivity = sens, monotone = mono,
                          achieved_fdr = afdr)
  res$n_range <- range(n_grid)
  res$provenance <- "simulated"

  if (sum(ok) < 2L) {
    res$notes <- c(res$notes, "too few successful simulations to invert.")
  } else if (res$power > max(mono, na.rm = TRUE)) {
    res$notes <- c(res$notes, sprintf(
      "target power %.2f not reached by n = %g (best %.2f); widen n_range.",
      res$power, max(n_grid), max(mono, na.rm = TRUE)))
  } else if (res$power <= min(mono, na.rm = TRUE)) {
    res$n <- min(n_grid[ok])
    res$notes <- c(res$notes, sprintf(
      "target power is reached at or below the smallest n searched (%g).",
      min(n_grid[ok])))
  } else {
    # first crossing of the monotone curve, interpolated on log(n)
    ln <- log(n_grid[ok]); y <- mono[ok]
    i <- which(y >= res$power)[1]
    t <- (res$power - y[i - 1]) / (y[i] - y[i - 1])
    res$n <- ceiling(exp(ln[i - 1] + t * (ln[i] - ln[i - 1])))
    res$achieved_fdr <- .interp(ln, afdr[ok], log(res$n))
  }
  structure(res, class = "howbig_n")
}

.n_sentence <- function(x) {
  goal <- sprintf("To detect about %.0f%% of truly differential edges with %s and %g features",
                  100 * x$power, x$method, x$p)
  if (is.finite(x$n)) {
    s <- sprintf("%s, you would need about %s samples per group", goal,
                 format(x$n, big.mark = ","))
    if (is.finite(x$achieved_fdr)) {
      s <- paste0(s, if (.miscalibrated(x$achieved_fdr, x$fdr_target))
        sprintf(", but the false discovery rate would not stay near %.0f%% (achieved: %.1f%%).",
                100 * x$fdr_target, 100 * x$achieved_fdr)
        else sprintf(", with the false discovery rate near %.0f%% (achieved: %.1f%%).",
                     100 * x$fdr_target, 100 * x$achieved_fdr))
    } else s <- paste0(s, ".")
    s
  } else {
    sprintf("%s, howbig could not find the required sample size.", goal)
  }
}

#' @export
print.howbig_n <- function(x, ...) {
  tag <- switch(x$provenance, in_grid = "in grid", interpolated = "interpolated",
                simulated = "simulated", simulate_required = "OFF GRID")
  cat(sprintf("howbig sample-size estimate  [%s]\n", tag))
  .wrap(.n_sentence(x))
  cat("\n")
  if (is.finite(x$n))
    cat(sprintf("  Required samples per group:  %s\n", format(x$n, big.mark = ",")))
  cat(sprintf("  Target: power %.2f at FDR %.2f\n", x$power, x$fdr_target))
  .wrap(sprintf("Truly differential edges: %s.",
                .diff_edges_text(x$n_diff, x$n_pairs, x$diff_share)), 2, 4)
  .wrap(sprintf("Perturbation: %s.", .pert_label(x$perturbation)), 2, 4)
  if (identical(x$provenance, "simulated") && !is.null(x$curve)) {
    cat("  Simulated power curve:\n")
    cv <- x$curve
    cat(sprintf("    n = %-6g power = %.2f\n", cv$n, cv$sensitivity), sep = "")
  }
  if (x$provenance %in% c("in_grid", "interpolated")) {
    .wrap(sprintf("Source: interpolated along the grid's sample-size sweep (p = %g, n = %g-%g).",
                  x$p, x$n_range[1], x$n_range[2]), 2, 4)
    .wrap(.grid_provenance_line(), 2, 4)
  }
  for (nt in x$notes) .wrap(paste("Note:", nt), 2, 4)
  if (!is.null(x$simulate_call)) {
    cat("  To answer it by simulation (slow; several simulate_power() runs), run:\n")
    cat("    ", x$simulate_call, "\n", sep = "")
  }
  invisible(x)
}
