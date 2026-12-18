# Plot methods: power curves from the grid, with the user's design marked.
# ggplot2 is used when installed (Suggests); otherwise base graphics.

utils::globalVariables(c("x", "y", "lo", "hi", "method", "flag"))

.HOWBIG_PALETTE <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4",
                     "#7b5cd6", "#4bb4c8", "#a35d2a", "#5f5e57", "#c23b52")

.use_ggplot <- function(engine) {
  engine <- match.arg(engine, c("auto", "ggplot2", "base"))
  if (engine == "base") return(FALSE)
  ok <- requireNamespace("ggplot2", quietly = TRUE)
  if (engine == "ggplot2" && !ok)
    stop("engine = \"ggplot2\" needs the ggplot2 package.", call. = FALSE)
  ok
}

# The power curve to draw for a method and design. Returns
# list(axis, pts = data.frame(x, y, lo, hi), smooth = data.frame(x, y),
#      subtitle).
.power_curve <- function(method, p, n, perturbation = "deletion",
                         scenario = "baseline") {
  meta <- .grid_meta()
  n1 <- n[1]
  on <- .on_sweeps(perturbation, scenario, n1, n[length(n)]) &&
    method %in% .grid_methods()
  axis <- NULL
  if (on && p == meta$n_arm_p) {
    axis <- "n"; arm <- .arm_table(method, "n")
    sub <- sprintf("Sample-size sweep at p = %g", p)
  } else if (on && n1 == meta$p_arm_n &&
             nrow(parm <- .arm_table(method, "p")) &&
             p >= min(parm$p) && p <= max(parm$p)) {
    axis <- "p"; arm <- parm
    sub <- sprintf("Feature-size sweep at n = %g per group (your n); the grid has no sample-size sweep at p = %g",
                   n1, p)
  } else if (on || perturbation == "deletion") {
    axis <- "n"; arm <- .arm_table(method, "n")
    sub <- sprintf("Reference: sample-size sweep at p = %g; your design (p = %g) is not on it",
                   meta$n_arm_p, p)
  } else {
    g <- .grid()
    arm <- g[g$method == method & g$perturbation == perturbation &
               g$scenario == scenario & g$p == p, ]
    axis <- "n"
    sub <- if (nrow(arm)) sprintf("%s: simulated designs at p = %g only (no sweep)",
                                  .pert_label(perturbation), p)
           else sprintf("%s: no simulated designs at p = %g; use simulate = TRUE",
                        .pert_label(perturbation), p)
  }
  arm <- arm[order(arm[[axis]]), ]
  pts <- data.frame(x = arm[[axis]], y = arm$sensitivity_mean,
                    lo = arm$sensitivity_q10, hi = arm$sensitivity_q90)
  pts <- pts[is.finite(pts$y), ]
  smooth <- if (nrow(pts) >= 2L) {
    xs <- exp(seq(log(min(pts$x)), log(max(pts$x)), length.out = 100))
    data.frame(x = xs, y = vapply(log(xs), function(l)
      .interp(log(pts$x), pts$y, l), numeric(1)))
  } else data.frame(x = numeric(0), y = numeric(0))
  list(axis = axis, pts = pts, smooth = smooth, subtitle = sub)
}

.axis_label <- function(axis) {
  if (axis == "n") "Samples per group (log scale)" else "Features, p (log scale)"
}

#' Plot a power estimate
#'
#' Draws the method's power curve from the simulation grid (over samples
#' per group where the grid has a sample-size sweep at your `p`), with the
#' 10th-90th percentile band across simulated networks and your design
#' marked. Uses ggplot2 when it is installed, base graphics otherwise.
#'
#' @param x A `howbig_power` object from [power_for()].
#' @param engine `"auto"` (ggplot2 if installed), `"ggplot2"` or `"base"`.
#' @param ... Unused.
#' @return A ggplot object (ggplot2 engine), or `x` invisibly (base).
#' @examples
#' plot(power_for(p = 250, n = 1500, method = "FGL"))
#' @export
plot.howbig_power <- function(x, engine = c("auto", "ggplot2", "base"), ...) {
  cv <- .power_curve(x$method, x$p, x$n, x$perturbation, x$scenario)
  at <- if (cv$axis == "n") x$n[1] else x$p
  mark <- data.frame(x = at, y = x$sensitivity)
  title <- sprintf("%s power at FDR %.2f, %s", x$method, x$fdr_target,
                   .pert_label(x$perturbation))
  .draw_curves(list(cv), x$method, mark, cv$axis, title, cv$subtitle,
               target = NULL, engine = engine)
}

#' Plot a sample-size estimate
#'
#' Draws the power curve used to find the sample size, with the target
#' power and the required `n` marked.
#'
#' @param x A `howbig_n` object from [n_for()].
#' @inheritParams plot.howbig_power
#' @return A ggplot object (ggplot2 engine), or `x` invisibly (base).
#' @examples
#' plot(n_for(p = 250, power = 0.6, method = "FGL"))
#' @export
plot.howbig_n <- function(x, engine = c("auto", "ggplot2", "base"), ...) {
  if (identical(x$provenance, "simulated") && !is.null(x$curve)) {
    pts <- data.frame(x = x$curve$n, y = x$curve$sensitivity,
                      lo = NA_real_, hi = NA_real_)
    cv <- list(axis = "n", pts = pts,
               smooth = data.frame(x = x$curve$n, y = x$curve$monotone),
               subtitle = sprintf("Simulated at p = %g", x$p))
  } else {
    cv <- .power_curve(x$method, x$p, 1000, x$perturbation, x$scenario)
  }
  mark <- data.frame(x = if (is.finite(x$n)) x$n else NA_real_, y = x$power)
  title <- sprintf("%s: samples per group for %.0f%% power (FDR %.2f)",
                   x$method, 100 * x$power, x$fdr_target)
  .draw_curves(list(cv), x$method, mark, "n", title, cv$subtitle,
               target = x$power, engine = engine,
               caption = "Open circle: required samples per group. Dashed line: target power.")
}

#' Plot a method comparison
#'
#' Draws every method's power curve in one panel, with your design marked
#' on each curve. Methods whose achieved FDR is well above the target are
#' drawn dashed.
#'
#' @param x A `howbig_compare` object from [howbig_compare()].
#' @inheritParams plot.howbig_power
#' @return A ggplot object (ggplot2 engine), or `x` invisibly (base).
#' @examples
#' plot(howbig_compare(p = 250, n = 1000))
#' @export
plot.howbig_compare <- function(x, engine = c("auto", "ggplot2", "base"), ...) {
  d <- attr(x, "design")
  cvs <- lapply(x$method, function(m)
    .power_curve(m, d$p, d$n, d$perturbation, d$scenario))
  axis <- cvs[[1]]$axis
  at <- if (axis == "n") d$n[1] else d$p
  mark <- data.frame(x = at, y = x$power)
  title <- sprintf("Power at FDR %.2f by method, %s", d$fdr_target,
                   .pert_label(d$perturbation))
  .draw_curves(cvs, x$method, mark, axis, title, cvs[[1]]$subtitle,
               target = NULL, dashed = x$fdr_above_target, engine = engine)
}

# Shared drawing code. `cvs` is a list of curves, one per method; `mark`
# has one row per method (or one row) with the design's x and power.
.draw_curves <- function(cvs, methods, mark, axis, title, subtitle,
                         target = NULL, dashed = rep(FALSE, length(methods)),
                         engine = "auto",
                         caption = "Open circle: your design. Band: 10th-90th percentile across simulated networks.") {
  cols <- stats::setNames(rep_len(.HOWBIG_PALETTE, length(methods)), methods)
  pts <- do.call(rbind, Map(function(cv, m, dsh) if (nrow(cv$pts))
    cbind(cv$pts, method = m, flag = dsh), cvs, methods, dashed))
  sm <- do.call(rbind, Map(function(cv, m, dsh) if (nrow(cv$smooth))
    cbind(cv$smooth, method = m, flag = dsh), cvs, methods, dashed))
  empty <- data.frame(x = numeric(0), y = numeric(0), lo = numeric(0),
                      hi = numeric(0), method = character(0), flag = logical(0))
  if (is.null(pts)) pts <- empty
  if (is.null(sm)) sm <- empty[, c("x", "y", "method", "flag")]
  mark$method <- rep_len(methods, nrow(mark))
  single <- length(methods) == 1L

  if (.use_ggplot(engine)) {
    gg <- ggplot2::ggplot()
    if (single && nrow(pts) && any(is.finite(pts$lo)))
      gg <- gg + ggplot2::geom_ribbon(
        data = pts, ggplot2::aes(x = x, ymin = lo, ymax = hi),
        fill = cols[[1]], alpha = 0.15)
    if (!is.null(target))
      gg <- gg + ggplot2::geom_hline(yintercept = target, linetype = 2,
                                     colour = "grey50")
    if (nrow(sm))
      gg <- gg + ggplot2::geom_line(
        data = sm, ggplot2::aes(x = x, y = y, colour = method,
                                linetype = flag), linewidth = 0.9)
    if (nrow(pts))
      gg <- gg + ggplot2::geom_point(
        data = pts, ggplot2::aes(x = x, y = y, colour = method), size = 1.8)
    mk <- mark[is.finite(mark$x), ]
    if (nrow(mk)) {
      gg <- gg + ggplot2::geom_vline(xintercept = mk$x[1], colour = "grey35",
                                     linetype = 3)
      mk <- mk[is.finite(mk$y), ]
      if (nrow(mk)) gg <- gg + ggplot2::geom_point(
        data = mk, ggplot2::aes(x = x, y = y, colour = method),
        shape = 21, fill = "white", size = 3.5, stroke = 1.4)
    }
    gg <- gg +
      ggplot2::scale_x_log10() +
      ggplot2::scale_y_continuous(limits = c(0, 1),
                                  labels = function(v) paste0(100 * v, "%"))
    # Manual scales only when something uses them: with no grid cells to
    # draw, ggplot2 would otherwise warn about unused scale values.
    if (nrow(pts) || nrow(sm) || nrow(mk))
      gg <- gg + ggplot2::scale_colour_manual(values = cols, breaks = methods,
                                              name = NULL)
    if (nrow(sm))
      gg <- gg + ggplot2::scale_linetype_manual(
        values = c(`FALSE` = "solid", `TRUE` = "dashed"),
        labels = c(`FALSE` = "FDR near target", `TRUE` = "FDR above target"),
        name = NULL, drop = TRUE)
    gg <- gg +
      ggplot2::labs(x = .axis_label(axis), y = "Power (sensitivity)",
                    title = title, subtitle = subtitle,
                    caption = caption) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(legend.position = if (single) "none" else "right",
                     plot.subtitle = ggplot2::element_text(size = 9),
                     plot.caption = ggplot2::element_text(size = 8, colour = "grey40"))
    if (single || !any(dashed)) gg <- gg + ggplot2::guides(linetype = "none")
    return(gg)
  }

  # Base graphics fallback.
  xr <- range(c(pts$x, mark$x), na.rm = TRUE)
  if (!all(is.finite(xr))) xr <- c(100, 5000)
  op <- graphics::par(mar = c(4.2, 4.2, 3.2, if (single) 1 else 8), las = 1,
                      xpd = FALSE)
  on.exit(graphics::par(op))
  graphics::plot(NA, xlim = xr, ylim = c(0, 1), log = "x",
                 xlab = .axis_label(axis), ylab = "Power (sensitivity)",
                 main = title, cex.main = 0.95)
  graphics::mtext(subtitle, side = 3, line = 0.3, cex = 0.7)
  graphics::abline(h = seq(0, 1, 0.2), col = "grey92")
  if (!is.null(target)) graphics::abline(h = target, lty = 2, col = "grey50")
  for (i in seq_along(methods)) {
    m <- methods[i]
    p_i <- pts[pts$method == m, ]
    s_i <- sm[sm$method == m, ]
    if (single && nrow(p_i) && any(is.finite(p_i$lo)))
      graphics::polygon(c(p_i$x, rev(p_i$x)), c(p_i$lo, rev(p_i$hi)),
                        col = grDevices::adjustcolor(cols[[m]], 0.15),
                        border = NA)
    if (nrow(s_i)) graphics::lines(s_i$x, s_i$y, col = cols[[m]], lwd = 2,
                                   lty = if (dashed[i]) 2 else 1)
    if (nrow(p_i)) graphics::points(p_i$x, p_i$y, col = cols[[m]], pch = 16)
  }
  mk <- mark[is.finite(mark$x), ]
  if (nrow(mk)) {
    graphics::abline(v = mk$x[1], lty = 3, col = "grey35")
    mk <- mk[is.finite(mk$y), ]
    if (nrow(mk)) graphics::points(mk$x, mk$y, pch = 21, bg = "white",
                                   col = cols[mk$method], cex = 1.6, lwd = 2)
  }
  if (!single) {
    graphics::par(xpd = TRUE)
    graphics::legend(x = 10^(log10(xr[2]) + 0.04 * diff(log10(xr))), y = 1,
                     legend = methods, col = cols, lwd = 2,
                     lty = ifelse(dashed, 2, 1), bty = "n", cex = 0.8)
  }
  invisible(NULL)
}
