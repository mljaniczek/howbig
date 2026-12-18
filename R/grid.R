# Access layer over the internal `howbig_grid` lookup table.
#
# The grid is a "plus sign": a sample-size sweep (varying n at one p) and a
# feature-size sweep (varying p at n = 1000) that cross at a shared design,
# plus extra cells (other perturbations, scenarios and design variants)
# that are answered only where they were simulated. Interpolation happens
# only along the two sweeps, for the Deletion perturbation, in the baseline
# scenario, with equal group sizes.

# Metric column stems present in the grid (paired with _mean/_sd/_q10/_q90).
.HOWBIG_METRICS <- c("sensitivity", "achieved_fdr", "aupr")

# Session cache for the normalized grid.
.howbig_env <- new.env(parent = emptyenv())

# The grid with manuscript names and every optional column filled in.
# Grids built before the manuscript-alignment update use the source study's
# internal names ("JGL_BIC", "structural") and lack the scenario / n2 /
# differential-edge columns; they are translated here so the rest of the
# package sees one format.
.grid <- function() {
  if (!is.null(.howbig_env$grid)) return(.howbig_env$grid)
  g <- howbig_grid
  meta <- attr(howbig_grid, "howbig_meta")
  g$method <- .canon_methods(g$method)
  g$perturbation <- .canon_perts(g$perturbation)
  if (is.null(g$scenario)) g$scenario <- "baseline"
  if (is.null(g$n2)) g$n2 <- g$n
  if (is.null(g$n_pairs)) g$n_pairs <- g$p * (g$p - 1) / 2
  if (is.null(g$n_diff_mean)) g$n_diff_mean <- NA_real_
  attr(g, "howbig_meta") <- meta
  .howbig_env$grid <- g
  g
}

.grid_methods <- function() {
  m <- unique(.grid()$method)
  m[order(match(m, .HOWBIG_METHOD_TABLE$method))]
}

# Grid metadata with defaults for fields older grids did not record.
.grid_meta <- function() {
  m <- attr(howbig_grid, "howbig_meta") %||% list()
  defaults <- list(
    status = "provisional",
    source_study = "DiNA tutorial simulation study (dina_simulation)",
    source_commit = NA_character_,
    source_note = if (!is.null(m$source_family))
      "interim grid from the earlier BA-tree (m_pa = 1) runs, scored before the manuscript's final choices"
      else NA_character_,
    built = NA_character_,
    reps_target = NA_integer_,
    fdr_target = 0.05,
    n_arm_p = 250, p_arm_n = 1000,
    truth_threshold = howbig_family$diff_threshold %||% 0.01,
    bayes_rule = NA_character_
  )
  for (nm in names(defaults)) if (is.null(m[[nm]])) m[[nm]] <- defaults[[nm]]
  m
}

# The FDR target the grid was scored at. In this version it is the only
# operating point the grid can answer; other targets are simulated.
.fdr_target <- function() .grid_meta()$fdr_target

# Return the single matching grid row, or NULL.
.grid_cell <- function(method, p, n, perturbation, scenario = "baseline",
                       n2 = n) {
  g <- .grid()
  hit <- g[g$method == method & g$p == p & g$n == n & g$n2 == n2 &
             g$perturbation == perturbation & g$scenario == scenario, ]
  if (nrow(hit) == 0L) return(NULL)
  hit[1L, ]
}

# Grid rows on one sweep for a method: axis "n" -> the sample-size sweep;
# axis "p" -> the feature-size sweep. Deletion, baseline, balanced only.
.arm_table <- function(method, axis, perturbation = "deletion",
                       scenario = "baseline") {
  g <- .grid()
  meta <- .grid_meta()
  base <- g[g$method == method & g$perturbation == perturbation &
              g$scenario == scenario & g$n == g$n2, ]
  arm <- if (axis == "n") base[base$p == meta$n_arm_p, ]
         else base[base$n == meta$p_arm_n, ]
  arm[order(arm[[axis]]), ]
}

# Can a (perturbation, scenario, n2) combination use the sweeps at all?
.on_sweeps <- function(perturbation, scenario, n, n2) {
  perturbation == "deletion" && scenario == "baseline" && n == n2
}

# Classify a query. Returns list(kind, axis):
#   kind "in_grid"            exact cell exists (axis NA)
#   kind "interpolated"       on a sweep, between nodes (axis "n" or "p")
#   kind "simulate_required"  off-grid (axis NA)
.classify <- function(method, p, n, perturbation, scenario = "baseline",
                      n2 = n) {
  if (!is.null(.grid_cell(method, p, n, perturbation, scenario, n2)))
    return(list(kind = "in_grid", axis = NA_character_))
  meta <- .grid_meta()
  if (.on_sweeps(perturbation, scenario, n, n2)) {
    narm <- .arm_table(method, "n")
    if (nrow(narm) >= 2L && p == meta$n_arm_p &&
        n >= min(narm$n) && n <= max(narm$n))
      return(list(kind = "interpolated", axis = "n"))
    parm <- .arm_table(method, "p")
    if (nrow(parm) >= 2L && n == meta$p_arm_n &&
        p >= min(parm$p) && p <= max(parm$p))
      return(list(kind = "interpolated", axis = "p"))
  }
  list(kind = "simulate_required", axis = NA_character_)
}

# Interpolate every metric summary along a sweep at the query point.
.interp_cell <- function(method, axis, at) {
  arm <- .arm_table(method, axis)
  x <- log(arm[[axis]])
  lx <- log(at)
  out <- list()
  for (m in .HOWBIG_METRICS) {
    for (stat in c("mean", "q10", "q90")) {
      col <- paste0(m, "_", stat)
      out[[col]] <- .interp(x, arm[[col]], lx)
    }
  }
  out$n_reps <- NA_integer_   # interpolated, not a single cell
  out
}

# Nearest simulated design for a method (same perturbation and scenario if
# possible), on the log(p), log(n) scale. Returns a one-row data frame or
# NULL.
.nearest_cell <- function(method, p, n, perturbation, scenario = "baseline") {
  g <- .grid()
  g <- g[g$method == method, ]
  same <- g[g$perturbation == perturbation & g$scenario == scenario, ]
  if (nrow(same)) g <- same
  if (!nrow(g)) return(NULL)
  d <- (log(g$p) - log(p))^2 + (log(g$n) - log(n[1]))^2
  g[which.min(d), ]
}

# Number of truly differential edges and pairs for a design. The count
# depends on p, the perturbation and the scenario, not on n. Taken from the
# grid when the build recorded it; otherwise estimated from howbig's
# generator (the same network model), averaged over a few networks.
.diff_edges <- function(p, perturbation, scenario = "baseline") {
  n_pairs <- p * (p - 1) / 2
  g <- .grid()
  hit <- g[g$p == p & g$perturbation == perturbation &
             g$scenario == scenario & is.finite(g$n_diff_mean), ]
  if (nrow(hit)) {
    nd <- mean(hit$n_diff_mean)
    return(list(n_diff = nd, n_pairs = n_pairs, share = nd / n_pairs,
                source = "grid"))
  }
  if (scenario != "baseline") {
    return(list(n_diff = NA_real_, n_pairs = n_pairs, share = NA_real_,
                source = "unknown"))
  }
  key <- paste("diff", p, perturbation, howbig_family$m_pa,
               .family()$diff_threshold, sep = "|")
  if (is.null(.howbig_env[[key]])) {
    nd <- .with_seed(20261123L, mean(vapply(seq_len(10L), function(i)
      sum(.generate_gold(p, perturbation)$delta), numeric(1))))
    .howbig_env[[key]] <- nd
  }
  nd <- .howbig_env[[key]]
  list(n_diff = nd, n_pairs = n_pairs, share = nd / n_pairs,
       source = "generator")
}

# Run `expr` with a fixed seed without disturbing the user's RNG stream.
.with_seed <- function(seed, expr) {
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (is.null(old)) {
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        rm(".Random.seed", envir = globalenv())
    } else assign(".Random.seed", old, envir = globalenv())
  })
  set.seed(seed)
  expr
}

# One line on where the grid came from, for print methods.
.grid_provenance_line <- function() {
  m <- .grid_meta()
  reps <- if (is.finite(m$reps_target)) sprintf("%d replicates per design",
                                                as.integer(m$reps_target))
          else {
            r <- stats::median(.grid()$n_reps, na.rm = TRUE)
            sprintf("median %g replicates per design", r)
          }
  is_sha <- !is.na(m$source_commit) && grepl("^[0-9a-f]{7,40}$", m$source_commit)
  src <- if (is_sha)
    sprintf("dina_simulation %s", substr(m$source_commit, 1, 7))
    else if (!is.null(m$source_file) && !is.na(m$source_file))
      sprintf("dina_simulation results %s", m$source_file)
    else "an earlier version of the simulation study"
  built <- if (!is.na(m$built)) sprintf(", built %s", m$built) else ""
  status <- if (identical(m$status, "production")) "" else " [PROVISIONAL]"
  sprintf("Grid: %s%s; %s.%s", src, built, reps, status)
}

#' Coverage of the built-in grid
#'
#' Returns the designs `howbig` can answer directly (before any
#' interpolation or simulation), one row per method and simulated setting.
#' Use it to see what the grid covers before you ask.
#'
#' @param method Optional method name to filter to (manuscript labels such
#'   as `"GGL"`; see [howbig_methods()]).
#' @param perturbation Optional perturbation to filter to.
#' @return A data frame of grid cells: method, perturbation, scenario, `p`,
#'   per-group `n` (and `n2` for the second group), mean sensitivity at the
#'   grid's FDR target, mean achieved FDR, mean AUPR, and the number of
#'   replicates behind each cell.
#' @examples
#' cov <- howbig_coverage()
#' head(cov)
#' # Which designs were simulated for GGL?
#' unique(howbig_coverage("GGL")[, c("perturbation", "p", "n")])
#' @export
howbig_coverage <- function(method = NULL, perturbation = NULL) {
  g <- .grid()
  if (!is.null(method)) g <- g[g$method == .normalize_method(method), ]
  if (!is.null(perturbation))
    g <- g[g$perturbation == .normalize_perturbation(perturbation), ]
  g <- g[order(match(g$method, .HOWBIG_METHOD_TABLE$method),
               match(g$perturbation, .HOWBIG_PERT_TABLE$perturbation),
               g$scenario != "baseline", g$scenario, g$p, g$n), ]
  out <- g[, c("method", "perturbation", "scenario", "p", "n", "n2",
               "sensitivity_mean", "achieved_fdr_mean", "aupr_mean", "n_reps")]
  rownames(out) <- NULL
  out
}

#' Provenance of the built-in grid
#'
#' Says where the simulation grid behind `howbig`'s answers came from: the
#' source study and its version, when the grid was built, how many
#' replicates each design has, and the scoring choices (FDR target,
#' ground-truth threshold, Bayesian calling rule).
#'
#' @return A list, printed as a short summary.
#' @examples
#' howbig_grid_info()
#' @export
howbig_grid_info <- function() {
  m <- .grid_meta()
  g <- .grid()
  out <- c(m, list(n_cells = nrow(g), methods = .grid_methods(),
                   perturbations = intersect(.HOWBIG_PERT_TABLE$perturbation,
                                             g$perturbation),
                   scenarios = unique(g$scenario)))
  structure(out, class = "howbig_grid_info")
}

#' @export
print.howbig_grid_info <- function(x, ...) {
  cat("howbig simulation grid\n")
  .wrap(.grid_provenance_line(), 2, 4)
  if (!identical(x$status, "production")) {
    .wrap(if (is.na(x$source_commit)) paste(
      "This grid comes from an earlier version of the simulation study and",
      "will be replaced by the production results. Treat its numbers as",
      "provisional.") else paste(
      "This grid was built from an incomplete or preliminary run and is",
      "marked provisional. Treat its numbers as provisional."), 2, 4)
  }
  cat(sprintf("  %d cells; methods: %s\n", x$n_cells,
              paste(x$methods, collapse = ", ")))
  cat(sprintf("  perturbations: %s\n",
              paste(.pert_label(x$perturbations), collapse = ", ")))
  cat(sprintf("  scenarios: %s\n", paste(x$scenarios, collapse = ", ")))
  cat(sprintf("  FDR target %.2f; truth |delta theta| > %g\n",
              x$fdr_target, x$truth_threshold))
  if (!is.na(x$source_note)) cat(sprintf("  note: %s\n", x$source_note))
  invisible(x)
}
