# Names: methods, perturbations and scenarios, in the manuscript's vocabulary.
#
# Users type the labels used in the tutorial manuscript (FGL, GGL, DSS-FGL,
# "deletion", ...). The source study's internal IDs (JGL_BIC, SSJGL,
# "structural", ...) are accepted as silent aliases so older code keeps
# working. Matching ignores case, spaces and punctuation, so "dss_fgl",
# "DSS-FGL" and "dssfgl" are the same method.

# One row per method, in the manuscript's display order.
#   method   : label printed everywhere (manuscript Table "methods evaluated")
#   source_id: method ID in the dina_simulation pipeline
#   aliases  : other accepted spellings, "|"-separated
#   category : manuscript method category
#   calls    : how differential edges are called at the FDR target
#   pkg      : package(s) needed to simulate it ("" = none)
#   simulate : TRUE if howbig has an on-demand simulation wrapper
.HOWBIG_METHOD_TABLE <- data.frame(
  method = c("FGL", "GGL", "DSS-FGL", "DSS-GGL", "DiffNetFDR", "ONDSA",
             "scale-multiGGM", "mGHS", "JRF", "InvCov"),
  source_id = c("JGL_BIC", "JGL_BIC_GGL", "SSJGL", "SSJGL_GGL", "DiffNetFDR",
                "ONDSA", "multiGGM", "mGHS", "JRF", "InvCov"),
  aliases = c("JGL_BIC|JGL|fused graphical lasso",
              "JGL_BIC_GGL|group graphical lasso",
              "SSJGL", "SSJGL_GGL", "", "",
              "multiGGM|scale_multiGGM", "", "iJRF", "inverse covariance"),
  category = c(rep("Penalized likelihood", 4), rep("Direct testing", 2),
               rep("Bayesian", 2), "Nonparametric", "Reference"),
  calls = c(rep("permutation null", 4), rep("own FDR procedure", 2),
            rep("posterior FDR", 2), "permutation null", "permutation null"),
  pkg = c("JGL", "JGL", "spikeyglass", "spikeyglass", "DiffNetFDR", "ONDSA",
          "multiGGM", "multiGGM", "iJRFNet", ""),
  simulate = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE),
  description = c(
    "Fused graphical lasso: joint estimation that pulls the two networks' edge weights together.",
    "Group graphical lasso: joint estimation that encourages the two networks to share edges.",
    "Doubly spike-and-slab fused graphical lasso.",
    "Doubly spike-and-slab group graphical lasso.",
    "Direct test of each edge's difference with its own FDR control.",
    "Direct test of each edge's difference with its own FDR control.",
    "Bayesian joint model with a spike-and-slab prior (fitted with multiGGM, method \"ssvs\").",
    "Bayesian joint model with a graphical horseshoe prior (multiple graphical horseshoe).",
    "Joint random forests: compares variable-importance networks.",
    "Unregularized inverse covariance; a baseline, undefined when n <= p."),
  stringsAsFactors = FALSE
)

# Perturbations: the manuscript's three kinds of change between groups.
.HOWBIG_PERT_TABLE <- data.frame(
  perturbation = c("deletion", "magnitude", "deletion_magnitude"),
  label = c("Deletion", "Magnitude", "Deletion + Magnitude"),
  # "activation" was this package's earlier name for Magnitude; still accepted
  aliases = c("structural|A", "activation|C",
              "deletion_activation|deletion+activation|both|B"),
  setting = c("A", "C", "B"),
  description = c(
    "every edge in one 25-feature module is removed in group 2",
    "precision entries in one module are scaled by 1.5 in group 2; no edge appears or disappears",
    "one module's edges are removed and a second module's entries are scaled by 1.5"),
  stringsAsFactors = FALSE
)

# Scenarios: the data-generating variants simulated at the p = 100,
# n = 1000 anchor (manuscript topology, edge-weight, data-distribution and
# design sweeps). "baseline" is the main design used by every sweep.
.HOWBIG_SCENARIO_TABLE <- data.frame(
  scenario = c("baseline", "ba_scale_free", "erdos_renyi", "ar1_band",
               "uniform_weights", "censored_5", "censored_25", "censored_50",
               "danaher", "danaher_cov06"),
  label = c("Gaussian data, BA-tree modules, empirical weights",
            "BA scale-free modules (m_pa = 2)", "Erdos-Renyi modules",
            "AR(1) band (non-modular)", "Uniform edge weights",
            "Censored 5% (detection limit)", "Censored 25% (detection limit)",
            "Censored 50% (detection limit)", "Danaher-style",
            "Danaher-style, covariance x 0.6"),
  sweep = c("main", "topology", "topology", "topology", "edge weights",
            "data distribution", "data distribution", "data distribution",
            "design", "design"),
  aliases = c("gaussian|ba_tree|main", "SF2|scale_free", "ER", "AR1",
              "unifD|uniform", "zi05", "zi25", "zi50", "", "danaher06"),
  stringsAsFactors = FALSE
)

# Matching key: lower case, letters and digits only.
.name_key <- function(x) gsub("[^a-z0-9]", "", tolower(x))

# Build a key -> canonical lookup from a table's canonical column + aliases.
.lookup <- function(tab, col) {
  canon <- tab[[col]]
  extra <- strsplit(tab$aliases, "|", fixed = TRUE)
  keys <- c(canon, unlist(extra))
  vals <- c(canon, rep(canon, lengths(extra)))
  keep <- nzchar(keys)
  stats::setNames(vals[keep], .name_key(keys[keep]))
}

# Closest valid choice for an unknown input, or NA if nothing is close.
.closest <- function(x, choices) {
  if (!length(choices) || !nzchar(.name_key(x))) return(NA_character_)
  d <- utils::adist(.name_key(x), .name_key(choices))[1, ]
  best <- which.min(d)
  if (d[best] <= max(2, ceiling(0.4 * nchar(.name_key(x))))) choices[best]
  else NA_character_
}

.unknown_name <- function(what, x, choices, extra = NULL) {
  hint <- .closest(x, choices)
  stop(paste0(
    sprintf("Unknown %s \"%s\".", what, x),
    if (!is.na(hint)) sprintf(" Did you mean \"%s\"?", hint),
    sprintf("\nValid choices: %s.", paste0("\"", choices, "\"", collapse = ", ")),
    if (!is.null(extra)) paste0("\n", extra)), call. = FALSE)
}

# Canonical method label (any alias -> manuscript label). `grid_only`
# additionally requires the method to be in the shipped grid.
.normalize_method <- function(method, grid_only = FALSE) {
  if (!is.character(method) || length(method) != 1L || is.na(method))
    stop("`method` must be a single method name, e.g. \"GGL\". ",
         "See howbig_methods() for the list.", call. = FALSE)
  lk <- .lookup(.HOWBIG_METHOD_TABLE, "method")
  out <- lk[.name_key(method)]
  if (is.na(out)) .unknown_name("method", method, .HOWBIG_METHOD_TABLE$method,
                                "See howbig_methods() for what each one is.")
  out <- unname(out)
  if (grid_only && !out %in% .grid_methods()) {
    stop(sprintf(paste0(
      "%s is not in the current simulation grid. Methods in the grid: %s.\n",
      "%s"), out, paste(.grid_methods(), collapse = ", "),
      if (.method_info(out)$simulate)
        "Use simulate_power() to simulate it for your design."
      else "howbig cannot simulate it yet either; it will be added when the grid is rebuilt."),
      call. = FALSE)
  }
  out
}

.method_info <- function(method) {
  .HOWBIG_METHOD_TABLE[match(method, .HOWBIG_METHOD_TABLE$method), ]
}

# Canonical perturbation ("deletion" / "magnitude" / "deletion_magnitude").
.normalize_perturbation <- function(perturbation) {
  if (!is.character(perturbation) || length(perturbation) != 1L ||
      is.na(perturbation))
    stop("`perturbation` must be one of \"deletion\", \"magnitude\" or ",
         "\"deletion_magnitude\". See vignette(\"choosing-a-perturbation\").",
         call. = FALSE)
  out <- .lookup(.HOWBIG_PERT_TABLE, "perturbation")[.name_key(perturbation)]
  if (is.na(out)) .unknown_name("perturbation", perturbation,
                                .HOWBIG_PERT_TABLE$perturbation,
                                "Not sure which? See vignette(\"choosing-a-perturbation\").")
  unname(out)
}

.normalize_scenario <- function(scenario) {
  if (!is.character(scenario) || length(scenario) != 1L || is.na(scenario))
    stop("`scenario` must be a single scenario name; see howbig_scenarios().",
         call. = FALSE)
  out <- .lookup(.HOWBIG_SCENARIO_TABLE, "scenario")[.name_key(scenario)]
  if (is.na(out)) .unknown_name("scenario", scenario,
                                .HOWBIG_SCENARIO_TABLE$scenario,
                                "See howbig_scenarios() for what each one is.")
  unname(out)
}

.pert_label <- function(perturbation) {
  .HOWBIG_PERT_TABLE$label[match(perturbation, .HOWBIG_PERT_TABLE$perturbation)]
}

.scenario_label <- function(scenario) {
  .HOWBIG_SCENARIO_TABLE$label[match(scenario, .HOWBIG_SCENARIO_TABLE$scenario)]
}

# Map a vector of names to canonical labels, leaving unknowns as they are.
.canon_methods <- function(x) {
  lk <- .lookup(.HOWBIG_METHOD_TABLE, "method")
  out <- unname(lk[.name_key(x)])
  ifelse(is.na(out), x, out)
}
.canon_perts <- function(x) {
  lk <- .lookup(.HOWBIG_PERT_TABLE, "perturbation")
  out <- unname(lk[.name_key(x)])
  ifelse(is.na(out), x, out)
}

#' Methods `howbig` knows about
#'
#' Lists the differential network methods by the names used in the tutorial
#' manuscript, with a one-line description, how each one calls differential
#' edges, whether it is in the current simulation grid, and whether `howbig`
#' can simulate it on demand. The source study's internal names (for
#' example `JGL_BIC` for FGL) are accepted everywhere as aliases.
#'
#' @return A data frame, one row per method.
#' @examples
#' howbig_methods()
#' @export
howbig_methods <- function() {
  m <- .HOWBIG_METHOD_TABLE
  data.frame(method = m$method, category = m$category,
             in_grid = m$method %in% .grid_methods(),
             can_simulate = m$simulate, calls = m$calls,
             also_accepted = gsub("|", ", ", m$aliases, fixed = TRUE),
             description = m$description, stringsAsFactors = FALSE)
}

#' Data-generating scenarios
#'
#' Lists the scenarios in the simulation study: the main design
#' (`"baseline"`) and the variants run at the p = 100, n = 1000 anchor
#' (other module topologies, uniform edge weights, detection-limit
#' censoring, and Danaher-style designs). Scenario cells are answered only
#' where they were simulated; they are never interpolated.
#'
#' @return A data frame, one row per scenario, with whether the current grid
#'   has it.
#' @examples
#' howbig_scenarios()
#' @export
howbig_scenarios <- function() {
  s <- .HOWBIG_SCENARIO_TABLE
  data.frame(scenario = s$scenario, sweep = s$sweep, description = s$label,
             in_grid = s$scenario %in% unique(.grid()$scenario),
             stringsAsFactors = FALSE)
}
