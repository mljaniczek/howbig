#!/usr/bin/env Rscript
# Build R/sysdata.rda (the howbig grid) from the dina_simulation results.
#
# One command, run from the howbig package root, once the production runs
# have been scored and merged on the production machine:
#
#   Rscript data-raw/build_sysdata.R \
#     --results ../dina_simulation/results/simulation_results.RData
#
# Check what would be built without writing anything:
#
#   Rscript data-raw/build_sysdata.R --results <file> --check
#
# Options
#   --results PATH   merged per-replicate results: the .RData written by
#                    dina_simulation/05d_merge_results.R (object `results`),
#                    or an .rds of the same data frame. Default:
#                    ../dina_simulation/results/simulation_results.RData
#   --dina-dir PATH  dina_simulation checkout, used to record its git commit.
#                    Default: two levels above --results.
#   --commit SHA     record this source commit instead (e.g. when the
#                    results were copied from another machine).
#   --map PATH       name map (default data-raw/name_map.csv)
#   --out PATH       output file (default R/sysdata.rda)
#   --check          print the coverage and provenance; write nothing
#   --allow-missing  build even if mapped settings are absent from the
#                    results (they are listed; default: stop)
#   --provisional    mark the grid provisional (e.g. a partial run)
#   --min-reps N     flag cells with fewer completed replicates (default 20)
#
# INPUT CONTRACT. One row per (method, setting, replicate) with columns:
#   method, setting               IDs matched against data-raw/name_map.csv
#   status                        "success" rows are kept (if present)
#   diff_TPR_inference            sensitivity at FDR 0.05
#   diff_FDR_inference            achieved FDR at FDR 0.05
#   diff_ncalls_inference         number of calls (if present: a replicate
#                                 with 0 calls gets sensitivity 0 and false
#                                 discovery proportion 0, as in the
#                                 manuscript's FDR = E[V / max(R, 1)])
#   diff_AP (or diff_AUPR)        AUPR; the manuscript reports average
#                                 precision (diff_AP)
#   diff_edges_true               number of truly differential pairs
#   runtime_sec                   fit time (runtime model for simulate_power)
#   bayes_diff_delta (optional)   Bayesian rule c; rows with c = 0.10 kept
# The merged file from 05d_merge_results.R already has all of these, so
# dina_simulation needs no new export. Optional improvement there: save the
# producing commit as attr(results, "source_commit") so provenance survives
# copying the file to another machine (read automatically if present).
#
# NAME MAP. data-raw/name_map.csv maps every dina_simulation method ID and
# setting ID to howbig's names, design (p, n, n2), perturbation and
# scenario, with an `include` switch. Edit that table, not this script.

suppressWarnings(suppressMessages(library(stats)))
`%||%` <- function(x, y) if (is.null(x)) y else x

# ---- arguments -------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opt <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[i + 1]
}
has <- function(flag) flag %in% args

results_path <- opt("--results", "../dina_simulation/results/simulation_results.RData")
dina_dir     <- opt("--dina-dir", dirname(dirname(normalizePath(results_path,
                                                                 mustWork = FALSE))))
map_path     <- opt("--map", "data-raw/name_map.csv")
out_path     <- opt("--out", "R/sysdata.rda")
min_reps     <- as.integer(opt("--min-reps", "20"))
check_only   <- has("--check")
allow_miss   <- has("--allow-missing")
provisional  <- has("--provisional")

stopifnot(file.exists("DESCRIPTION"),
          grepl("^Package: howbig", readLines("DESCRIPTION", n = 1)))
if (!file.exists(results_path)) stop("Results file not found: ", results_path)

# howbig's own name normalizers validate the map.
nm_env <- new.env()
sys.source("R/utils.R", envir = nm_env)
sys.source("R/names.R", envir = nm_env)

# ---- read --------------------------------------------------------------------
read_results <- function(path) {
  if (grepl("\\.rds$", path, ignore.case = TRUE)) return(readRDS(path))
  e <- new.env()
  load(path, envir = e)
  if (!exists("results", envir = e)) stop("No object `results` in ", path)
  get("results", envir = e)
}
d <- as.data.frame(read_results(results_path), stringsAsFactors = FALSE)
cat(sprintf("Read %d rows from %s\n", nrow(d), results_path))

map <- utils::read.csv(map_path, stringsAsFactors = FALSE, na.strings = "")
map$include <- as.logical(map$include)
mm <- map[map$kind == "method", ]
sm <- map[map$kind == "setting", ]
stopifnot(!anyDuplicated(mm$source_id), !anyDuplicated(sm$source_id))

# validate the map's howbig names
inc_m <- mm[mm$include, ]
inc_m$howbig_name <- vapply(inc_m$howbig_name, nm_env$.normalize_method, "")
inc_s <- sm[sm$include, ]
inc_s$perturbation <- vapply(inc_s$perturbation, nm_env$.normalize_perturbation, "")
inc_s$scenario <- vapply(inc_s$scenario, nm_env$.normalize_scenario, "")
stopifnot(all(is.finite(inc_s$p)), all(is.finite(inc_s$n)))
inc_s$n2[is.na(inc_s$n2)] <- inc_s$n[is.na(inc_s$n2)]

# ---- coverage checks ---------------------------------------------------------
need <- c("method", "setting", "diff_TPR_inference", "diff_FDR_inference")
miss_cols <- setdiff(need, names(d))
if (length(miss_cols)) stop("Results lack required columns: ",
                            paste(miss_cols, collapse = ", "))
aupr_col <- intersect(c("diff_AP", "diff_AUPR"), names(d))[1]
if (is.na(aupr_col)) stop("Results have neither diff_AP nor diff_AUPR.")
if (aupr_col != "diff_AP")
  message("NOTE: diff_AP not found; using diff_AUPR (trapezoid), which differs ",
          "from the manuscript's average precision.")

if ("status" %in% names(d)) {
  cat(sprintf("Dropping %d non-success rows\n", sum(d$status != "success")))
  d <- d[d$status == "success", ]
}
if ("bayes_diff_delta" %in% names(d)) {
  keep <- is.na(d$bayes_diff_delta) | abs(d$bayes_diff_delta - 0.10) < 1e-9
  d <- d[keep, ]
}

unmapped_m <- setdiff(unique(d$method), mm$source_id)
unmapped_s <- setdiff(unique(d$setting), sm$source_id)
if (length(unmapped_m)) cat("Methods in results but not in the map (ignored):",
                            paste(unmapped_m, collapse = ", "), "\n")
if (length(unmapped_s)) cat("Settings in results but not in the map (ignored):",
                            paste(unmapped_s, collapse = ", "), "\n")
missing_s <- setdiff(inc_s$source_id, unique(d$setting))
missing_m <- setdiff(inc_m$source_id, unique(d$method))
if (length(missing_s) || length(missing_m)) {
  msg <- paste0(
    if (length(missing_s)) paste0("Mapped settings absent from the results: ",
                                  paste(missing_s, collapse = ", "), "\n"),
    if (length(missing_m)) paste0("Mapped methods absent from the results: ",
                                  paste(missing_m, collapse = ", "), "\n"))
  if (!allow_miss && !check_only) stop(msg, "Rerun with --allow-missing to build anyway.")
  cat(msg)
}

# Timings for the runtime model come from every method howbig can name,
# including ones left out of the grid (e.g. JRF), which can still be
# simulated and so still need a pre-flight estimate.
d_rt <- d[d$setting %in% inc_s$source_id, ]

d <- d[d$method %in% inc_m$source_id & d$setting %in% inc_s$source_id, ]
if (!nrow(d)) stop("No rows left after applying the name map.")

# ---- per-replicate metrics, manuscript conventions ---------------------------
d$sens <- d$diff_TPR_inference
d$afdr <- d$diff_FDR_inference
if ("diff_ncalls_inference" %in% names(d)) {
  # Standard FDR: each replicate's false discovery proportion is
  # V / max(R, 1), so a replicate that calls nothing contributes 0 (not NA),
  # and the achieved FDR is the mean over all replicates.
  none <- is.finite(d$diff_ncalls_inference) & d$diff_ncalls_inference == 0
  d$sens[none] <- 0
  d$afdr[none] <- 0
  d$any_call <- ifelse(is.finite(d$diff_ncalls_inference),
                       d$diff_ncalls_inference > 0, NA)
} else {
  d$any_call <- NA
}
d$aupr <- d[[aupr_col]]
d$n_diff <- if ("diff_edges_true" %in% names(d)) d$diff_edges_true else NA_real_

# ---- aggregate one row per (method, setting) ---------------------------------
q <- function(v, pr) if (length(v)) as.numeric(quantile(v, pr)) else NA_real_
summ <- function(v) {
  v <- v[is.finite(v)]
  c(mean = if (length(v)) mean(v) else NA_real_,
    sd = if (length(v) > 1) sd(v) else NA_real_,
    q10 = q(v, .10), q90 = q(v, .90))
}
key <- paste(d$method, d$setting, sep = "\u0001")
rows <- lapply(split(seq_len(nrow(d)), key), function(ix) {
  sub <- d[ix, ]
  s <- inc_s[match(sub$setting[1], inc_s$source_id), ]
  out <- data.frame(
    method = inc_m$howbig_name[match(sub$method[1], inc_m$source_id)],
    perturbation = s$perturbation, scenario = s$scenario,
    p = as.integer(s$p), n = as.integer(s$n), n2 = as.integer(s$n2),
    source_setting = s$source_id, source_method = sub$method[1],
    stringsAsFactors = FALSE)
  cols <- c(sensitivity = "sens", achieved_fdr = "afdr", aupr = "aupr")
  for (stem in names(cols)) {
    st <- summ(sub[[cols[[stem]]]])
    for (k in names(st)) out[[paste0(stem, "_", k)]] <- st[[k]]
  }
  out$n_reps <- nrow(sub)
  out$n_reps_fdr <- sum(is.finite(sub$afdr))
  out$any_call_share <- if (all(is.na(sub$any_call))) NA_real_
                        else mean(sub$any_call, na.rm = TRUE)
  out$n_diff_mean <- if (all(is.na(sub$n_diff))) NA_real_ else mean(sub$n_diff, na.rm = TRUE)
  out$n_pairs <- s$p * (s$p - 1) / 2
  out
})
howbig_grid <- do.call(rbind, rows)
rownames(howbig_grid) <- NULL
howbig_grid <- howbig_grid[order(match(howbig_grid$method, nm_env$.HOWBIG_METHOD_TABLE$method),
                                 howbig_grid$perturbation, howbig_grid$scenario,
                                 howbig_grid$p, howbig_grid$n), ]

# ---- provenance ----------------------------------------------------------------
git_commit <- function(dir) {
  if (!dir.exists(file.path(dir, ".git")) && !dir.exists(dir)) return(NA_character_)
  sha <- tryCatch(system2("git", c("-C", shQuote(dir), "rev-parse", "HEAD"),
                          stdout = TRUE, stderr = FALSE),
                  error = function(e) character(0), warning = function(w) character(0))
  if (!length(sha)) return(NA_character_)
  dirty <- tryCatch(system2("git", c("-C", shQuote(dir), "status", "--porcelain",
                                     "--untracked-files=no"),
                            stdout = TRUE, stderr = FALSE), error = function(e) character(0))
  paste0(sha[1], if (length(dirty)) "-dirty" else "")
}
src_commit <- opt("--commit", attr(d, "source_commit") %||% NA_character_)
if (is.na(src_commit)) src_commit <- git_commit(dina_dir)
if (is.na(src_commit))
  message("NOTE: could not determine the dina_simulation commit; pass --commit.")

attr(howbig_grid, "howbig_meta") <- list(
  status          = if (provisional) "provisional" else "production",
  source_study    = "DiNA tutorial simulation study (dina_simulation)",
  source_commit   = src_commit,
  source_file     = basename(results_path),
  source_md5      = unname(tools::md5sum(results_path)),
  name_map_md5    = unname(tools::md5sum(map_path)),
  built           = as.character(Sys.Date()),
  howbig_version  = read.dcf("DESCRIPTION", fields = "Version")[1, 1],
  reps_target     = as.integer(stats::median(howbig_grid$n_reps)),
  fdr_target      = 0.05,
  n_arm_p         = 250,      # sample-size sweep (manuscript Table 'sweeps')
  p_arm_n         = 1000,     # feature-size sweep
  truth_threshold = 1e-10,    # T_ij = 1{|theta1 - theta2| > tau}
  bayes_rule      = "P(|theta1 - theta2| > c), c = 0.10",
  n_perm          = 100L,     # permutation null B
  aupr_metric     = aupr_col,
  metric_cols     = list(sensitivity = "diff_TPR_inference",
                         achieved_fdr = "diff_FDR_inference", aupr = aupr_col)
)

# Data-generating family for the on-demand simulator, set to the
# manuscript's main design so simulated answers match the grid.
howbig_family <- list(
  topology       = "scale_free",
  m_pa           = 1L,          # BA tree modules (manuscript main design)
  p_block        = 25L,
  wt_method      = "empirical",
  scale_factor   = 1.5,         # gamma
  diff_threshold = 1e-10,       # tau
  pd_boost       = c(deletion = "per_group", magnitude = "shared",
                     deletion_magnitude = "shared"),
  bayes_c        = 0.10,
  bayes_score    = "posterior_mean",
  aupr           = if (aupr_col == "diff_AP") "average_precision" else "trapezoid"
)

howbig_weights <- read.csv("data-raw/mxDist.csv")

# Runtime model for simulation pre-flight estimates:
# log(seconds per fit) ~ log(p) + log(n), per method, from production timings.
if (is.null(d_rt$runtime_sec)) d_rt$runtime_sec <- NA_real_
rt <- d_rt[is.finite(d_rt$runtime_sec) & d_rt$runtime_sec > 0, ]
rt$p <- inc_s$p[match(rt$setting, inc_s$source_id)]
rt$n_avg <- (inc_s$n + inc_s$n2)[match(rt$setting, inc_s$source_id)] / 2
canon <- function(x) tryCatch(nm_env$.normalize_method(x), error = function(e) NA_character_)
rt$method <- vapply(mm$howbig_name[match(rt$method, mm$source_id)], canon, "")
rt <- rt[!is.na(rt$method), ]
howbig_runtime <- do.call(rbind, lapply(split(rt, rt$method), function(s) {
  cf <- if (length(unique(s$p)) > 1 && length(unique(s$n_avg)) > 1) {
    coef(lm(log(runtime_sec) ~ log(p) + log(n_avg), data = s))
  } else {
    c(log(stats::median(s$runtime_sec)), 0, 0)
  }
  data.frame(method = s$method[1], b0 = cf[[1]], b_logp = cf[[2]],
             b_logn = cf[[3]], row.names = NULL)
}))

# ---- report ----------------------------------------------------------------------
meta <- attr(howbig_grid, "howbig_meta")
cat(sprintf("\nGrid: %d cells, %d methods (%s)\n", nrow(howbig_grid),
            length(unique(howbig_grid$method)),
            paste(unique(howbig_grid$method), collapse = ", ")))
cat(sprintf("Source commit: %s | built %s | median reps %d | status %s\n",
            meta$source_commit, meta$built, meta$reps_target, meta$status))
cov <- with(howbig_grid, table(paste0(source_setting), method))
print(cov)
thin <- howbig_grid[howbig_grid$n_reps < min_reps, c("method", "source_setting", "n_reps")]
if (nrow(thin)) {
  cat(sprintf("\nCells with fewer than %d replicates (flagged when queried):\n", min_reps))
  print(thin, row.names = FALSE)
}
nosens <- howbig_grid[!is.finite(howbig_grid$sensitivity_mean),
                      c("method", "source_setting")]
if (nrow(nosens)) {
  cat("\nCells without scored sensitivity (AUPR only):\n")
  print(nosens, row.names = FALSE)
}

if (check_only) {
  cat("\n--check: nothing written.\n")
} else {
  save(howbig_grid, howbig_family, howbig_weights, howbig_runtime,
       file = out_path, compress = "xz")
  cat(sprintf("\nWrote %s (%d bytes).\n", out_path, file.info(out_path)$size))
  cat("Next: devtools::test(); re-knit README.Rmd and the vignettes.\n")
}
