# Method wrappers for the on-demand simulator.
#
# Ported from the DiNA pipeline (inspo_code/03_estimate.R, fit_method())
# with the same hyperparameters the grid was built with, so simulated cells
# are comparable to gridded ones. Each wrapper returns only what scoring
# needs:
#   score    : p x p differential score (higher = more likely differential)
#   pip_diff : p x p posterior P(edge differs) -- multiGGM only
#
# Method packages are Suggests (several are GitHub-only); they are checked
# once, up front, by .check_method_pkgs().

# Keyed by manuscript label (see .HOWBIG_METHOD_TABLE in names.R).
.check_method_pkgs <- function(method) {
  info <- .method_info(method)
  if (!isTRUE(info$simulate)) {
    stop("howbig cannot simulate ", method, " yet. Methods it can simulate: ",
         paste(.HOWBIG_METHOD_TABLE$method[.HOWBIG_METHOD_TABLE$simulate],
               collapse = ", "), ".", call. = FALSE)
  }
  pkgs <- info$pkg[nzchar(info$pkg)]
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Simulating ", method, " requires package(s): ",
         paste(missing, collapse = ", "),
         ". See the DESCRIPTION 'Remotes' field for install sources.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# Methods whose inference uses posterior probabilities, not a permutation null.
.BAYES_METHODS <- c("scale-multiGGM", "mGHS")

.fit_method <- function(method, dat) {
  switch(method,
    "FGL"            = .fit_jgl(dat, penalty = "fused"),
    "GGL"            = .fit_jgl(dat, penalty = "group"),
    "DSS-FGL"        = .fit_ssjgl(dat, penalty = "fused"),
    "DSS-GGL"        = .fit_ssjgl(dat, penalty = "group"),
    "scale-multiGGM" = .fit_multiggm(dat),
    "mGHS"           = .fit_mghs(dat),
    "JRF"            = .fit_jrf(dat),
    "InvCov"         = .fit_invcov(dat),
    stop("No simulation wrapper for method: ", method, call. = FALSE)
  )
}

# Posterior probability that an edge differs, for the Bayesian call rule.
# With a numeric `c` (the manuscript's rule, c = 0.10) it is
# P(|theta1_ij - theta2_ij| > c | data); with c = NA it is the legacy rule
# the earlier grid used, P(edge in exactly one group) for scale-multiGGM.
.bayes_c <- function() .family()$bayes_c

.abs_diff <- function(theta) abs(theta[[1]] - theta[[2]])

# --- JGL, BIC-tuned (two-stage lambda1 then lambda2 grid search) ----------

.vbic <- function(dat, theta, thr = 1e-4) {
  sum(vapply(seq_along(dat), function(k) {
    n <- nrow(dat[[k]])
    S <- stats::cov(dat[[k]])
    Th <- theta[[k]]
    sum(diag(S %*% Th)) -
      determinant(Th, logarithm = TRUE)$modulus[1] +
      log(n) * sum(abs(Th) >= thr) / n
  }, numeric(1)))
}

.fit_jgl <- function(dat, penalty, n_lambda = 10L) {
  S_pool <- (stats::cov(dat[[1]]) + stats::cov(dat[[2]])) / 2
  signal <- stats::median(abs(S_pool[upper.tri(S_pool)]))
  lam_seq <- exp(seq(log(signal / 50), log(signal * 2), length.out = n_lambda))
  jgl <- function(l1, l2) JGL::JGL(Y = dat, penalty = penalty, lambda1 = l1,
                                   lambda2 = l2, return.whole.theta = TRUE)
  bic1 <- vapply(lam_seq, function(l) .vbic(dat, jgl(l, lam_seq[1])$theta),
                 numeric(1))
  l1 <- lam_seq[which.min(bic1)]
  bic2 <- vapply(lam_seq, function(l) .vbic(dat, jgl(l1, l)$theta), numeric(1))
  l2 <- lam_seq[which.min(bic2)]
  list(score = .abs_diff(jgl(l1, l2)$theta))
}

# --- SSJGL (spike-and-slab JGL, 3-step v0 ladder) --------------------------

.fit_ssjgl <- function(dat, penalty) {
  lambda1 <- 1
  v0s <- lambda1 / (lambda1 + (1:3) * 5)
  fit <- spikeyglass::ssjgl(Y = dat, penalty = penalty, lambda0 = 1,
                            lambda1 = lambda1, lambda2 = 1, v1 = 1, v0s = v0s,
                            a = 1, b = 1, doubly = TRUE, normalize = FALSE)
  list(score = .abs_diff(fit$thetalist[[length(v0s)]]))
}

# --- scale-multiGGM (multiGGM, method "ssvs": SSVS + MRF coupling) -------
# Same model and hyperparameters as the source study's "multiGGM" config.
# Ranking score: |posterior-mean theta1 - theta2| (manuscript), or the
# PIP-masked version the earlier grid used (family$bayes_score = "masked").

.fit_multiggm <- function(dat, burnin = 5000L, nsave = 1000L, nchains = 2L,
                          pip_mask_thr = 0.05) {
  fam <- .family()
  cc <- .bayes_c()
  fit <- multiGGM::multiggm_mcmc(
    data_list = dat, method = "ssvs", burnin = burnin, nsave = nsave,
    nchains = nchains, parallel = FALSE, seed = 123,
    hyper = list(v0 = 0.0004, v1 = 1, lambda = 1, a = 1, b = 4,
                 alpha = 2, beta = 5, w = 0.8, alpha_prop = 1, beta_prop = 1))
  chains <- if (inherits(fit, "multiggm_fit_list")) seq_len(fit$nchains) else 1L
  avg <- function(f) Reduce(`+`, lapply(chains, function(ch) f(fit, chain = ch))) /
    length(chains)
  theta_ch <- lapply(chains, function(ch) multiGGM::posterior_precision(fit, chain = ch))
  theta <- lapply(1:2, function(k)
    Reduce(`+`, lapply(theta_ch, `[[`, k)) / length(chains))
  if (identical(fam$bayes_score, "masked")) {
    pip <- avg(multiGGM::pip_edges)
    theta <- list(theta[[1]] * (pip[, , 1] >= pip_mask_thr),
                  theta[[2]] * (pip[, , 2] >= pip_mask_thr))
  }
  pip_diff <- if (is.na(cc)) avg(multiGGM::pip_diff_edge)
              else .p_exceed(fit, ncol(dat[[1]]), cc)
  list(score = .abs_diff(theta), pip_diff = pip_diff)
}

# --- mGHS (multiple graphical horseshoe, via multiGGM method "mghs") -----
# Source-study settings: 10,000 iterations, 5,000 burn-in, t_mean 0.6,
# t_var 0.05; running summaries of the difference instead of saved draws.

.fit_mghs <- function(dat, B = 10000L, bn = 5000L) {
  cc <- .bayes_c()
  if (is.na(cc)) cc <- 0.10
  fit <- multiGGM::multiggm_mcmc(
    data_list = dat, method = "mghs", burnin = bn, nsave = B - bn,
    save_draws = FALSE, hyper = list(t_mean = 0.6, t_var = 0.05),
    max_attempts = 3L, diff_deltas = cc)
  theta <- unname(stats::coef(fit))
  list(score = .abs_diff(theta), pip_diff = .p_exceed(fit, ncol(dat[[1]]), cc))
}

# P(|theta1_ij - theta2_ij| > c | data) as a symmetric p x p matrix.
.p_exceed <- function(fit, p, cc) {
  ds <- multiGGM::diff_summary(fit, scale = "precision", deltas = cc,
                               probs = NULL)
  v <- ds[[grep("^p_exceed_", names(ds))[1]]]
  m <- matrix(0, p, p)
  m[cbind(ds$i, ds$j)] <- v
  m + t(m)
}

# --- JRF (joint random forests; |importance1 - importance2|) --------------

.fit_jrf <- function(dat, ntree = 1000L) {
  p <- ncol(dat[[1]])
  genes <- paste0("V", seq_len(p))
  X <- lapply(dat, function(d) {
    z <- scale(d)
    z[, !is.finite(colSums(z))] <- 0     # constant columns -> no signal
    t(z)                                 # iJRF wants p x n
  })
  fit <- iJRFNet::iJRF(X = X, ntree = ntree, mtry = round(sqrt(p - 1)),
                       genes.name = genes)
  idx <- stats::setNames(seq_len(p), genes)
  r <- idx[as.character(fit[, "gene1"])]
  c <- idx[as.character(fit[, "gene2"])]
  d <- abs(as.numeric(fit[, "importance1"]) - as.numeric(fit[, "importance2"]))
  score <- matrix(0, p, p)
  score[cbind(r, c)] <- d
  score[cbind(c, r)] <- d
  list(score = score)
}

# --- InvCov (unregularized inverse / pseudoinverse baseline) --------------

.fit_invcov <- function(dat) {
  theta <- lapply(dat, function(X) {
    S <- stats::cov(X)
    out <- tryCatch(solve(S), error = function(e) MASS::ginv(S))
    (out + t(out)) / 2
  })
  list(score = .abs_diff(theta))
}
