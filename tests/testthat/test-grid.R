test_that("in-grid cells are returned exactly", {
  r <- power_for(250, 1000, "FGL")
  expect_s3_class(r, "howbig_power")
  expect_equal(r$provenance, "in_grid")
  expect_true(r$n_reps >= 20)
  expect_true(r$sensitivity > 0 && r$sensitivity < 1)
})

test_that("on-arm queries interpolate between their neighbours", {
  lo <- power_for(250, 1000, "FGL")$sensitivity
  hi <- power_for(250, 2000, "FGL")$sensitivity
  mid <- power_for(250, 1500, "FGL")
  expect_equal(mid$provenance, "interpolated")
  expect_true(mid$sensitivity > lo && mid$sensitivity < hi)
  expect_equal(power_for(150, 1000, "FGL")$provenance, "interpolated")
})

test_that("off-grid designs are flagged with the reason, not guessed", {
  r <- power_for(150, 1500, "FGL")
  expect_equal(r$provenance, "simulate_required")
  expect_true(is.na(r$sensitivity))
  expect_match(paste(r$off_reason, collapse = " "), "neither sweep")
  # nearest simulated design and the exact call to run
  expect_false(is.null(r$nearest))
  expect_match(r$simulate_call,
               'power_for\\(p = 150, n = 1500, method = "FGL", perturbation = "deletion", simulate = TRUE\\)',
               fixed = FALSE)
  out <- capture.output(print(r))
  expect_true(any(grepl("Nearest simulated design", out)))
  expect_true(any(grepl("simulate = TRUE", out)))

  expect_match(power_for(250, c(500, 1500), "FGL")$off_reason, "unequal groups")
  expect_match(paste(power_for(250, 1000, "FGL", fdr = 0.1)$off_reason,
                     collapse = " "), "FDR target")
  # magnitude is answered only where it was simulated
  act <- howbig_coverage("FGL", "magnitude")
  expect_equal(power_for(act$p[1], act$n[1], "FGL", "magnitude")$provenance,
               "in_grid")
  expect_equal(power_for(act$p[1], act$n[1] + 1, "FGL", "magnitude")$provenance,
               "simulate_required")
})

test_that("print reads as a sentence and reports differential edges", {
  out <- capture.output(print(power_for(250, 1000, "FGL")))
  expect_match(out[2], "^With 1000 samples per group and 250 features, FGL")
  expect_true(any(grepl("Truly differential edges: about [0-9]+ of 31,125", out)))
  expect_true(any(grepl("^  Grid:", out)))
  r <- power_for(250, 1000, "FGL")
  expect_true(r$n_diff > 10 && r$n_diff < 200)
  expect_equal(r$n_pairs, 250 * 249 / 2)
  expect_equal(r$diff_share, r$n_diff / r$n_pairs)
})

test_that("miscalibration and metric holes are surfaced in plain language", {
  hits <- howbig_coverage()
  bad <- hits[is.finite(hits$achieved_fdr_mean) & hits$achieved_fdr_mean > 0.1, ][1, ]
  skip_if(is.na(bad$method), "no miscalibrated cell in this grid")
  r <- power_for(bad$p, bad$n, bad$method, bad$perturbation, scenario = bad$scenario)
  expect_match(paste(r$notes, collapse = " "), "well above the 5% target")
  expect_match(paste(capture.output(print(r)), collapse = " "),
               "would not keep the false discovery rate")

  hole <- hits[!is.finite(hits$sensitivity_mean) & is.finite(hits$aupr_mean), ][1, ]
  skip_if(is.na(hole$method), "no AUPR-only cell in this grid")
  h <- power_for(hole$p, hole$n, hole$method, hole$perturbation)
  expect_true(is.na(h$sensitivity) && is.finite(h$aupr))
})

test_that("thin cells are flagged", {
  thin <- howbig_coverage()
  thin <- thin[thin$n_reps < 20, ][1, ]
  skip_if(is.na(thin$method), "no thin cell in this grid")
  r <- power_for(thin$p, thin$n, thin$method, thin$perturbation)
  expect_match(paste(r$notes, collapse = " "), "only [0-9]+ simulated replicates")
})

test_that("n_for inverts the sample-size sweep monotonically", {
  n50 <- n_for(250, 0.50, "FGL")
  n70 <- n_for(250, 0.70, "FGL")
  expect_true(n50$n < n70$n)
  expect_true(is.finite(n70$achieved_fdr))
  expect_match(capture.output(print(n70))[2], "^To detect about 70%")
  off <- n_for(100, 0.8, "FGL")
  expect_equal(off$provenance, "simulate_required")
  expect_match(off$simulate_call, "n_for\\(p = 100, power = 0.8")
  expect_true(is.na(n_for(250, 0.99, "FGL")$n))
})

test_that("howbig_compare returns one tidy row per method", {
  cmp <- howbig_compare(250, 1000, perturbation = "deletion")
  expect_s3_class(cmp, "howbig_compare")
  expect_setequal(cmp$method, howbig:::.grid_methods())
  expect_named(cmp, c("method", "power", "power_lo", "power_hi", "achieved_fdr",
                      "fdr_above_target", "aupr", "source", "n_reps"))
  expect_true(all(cmp$source == "in_grid"))
  expect_equal(cmp$fdr_above_target, cmp$achieved_fdr > 0.1)
  out <- capture.output(print(cmp))
  expect_true(any(grepl("Truly differential edges", out)))
  sub <- howbig_compare(250, 1000, methods = c("JGL_BIC", "ggl"))
  expect_equal(sub$method, c("FGL", "GGL"))
  # manuscript example runs (off grid now, but must not error)
  expect_s3_class(howbig_compare(p = 100, n = 500, perturbation = "deletion"),
                  "howbig_compare")
})

test_that("plots draw with both engines", {
  pdf(NULL); on.exit(dev.off())
  r <- power_for(250, 1500, "FGL")
  expect_null(plot(r, engine = "base"))
  expect_null(plot(howbig_compare(250, 1000), engine = "base"))
  expect_null(plot(n_for(250, 0.6, "FGL"), engine = "base"))
  expect_null(plot(power_for(150, 1500, "FGL"), engine = "base"))
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(r, engine = "ggplot2"), "ggplot")
  expect_s3_class(plot(howbig_compare(250, 1000)), "ggplot")
  expect_s3_class(plot(n_for(250, 0.6, "FGL")), "ggplot")
  expect_silent(print(plot(power_for(100, 1000, "FGL", "magnitude"))))
  # a design with no grid cells at all still plots, without warnings
  expect_silent(print(plot(power_for(250, 1000, "FGL", "magnitude"))))
})

test_that("grid provenance is reported", {
  info <- howbig_grid_info()
  expect_s3_class(info, "howbig_grid_info")
  expect_true(all(c("status", "source_commit", "built", "reps_target") %in% names(info)))
  expect_true(any(grepl("Grid:", capture.output(print(info)))))
})

test_that("coverage filters by method and perturbation", {
  cov <- howbig_coverage("JGL_BIC", "structural")
  expect_true(all(cov$method == "FGL"))
  expect_true(all(cov$perturbation == "deletion"))
})
