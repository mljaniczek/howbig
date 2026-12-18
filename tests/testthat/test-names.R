test_that("manuscript method names and internal aliases resolve", {
  norm <- howbig:::.normalize_method
  expect_equal(norm("FGL"), "FGL")
  expect_equal(norm("JGL_BIC"), "FGL")
  expect_equal(norm("JGL_BIC_GGL"), "GGL")
  expect_equal(norm("SSJGL"), "DSS-FGL")
  expect_equal(norm("SSJGL_GGL"), "DSS-GGL")
  expect_equal(norm("multiGGM"), "scale-multiGGM")
  expect_equal(norm("scale-multiGGM"), "scale-multiGGM")
  expect_equal(norm("dss_ggl"), "DSS-GGL")
  expect_equal(norm("Dss Fgl"), "DSS-FGL")
  for (m in c("mGHS", "DiffNetFDR", "ONDSA", "InvCov", "JRF"))
    expect_equal(norm(tolower(m)), m)
})

test_that("old and new names give identical answers", {
  expect_identical(power_for(250, 1000, "JGL_BIC", "structural"),
                   power_for(250, 1000, "FGL", "deletion"))
  expect_identical(power_for(250, 1000, "SSJGL_GGL", "magnitude"),
                   power_for(250, 1000, "DSS-GGL", "magnitude"))
  expect_identical(power_for(250, 1000, "multiGGM", "both"),
                   power_for(250, 1000, "scale-multiGGM", "deletion_magnitude"))
})

test_that("perturbation names and aliases resolve", {
  norm <- howbig:::.normalize_perturbation
  # manuscript names and labels
  expect_equal(norm("deletion"), "deletion")
  expect_equal(norm("magnitude"), "magnitude")
  expect_equal(norm("Magnitude"), "magnitude")
  expect_equal(norm("deletion_magnitude"), "deletion_magnitude")
  expect_equal(norm("Deletion + Magnitude"), "deletion_magnitude")
  # earlier names still accepted
  expect_equal(norm("activation"), "magnitude")
  expect_equal(norm("Activation"), "magnitude")
  expect_equal(norm("deletion_activation"), "deletion_magnitude")
  expect_equal(norm("Deletion + Activation"), "deletion_magnitude")
  expect_equal(norm("structural"), "deletion")
  expect_equal(norm("both"), "deletion_magnitude")
})

test_that("output says Magnitude, never Activation", {
  r <- power_for(100, 1000, "FGL", "activation")
  expect_equal(r$perturbation, "magnitude")
  out <- paste(capture.output(print(r)), collapse = " ")
  expect_match(out, "Magnitude")
  expect_false(grepl("ctivation", out))
  expect_true(all(howbig_coverage()$perturbation %in%
                    c("deletion", "magnitude", "deletion_magnitude")))
})

test_that("achieved FDR counts replicates with no calls as 0", {
  # V / max(R, 1): a replicate that calls nothing has false discovery
  # proportion 0, not NA, so every replicate enters the mean.
  # 3 features -> 3 pairs (upper triangle): pairs 1-2 truly differ.
  gold <- list(delta = c(TRUE, TRUE, FALSE))
  pip <- function(v) { m <- matrix(0, 3, 3); m[upper.tri(m)] <- v; m }
  fit <- function(v) list(score = pip(v), pip_diff = pip(v))
  sc <- function(v) howbig:::.score_rep(fit(v), gold, NULL, 0.05)
  none <- sc(c(0, 0, 0))                    # posterior rule calls nothing
  expect_equal(unname(none["achieved_fdr"]), 0)
  expect_equal(unname(none["sensitivity"]), 0)
  half <- sc(c(1, 0, 1))                    # one true, one false call
  expect_equal(unname(half["achieved_fdr"]), 0.5)
  # in the shipped grid every cell has an achieved FDR, including cells
  # where some replicates made no calls
  g <- howbig:::.grid()
  expect_true(all(is.finite(g$achieved_fdr_mean[is.finite(g$sensitivity_mean)])))
  expect_true(all(g$n_reps_fdr == g$n_reps |
                    !is.finite(g$sensitivity_mean)))
})

test_that("unknown names list the choices and suggest the closest", {
  expect_error(power_for(250, 1000, "GLL"), 'Did you mean "GGL"')
  expect_error(power_for(250, 1000, "NOPE"), "Valid choices: \"FGL\"")
  expect_error(power_for(250, 1000, "FGL", "deleton"), 'Did you mean "deletion"')
  expect_error(power_for(250, 1000, "FGL", "sideways"), "choosing-a-perturbation")
  expect_error(power_for(250, 1000, "FGL", scenario = "censord_25"),
               'Did you mean "censored_25"')
})

test_that("methods not in the grid are flagged, not errors", {
  missing <- setdiff(howbig_methods()$method, howbig:::.grid_methods())
  skip_if(!length(missing), "every method is in this grid")
  r <- power_for(250, 1000, missing[1])
  expect_equal(r$provenance, "simulate_required")
  expect_match(r$off_reason[1], "not in the current grid")
})

test_that("howbig_methods and howbig_scenarios describe the vocabulary", {
  m <- howbig_methods()
  expect_equal(m$method, c("FGL", "GGL", "DSS-FGL", "DSS-GGL", "DiffNetFDR",
                           "ONDSA", "scale-multiGGM", "mGHS", "JRF", "InvCov"))
  expect_true(all(howbig:::.grid_methods() %in% m$method[m$in_grid]))
  s <- howbig_scenarios()
  expect_true("baseline" %in% s$scenario[s$in_grid])
})

test_that("the rebuild name map uses valid howbig names", {
  path <- test_path("..", "..", "data-raw", "name_map.csv")
  skip_if_not(file.exists(path))
  map <- utils::read.csv(path, stringsAsFactors = FALSE, na.strings = "")
  inc <- map[as.logical(map$include), ]
  meth <- inc[inc$kind == "method", ]
  set <- inc[inc$kind == "setting", ]
  expect_silent(vapply(meth$howbig_name, howbig:::.normalize_method, ""))
  expect_silent(vapply(set$perturbation, howbig:::.normalize_perturbation, ""))
  expect_silent(vapply(set$scenario, howbig:::.normalize_scenario, ""))
  expect_false(anyDuplicated(map$source_id) > 0)
  expect_true(all(is.finite(set$p) & is.finite(set$n)))
})
