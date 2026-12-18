# data-raw/manuscript_numbers.R  (added 12 Dec 2026)
#
# Every grid-based number quoted in the manuscript's howbig section (main.tex
# Section "Planning a study") and in Supplementary Section supp:howbig, from
# the shipped grid (R/sysdata.rda). Prints the values; nothing is written to
# the package. Simulated numbers (TCGA design, p = 150 check, unequal groups,
# re-simulation) come from data-raw/manuscript_simulations.R.
#
# Usage, from the package root: Rscript data-raw/manuscript_numbers.R

suppressMessages(devtools::load_all(".", quiet = TRUE))
g <- .grid(); meta <- .grid_meta()
cat("== Grid\n"); print(howbig_grid_info())
cat(sprintf("rows %d, methods %d, settings %d, min reps %d\n", nrow(g),
            length(unique(g$method)), nrow(unique(g[, c("p", "n", "n2", "perturbation", "scenario")])),
            min(g$n_reps)))
cat("cells with < 20 replicates:", sum(g$n_reps < 20), "\n")

cat("\n== Share of truly differential pairs (Deletion, baseline)\n")
d <- unique(g[g$perturbation == "deletion" & g$scenario == "baseline" & g$method == "GGL",
              c("p", "n", "n_diff_mean", "n_pairs")])
d$share_pct <- round(100 * d$n_diff_mean / d$n_pairs, 2); print(d[order(d$p, d$n), ], row.names = FALSE)

cat("\n== Worked example: p = 250, n = 500, Deletion\n")
print(power_for(p = 250, n = 500, method = "GGL", perturbation = "deletion"))
print(howbig_compare(p = 250, n = 500, perturbation = "deletion"))
for (pw in c(0.5, 0.8)) print(n_for(p = 250, power = pw, method = "GGL", perturbation = "deletion"))

cat("\n== Sample-size sweep (p = 250): power by method and n\n")
s <- g[g$p == 250 & g$n == g$n2 & g$perturbation == "deletion" & g$scenario == "baseline",
       c("method", "n", "sensitivity_mean", "achieved_fdr_mean")]
print(reshape(s[, 1:3], idvar = "method", timevar = "n", direction = "wide"), digits = 2, row.names = FALSE)
print(reshape(s[, c(1, 2, 4)], idvar = "method", timevar = "n", direction = "wide"), digits = 2, row.names = FALSE)
cat("\nSample size per group for 50% power at p = 250:\n")
for (m in unique(s$method)) {
  r <- n_for(p = 250, power = 0.5, method = m, perturbation = "deletion")
  cat(sprintf("  %-15s %s\n", m, if (is.null(r$n) || is.na(r$n)) "off grid" else round(r$n)))
}

cat("\n== Feature-size sweep (n = 1000): power by method and p\n")
f <- g[g$n == 1000 & g$n2 == 1000 & g$perturbation == "deletion" & g$scenario == "baseline",
       c("method", "p", "sensitivity_mean")]
print(reshape(f, idvar = "method", timevar = "p", direction = "wide"), digits = 2, row.names = FALSE)

cat("\n== Perturbation anchor (p = 100, n = 1000): power and achieved FDR\n")
a <- g[g$p == 100 & g$n == 1000 & g$n2 == 1000 & g$scenario == "baseline",
       c("method", "perturbation", "sensitivity_mean", "achieved_fdr_mean", "aupr_mean")]
print(a[order(a$method, a$perturbation), ], digits = 2, row.names = FALSE)

cat("\n== Leave-one-out along each sweep (interior nodes; all methods)\n")
loo <- do.call(rbind, lapply(c("n", "p"), function(ax) do.call(rbind, lapply(unique(g$method), function(m) {
  arm <- .arm_table(m, ax)
  if (nrow(arm) < 3) return(NULL)
  do.call(rbind, lapply(2:(nrow(arm) - 1), function(i) {
    x <- log(arm[[ax]][-i]); at <- log(arm[[ax]][i])
    data.frame(axis = ax, method = m, at = arm[[ax]][i],
               tpr_err = .interp(x, arm$sensitivity_mean[-i], at) - arm$sensitivity_mean[i],
               aupr_err = .interp(x, arm$aupr_mean[-i], at) - arm$aupr_mean[i])
  }))
}))))
print(aggregate(cbind(tpr = abs(tpr_err), aupr = abs(aupr_err)) ~ axis, data = loo, FUN = function(v) round(mean(v, na.rm = TRUE), 3)))
print(aggregate(cbind(tpr = abs(tpr_err), aupr = abs(aupr_err)) ~ axis, data = loo, FUN = function(v) round(max(v, na.rm = TRUE), 3)))
print(aggregate(cbind(tpr = abs(tpr_err)) ~ axis + method, data = loo, FUN = function(v) round(mean(v), 3)))
print(loo[order(-abs(loo$tpr_err)), ][1:6, ], digits = 2, row.names = FALSE)

cat("\n== Combining the sweeps (p curve scaled by the n curve) vs a simulated design\n")
# p = 100, n = 100 and n = 50 are simulated baseline cells off both sweeps.
for (m in unique(g$method)) for (nn in c(50, 100)) {
  cell <- .grid_cell(m, 100, nn, "deletion")
  narm <- .arm_table(m, "n"); parm <- .arm_table(m, "p")
  if (is.null(cell) || nrow(narm) < 2 || nn < min(narm$n)) next
  ratio <- .interp(log(narm$n), narm$sensitivity_mean, log(nn)) /
           narm$sensitivity_mean[narm$n == meta$p_arm_n]
  pred <- parm$sensitivity_mean[parm$p == 100] * ratio
  cat(sprintf("  %-15s p = 100, n = %3d: combined %.2f, simulated %.2f (error %+.2f)\n",
              m, nn, pred, cell$sensitivity_mean, pred - cell$sensitivity_mean))
}

cat("\n== Unequal groups (500, 1500) vs balanced n = 1000 at p = 100\n")
u <- g[g$p == 100 & g$n == 500 & g$n2 == 1500, c("method", "sensitivity_mean", "achieved_fdr_mean")]
b <- g[g$p == 100 & g$n == 1000 & g$n2 == 1000 & g$perturbation == "deletion" & g$scenario == "baseline",
       c("method", "sensitivity_mean")]
print(merge(u, b, by = "method", suffixes = c("_unequal", "_balanced1000")), digits = 2, row.names = FALSE)

# ---- Table for the worked example (main.tex, tab:howbig-example) ----
# howbig_compare() at p = 250, n = 500 (Deletion) and each method's sample
# size for 50% power, written as .tex for \input. Output path: first
# argument, default the manuscript tables folder of dina_simulation.
tab_out <- commandArgs(TRUE)[1]
if (is.na(tab_out)) tab_out <- "../dina_simulation/results/manuscript/tables/tab_howbig_example.tex"
cmp <- as.data.frame(howbig_compare(p = 250, n = 500, perturbation = "deletion"))
n50 <- vapply(cmp$method, function(m) {
  r <- n_for(p = 250, power = 0.5, method = m, perturbation = "deletion")$n
  if (is.null(r) || is.na(r)) NA_real_ else r
}, numeric(1))
f2 <- function(x) sprintf("%.2f", x)
flag <- cmp$achieved_fdr > 2 * 0.05
rows <- sprintf("%s & %s (%s to %s) & %s%s & %s & %s\\\\", cmp$method, f2(cmp$power),
                f2(cmp$power_lo), f2(cmp$power_hi), f2(cmp$achieved_fdr),
                ifelse(flag, "$^{\\dagger}$", ""), f2(cmp$aupr),
                ifelse(is.na(n50), "--", formatC(round(n50, -1), format = "d", big.mark = ",")))
tex <- c(
  "% Generated by howbig/data-raw/manuscript_numbers.R from the howbig grid",
  paste0("% ", gsub("\n", " ", .grid_provenance_line()), " Do not edit by hand."),
  "\\begin{table}[H]", "\\centering",
  "\\caption{\\label{tab:howbig-example}The worked example: every method at $p = 250$ features and $n = 500$ samples per group, Deletion, FDR target 0.05. Power is the TPR at the target, the mean over replicates with the 10th and 90th percentiles in brackets; achieved FDR is the mean false-discovery proportion; the last column is the sample size per group for 50\\% power, interpolated along the sample-size experiment and rounded to 10. $\\dagger$: achieved FDR more than twice the target, so part of the power comes from false calls; for these methods the sample size for 50\\% power is optimistic for the same reason. About 52 of the 31{,}125 feature pairs truly differ.}",
  "\\fontsize{9}{11}\\selectfont",
  "\\begin{tabular}{lcccc}", "\\toprule",
  "Method & Power (10th to 90th percentile) & Achieved FDR & AUPR & $n$ per group for 50\\% power\\\\",
  "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(tex, tab_out); cat("Wrote", tab_out, "\n")
