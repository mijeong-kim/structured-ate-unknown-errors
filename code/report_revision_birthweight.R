output <- "results/revision_birthweight_20261121"
z <- readRDS(file.path(output, "birthweight_analysis.rds"))
order <- c("Arm plug-in", "Arm targeted-score", "Arm one-step", "Pooled plug-in",
  "Pooled targeted-score", "OLS-HC3", "Matched-basis AIPW", "AIPW",
  "Entropy balancing", "DoubleML-IRM", "HAL-DR", "MA-DR", "GAM-AIPW",
  "NN-AIPW", "BART", "Forest-based TMLE")
r <- z$estimates[match(order, z$estimates$estimator), ]
stopifnot(!anyNA(r$estimator))
fmt <- function(x) if (is.na(x)) "--" else sprintf("%.3f", x)
start_table <- function(caption, label, headers, alignment, fixed_font=FALSE) c(
  "\\begin{table}[!htbp]", "\\centering\\small",
  paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
  if(fixed_font) paste0("\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}",alignment,"@{}}")
  else c("\\resizebox{\\textwidth}{!}{%",paste0("\\begin{tabular}{",alignment,"}")),
  "\\toprule", paste0(headers, " \\\\"), "\\midrule")
end_table <- function(note, fixed_font=FALSE) c(
  if(fixed_font) "\\bottomrule\\end{tabular*}" else "\\bottomrule\\end{tabular}}",
  "\\par\\medskip\\footnotesize", note, "\\end{table}")
lines <- start_table("Maternal smoking and infant birthweight in grams ($n=4642$; 864 smokers, 3778 nonsmokers).",
  "tab:birthweight_main", "Estimator & ATE & S.E. & 95\\% interval & Width & Split s.d. & Conv.", "lrrrrrr",
  fixed_font=TRUE)
for (i in seq_len(nrow(r))) {
  s <- r[i, ]
  dd <- z$diagnostics[z$diagnostics$estimator == s$estimator, ]
  conv <- if (!nrow(dd) || all(dd$method == "one_step")) "--" else
    sprintf("%d/%d", sum(dd$converged), nrow(dd))
  name <- paste0(s$estimator, if (nrow(dd) && any(!dd$converged, na.rm = TRUE)) "$^{*}$" else "")
  lines <- c(lines, sprintf("%s & %.3f & %.3f & $(%.3f,%.3f)$ & %.3f & %s & %s \\\\",
    name, s$estimate, s$se, s$ci_lower, s$ci_upper, s$ci_upper - s$ci_lower, fmt(s$split_sd), conv))
}
note <- paste("The five structured procedures, matched-basis AIPW, separate-arm AIPW (labeled AIPW),",
  "and GAM-AIPW use the same 10 repetitions of five-fold cross-fitting. Conv. counts training fits meeting",
  "$10^{-10}$, out of $10\\times5=50$ per iterative procedure; $50/50$ means all 50 fits converge.",
  "For one-step and external learners, a dash indicates that this score-equation criterion",
  "is not applicable, not a convergence failure. OLS-HC3 and matched-basis AIPW",
  "share the structured mean basis. Other learners retain their specified fitting schemes.",
  "DoubleML uses ten partitions; BART uses five fits with 1000 retained draws after 500 burn-in draws;",
  "forest uses five 2000-tree fits; MA-DR uses 200 model-averaging and 200 bootstrap draws.",
  "BART uncertainty is posterior-based. Forest reported low propensity estimates (about 0.028).",
  "Split s.d. is partition or repeated-fit variation, not the final sampling standard error;",
  "a dash for full-sample OLS means not applicable. Structured and cross-fitted AIPW intervals",
  "include between-partition variation. No unadjusted randomized marginal-shift estimator is",
  "reported for this observational contrast. Narrower intervals alone do not establish valid coverage.")
writeLines(c(lines, end_table(note, fixed_font=TRUE)), "results/birthweight_main_table.tex")

actg <- readRDS("results/revision_applications_final/ACTG175_analysis.rds")
logcd4 <- readRDS("results/revision_applications_final/ACTG175_log_analysis.rds")
all_diag <- rbind(cbind(application = "ACTG175", actg$diagnostics),
  cbind(application = "Birthweight", z$diagnostics),
  cbind(application = "ACTG175_log", logcd4$diagnostics))
scientific <- function(x) {
  if (!is.finite(x)) return("--")
  if (x == 0) return("$0$")
  e <- floor(log10(abs(x)))
  sprintf("$%.1f\\times10^{%d}$", x / 10^e, e)
}
audit <- do.call(rbind, lapply(split(all_diag, interaction(all_diag$application,
  all_diag$estimator), drop = TRUE), function(g) data.frame(
    application = g$application[1], estimator = g$estimator[1], method = g$method[1],
    folds = nrow(g), converged = sum(g$converged, na.rm = TRUE),
    converged_1e8 = sum(g$score_residual <= 1e-8), rescue = 100 * mean(g$fallback),
    median_updates = median(g$iterations + g$fallback_iterations),
    max_residual = max(g$score_residual), max_condition = max(g$information_condition),
    median_epsilon = if (all(is.na(g$epsilon))) NA_real_ else median(g$epsilon))))
write.csv(audit, file.path(output, "active_application_audit.csv"), row.names = FALSE)
write.csv(all_diag, file.path(output, "active_application_diagnostics.csv"), row.names = FALSE)
lines <- start_table("Application solver audit on ten shared five-fold partitions per outcome.",
  "tab:revision_application_audit",
  "Application & Estimator & Conv. & At $10^{-8}$ & Rescue (\\%) & Med. updates & Max. residual & Max. $\\kappa$ & Med. $\\hat\\epsilon$",
  "llrrrrrrr")
for (label in c("ACTG175", "Birthweight", "ACTG175_log")) {
  a <- audit[audit$application == label & audit$method != "one_step", ]
  for (i in seq_len(nrow(a))) {
    s <- a[i, ]
    lines <- c(lines, sprintf("%s & %s & %d/%d & %d/%d & %.0f & %.0f & %s & %.1f & %s \\\\",
      gsub("_log", " log", s$application), s$estimator, s$converged, s$folds,
      s$converged_1e8, s$folds, s$rescue, s$median_updates, scientific(s$max_residual),
      s$max_condition, fmt(s$median_epsilon)))
  }
  lines <- c(lines, "\\midrule")
}
writeLines(c(lines[-length(lines)], end_table(paste(
  "Each procedure and outcome scale uses $10\\times5=50$ training fits from 10 repetitions of five-fold",
  "cross-fitting; $50/50$ means all 50 meet the stated score tolerance.",
  "Rescue is the percentage of fits using the numerical-Jacobian root solver.",
  "Conv. retains the prespecified strict $10^{-10}$ criterion; the $10^{-8}$ column is diagnostic only.",
  "Updates combine safeguarded scoring and rescue iterations. Max. $\\kappa$ is the condition number",
  "of the regularized information matrix. Counts are based on actual residuals, not solver exit codes.",
  "All four iterative birthweight procedures converge on all 50 training fits per procedure.",
  "Neither root convergence nor a small condition number verifies the error or causal assumptions."))),
  "results/revision_application_audit_table.tex")

colors <- c("#315A7D", "#BE6C34")
pdf("results/birthweight_ci_forest.pdf", width = 8.5, height = 8.1)
par(mar = c(4.5, 12, 3, 1), mgp = c(2.7, .8, 0))
ypos <- rev(seq_len(nrow(r)))
plot(r$estimate, ypos, xlim = range(r$ci_lower, r$ci_upper),
  ylim = c(.4, nrow(r) + .6), yaxt = "n", ylab = "", pch = 19,
  xlab = "Smoking - nonsmoking: birthweight difference (grams)",
  main = "Maternal smoking and birthweight",
  col = ifelse(grepl("^Arm ", r$estimator), colors[1], "#4B4C50"))
segments(r$ci_lower, ypos, r$ci_upper, ypos, col = "#4B4C50", lwd = 1.5)
axis(2, ypos, r$estimator, las = 1, tick = FALSE, cex.axis = .78)
box(bty = "l"); dev.off()

d <- z$data
fitted <- rowMeans(z$predictions[["Arm plug-in"]])
residual <- d$Y - fitted
write.csv(data.frame(row = seq_len(nrow(d)), A = d$A, Y = d$Y,
  fitted = fitted, residual = residual), file.path(output, "residuals.csv"), row.names = FALSE)
pdf("results/birthweight_residual_diagnostics.pdf", width = 11, height = 3.7)
par(mfrow = c(1, 3), mar = c(4.5, 4.6, 3, 1), mgp = c(2.8, .75, 0), cex = .88)
bw <- bw.nrd0(residual)
ds <- lapply(0:1, function(a) density(residual[d$A == a], bw = bw, n = 1024))
plot(ds[[1]], xlim = range(residual), ylim = c(0, max(ds[[1]]$y, ds[[2]]$y)),
  col = colors[1], lwd = 2, main = "Birthweight residual densities", xlab = "Cross-fitted residual (g)")
lines(ds[[2]], col = colors[2], lwd = 2, lty = 2)
legend("topleft", c("A=0: nonsmoker", "A=1: smoker"), col = colors, lty = 1:2,
  lwd = 2, bty = "n", cex = .73)
p <- seq(.01, .99, length.out = 199)
plot(quantile(residual[d$A == 0], p), quantile(residual[d$A == 1], p),
  pch = 19, cex = .48, col = colors[1], xlab = "Residual quantile: A = 0",
  ylab = "Residual quantile: A = 1", main = "Between-arm Q-Q (1%-99%)")
abline(0, 1, col = "grey45", lty = 2)
plot(fitted, abs(residual), pch = 19, cex = .32, col = adjustcolor(colors[d$A + 1], .3),
  xlab = "Cross-fitted conditional mean (g)", ylab = "Absolute cross-fitted residual (g)",
  main = "Within-arm scale screening")
for (a in 0:1) {
  ix <- which(d$A == a)
  lines(lowess(fitted[ix], abs(residual[ix])), col = colors[a + 1], lwd = 2, lty = a + 1)
}
dev.off()

ps <- aggregate(raw_p ~ row + A, readRDS(
  "results/example_screen_20261121/Cattaneo_r10/analysis.rds")$propensity, mean)
sc <- read.csv("results/example_screen_20261121/Cattaneo_diagnostics/scale_ranges.csv")
pdf("results/birthweight_overlap_scale_diagnostics.pdf", width = 11, height = 3.9)
par(mfrow = c(1, 3), mar = c(4.6, 5.1, 3, 1), mgp = c(2.9, .8, 0), cex = .83)
ds <- lapply(0:1, function(a) density(ps$raw_p[ps$A == a], from = 0, to = 1))
plot(ds[[1]], col = colors[1], lwd = 2, xlim = c(0, 1),
  ylim = c(0, max(ds[[1]]$y, ds[[2]]$y)), main = "Estimated propensity", xlab = "P(smoking | baseline)")
lines(ds[[2]], col = colors[2], lwd = 2, lty = 2)
abline(v = c(.02, .98), col = "grey65", lty = 3)
legend("topright", c("A=0", "A=1"), col = colors, lty = 1:2, lwd = 2, bty = "n", cex = .8)
variables <- unique(sc$covariate)
for (stat in c("max_sd_over_min", "max_mad_over_min")) {
  plot(c(1, 1.52), c(.5, length(variables) + .5), type = "n", yaxt = "n", ylab = "",
    xlab = "Largest / smallest within-arm scale",
    main = if (stat == "max_sd_over_min") "Baseline strata: SD" else "Baseline strata: MAD")
  abline(v = c(1, 1.5), col = "grey75", lty = 3)
  for (a in 0:1) {
    s <- sc[match(paste(a, variables), paste(sc$A, sc$covariate)), ]
    points(s[[stat]], seq_along(variables) + (a - .5) * .16,
      col = colors[a + 1], pch = c(16, 17)[a + 1])
  }
  axis(2, seq_along(variables), gsub("z_", "", variables), las = 1, cex.axis = .68, tick = FALSE)
}
dev.off()

actg_dat <- read.table("data/ACTG175.txt", header = TRUE)
pdf("results/empirical_outcome_distributions.pdf", width = 10.5, height = 7)
par(mfrow = c(2, 2), mar = c(4.2, 4.5, 2.8, 1), mgp = c(2.7, .75, 0), cex = .9)
for (app in c("ACTG175", "Birthweight")) {
  value <- if (app == "ACTG175") actg_dat$cd420 else d$Y
  a <- if (app == "ACTG175") actg_dat$treat else d$A
  unit <- if (app == "ACTG175") "Week-20 CD4 count" else "Birthweight (grams)"
  hist(value, breaks = "FD", probability = TRUE, col = "#CCD6DF", border = "white",
    main = paste(app, "overall"), xlab = unit)
  ds <- lapply(0:1, function(g) density(value[a == g], bw = bw.nrd0(value)))
  plot(ds[[1]], col = colors[1], lwd = 2, xlim = range(value),
    ylim = c(0, max(ds[[1]]$y, ds[[2]]$y)), main = paste(app, "by treatment"), xlab = unit)
  lines(ds[[2]], col = colors[2], lwd = 2, lty = 2)
  legend("topright", if (app == "ACTG175") c("A=0: zidovudine", "A=1: alternatives") else
    c("A=0: nonsmoker", "A=1: smoker"), col = colors, lty = 1:2, lwd = 2, bty = "n", cex = .75)
}
dev.off()
cat("Birthweight table, active application audit and empirical figures regenerated.\n")
