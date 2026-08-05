args <- commandArgs(trailingOnly = TRUE)
data_path <- if (length(args) >= 1L) args[1L] else "data/nsw_mixtape.csv"
results_path <- if (length(args) >= 2L) args[2L] else "results/nsw_main_results.csv"
output_dir <- if (length(args) >= 3L) args[3L] else "results"
outcome_scale <- if (length(args) >= 4L) args[4L] else "asinh"
if (!outcome_scale %in% c("asinh", "raw")) {
  stop("outcome_scale must be either 'asinh' or 'raw'.")
}

dat <- read.csv(data_path, stringsAsFactors = FALSE)
dat$Y <- if (outcome_scale == "raw") dat$re78 else asinh(dat$re78)
dat$A <- dat$treat
dat$re74_t <- asinh(dat$re74)
dat$re75_t <- asinh(dat$re75)
for (name in c("black", "hisp", "marr", "nodegree")) {
  dat[[name]] <- factor(dat[[name]])
}

results <- read.csv(results_path, stringsAsFactors = FALSE)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
ate_axis_label <- if (outcome_scale == "raw") {
  "ATE on original 1978-earnings scale (dollars)"
} else {
  expression("ATE on " * asinh * "(RE78) scale")
}

pdf(file.path(output_dir, "nsw_ci_forest.pdf"), width = 8.6, height = 6.8)
op <- par(mar = c(4.5, 9.3, 2.7, 1.2))
row_id <- rev(seq_len(nrow(results)))
x_rng <- range(c(results$ci_lower, results$ci_upper))
plot(
  NA, xlim = x_rng, ylim = c(0.5, nrow(results) + 0.5), yaxt = "n",
  xlab = ate_axis_label, ylab = "",
  main = "NSW empirical comparison", bty = "n"
)
axis(2, at = row_id, labels = results$estimator, las = 1, cex.axis = 0.82)
abline(v = 0, lty = 2, col = "grey45")
segments(results$ci_lower, row_id, results$ci_upper, row_id, lwd = 2, col = "grey35")
points(results$estimate, row_id, pch = 19, cex = 1.0)
box(bty = "l")
par(op)
dev.off()

pdf(file.path(output_dir, "nsw_outcome_hist.pdf"), width = 8.6, height = 4.2)
op <- par(mfrow = c(1, 2), mar = c(4.5, 4.6, 2.7, 1.2), oma = c(0, 0, 1.2, 0))
hist(dat$re78, breaks = "FD", col = "grey85", border = "white", main = "Raw RE78",
     xlab = "1978 earnings", ylab = "Frequency", bty = "n")
abline(v = 0, lty = 2, col = "grey35")
box(bty = "l")
hist(asinh(dat$re78), breaks = "FD", col = "grey85", border = "white", main = expression(asinh(RE78)),
     xlab = expression(asinh(RE78)), ylab = "", bty = "n")
abline(v = 0, lty = 2, col = "grey35")
box(bty = "l")
mtext(sprintf("Experimental NSW sample; %.1f%% of observed RE78 values are zero.", 100 * mean(dat$re78 == 0)),
      outer = TRUE, cex = 0.9)
par(op)
dev.off()

fit <- lm(Y ~ A + age + educ + black + hisp + marr + nodegree + re74_t + re75_t +
            A:re74_t + A:re75_t, data = dat)
res <- residuals(fit)
res_0 <- res[dat$A == 0]
res_1 <- res[dat$A == 1]
q_prob <- seq(0.01, 0.99, length.out = 99L)
q_0 <- quantile(res_0, probs = q_prob, names = FALSE)
q_1 <- quantile(res_1, probs = q_prob, names = FALSE)

pdf(file.path(output_dir, "nsw_residual_diagnostics.pdf"), width = 8.6, height = 4.2)
op <- par(mfrow = c(1, 2), mar = c(4.5, 4.8, 2.7, 1.2))
density_0 <- density(res_0)
density_1 <- density(res_1)
plot(density_0, lwd = 2, col = "black", main = "Treatment-stratified residual densities",
     xlab = "Residual", ylab = "Density", bty = "n")
lines(density_1, lwd = 2, col = "grey45", lty = 2)
legend("topright", legend = c("Control", "Treated"), col = c("black", "grey45"),
       lty = c(1, 2), lwd = 2, bty = "n", cex = 0.9)
box(bty = "l")
plot(q_0, q_1, pch = 16, cex = 0.45, col = "grey25", main = "Residual Q--Q comparison",
     xlab = "Control residual quantiles", ylab = "Treated residual quantiles", bty = "n")
abline(0, 1, lty = 2, col = "grey45")
box(bty = "l")
par(op)
dev.off()
