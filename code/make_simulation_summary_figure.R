summary <- read.csv("results/revision_report/main_summary.csv", stringsAsFactors = FALSE)
out_pdf <- "results/simulation_summary_figure.pdf"
out_png <- "results/simulation_summary_figure_preview.png"

selected <- c("Arm plug-in", "Arm targeted-score", "Arm one-step", "Pooled plug-in",
              "Pooled targeted-score", "OLS-HC3", "AIPW", "DoubleML-IRM",
              "Forest-based TMLE")
scenario_labels <- c(
  common_heavy_weak = "Common heavy-tailed error",
  common_skew_weak = "Common skewed-mixture error",
  shape_strong = "Shape / strong overlap",
  shape_weak = "Shape / weak positivity"
)
scenario_pch <- c(1L, 17L)
scenario_cols <- c("#176C72", "#C17635")
scenario_offsets <- c(-0.18, 0.18)
panels <- list(
  list(c("common_heavy_weak", "common_skew_weak"), "rmse", "Common error: RMSE"),
  list(c("common_heavy_weak", "common_skew_weak"), "width", "Common error: interval width"),
  list(c("shape_strong", "shape_weak"), "rmse", "Arm-specific shape: RMSE"),
  list(c("shape_strong", "shape_weak"), "coverage", "Arm-specific shape: coverage")
)
stopifnot(!anyDuplicated(summary[c("scenario", "estimator")]))
for (scenario in names(scenario_labels)) {
  d <- summary[summary$scenario == scenario, ]
  d <- d[match(selected, d$estimator), ]
  stopifnot(identical(d$estimator, selected), all(d$attempted == 1000L),
            all(is.finite(as.matrix(d[c("rmse", "width", "coverage")]))))
}

draw_all <- function() {
  op <- par(mfrow = c(2, 2), mar = c(4, 10.4, 6.3, 1), mgp = c(2.6, .7, 0))
  on.exit(par(op))
  for (panel in panels) {
    y <- rev(seq_along(selected))
    z <- summary[summary$scenario %in% panel[[1]] & summary$estimator %in% selected, ]
    xlim <- if (panel[[2]] == "coverage") c(0, 1) else range(z[[panel[[2]]]])
    plot(NA, xlim = xlim, ylim = c(.5, length(y) + .5),
         yaxt = "n", ylab = "", xlab = panel[[2]], bty = "l")
    title(main = panel[[3]], line = 5, cex.main = 1.12)
    axis(2, y, sub(" targeted-score$", " TSE", selected), las = 1, cex.axis = .95, tick = FALSE)
    abline(h = y, col = "grey93")
    if (panel[[2]] == "coverage") abline(v = .95, lty = 2, col = "grey40")
    for (j in seq_along(panel[[1]])) {
      d <- z[z$scenario == panel[[1]][j], ]
      d <- d[match(selected, d$estimator), ]
      points(d[[panel[[2]]]], y + scenario_offsets[j],
             pch = scenario_pch[j], col = scenario_cols[j], cex = 1, lwd = 1.2)
    }
    legend("top", inset = c(0, -.20), xpd = NA,
           legend = unname(scenario_labels[panel[[1]]]),
           pch = scenario_pch, col = scenario_cols, pt.cex = 1, pt.lwd = 1.2,
           cex = .9, bty = "n")
  }
}

pdf(out_pdf, width = 11.2, height = 8.6, pointsize = 14, bg = "white")
draw_all()
invisible(dev.off())
png(out_png, width = 11.2, height = 8.6, units = "in", res = 170,
    pointsize = 14, bg = "white")
draw_all()
invisible(dev.off())
