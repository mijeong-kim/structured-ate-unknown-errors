common_path <- "sim/common_error_efficiency_n500_mc1000_summary.csv"
shape_path <- "sim/treatment_overlap_n500_mc1000_summary.csv"
out_pdf <- "results/simulation_summary_figure.pdf"
out_png <- "results/simulation_summary_figure_preview.png"

common <- read.csv(common_path, stringsAsFactors = FALSE)
shape <- read.csv(shape_path, stringsAsFactors = FALSE)

method_order <- c(
  "Pooled common-error TMLE",
  "Pooled common-error plug-in (Kim)",
  "Arm-specific-error TMLE",
  "Arm-specific-error plug-in",
  "Gaussian OLS",
  "AIPW",
  "DoubleML-IRM",
  "Forest-based TMLE"
)

method_axis_labels <- c(
  "Pooled TMLE",
  "Pooled plug-in",
  "Arm TMLE",
  "Arm plug-in",
  "Gaussian OLS",
  "AIPW",
  "DoubleML-IRM",
  "Forest TMLE"
)
names(method_axis_labels) <- method_order

common <- subset(common, estimator %in% method_order)
shape <- subset(shape, estimator %in% method_order)

common$estimator <- factor(common$estimator, levels = rev(method_order))
shape$estimator <- factor(shape$estimator, levels = rev(method_order))

common_labels <- c(
  common_heavy_weak = "Heavy-tailed",
  common_skew_weak = "Skewed mixture"
)
shape_labels <- c(
  shape_strong = "Strong overlap",
  shape_weak = "Weak positivity"
)

plot_metric_panel <- function(dat, metric, scenario_levels, scenario_labels, main, xlab, cols, xlim = NULL, vline = NULL) {
  dat <- dat[dat$scenario %in% scenario_levels, , drop = FALSE]
  dat$scenario <- factor(dat$scenario, levels = scenario_levels)
  if (is.null(xlim)) {
    xlim <- range(dat[[metric]], finite = TRUE)
  }
  ypos <- seq_along(levels(dat$estimator))
  offsets <- c(-0.14, 0.14)

  plot(
    NA,
    xlim = xlim,
    ylim = c(0.5, length(ypos) + 0.5),
    yaxt = "n",
    xlab = xlab,
    ylab = "",
    main = main,
    bty = "n"
  )
  axis(
    2,
    at = ypos,
    labels = rev(unname(method_axis_labels[method_order])),
    las = 1,
    cex.axis = 0.88
  )
  abline(h = ypos, col = "grey92", lty = 1)
  if (!is.null(vline)) {
    abline(v = vline, lty = 2, lwd = 1.5, col = "grey45")
  }

  for (j in seq_along(scenario_levels)) {
    scenario_j <- scenario_levels[j]
    sub <- dat[dat$scenario == scenario_j, , drop = FALSE]
    sub <- sub[match(levels(dat$estimator), sub$estimator), , drop = FALSE]
    points(sub[[metric]], ypos + offsets[j], pch = 19, cex = 0.95, col = cols[j])
  }

  box(bty = "l")
  legend(
    "bottomright",
    legend = unname(scenario_labels[scenario_levels]),
    col = cols,
    pch = 19,
    bty = "n",
    cex = 0.82
  )
}

draw_all <- function() {
  op <- par(mfrow = c(2, 2), mar = c(4.2, 11.2, 3.1, 1.2), oma = c(0.2, 0, 1.0, 0))
  on.exit(par(op))

  plot_metric_panel(
    dat = common,
    metric = "rmse",
    scenario_levels = c("common_heavy_weak", "common_skew_weak"),
    scenario_labels = common_labels,
    main = "Common-error benchmark: RMSE",
    xlab = "RMSE",
    cols = c("#1b9e77", "#d95f02")
  )

  plot_metric_panel(
    dat = common,
    metric = "width",
    scenario_levels = c("common_heavy_weak", "common_skew_weak"),
    scenario_labels = common_labels,
    main = "Common-error benchmark: CI width",
    xlab = "Average 95% CI width",
    cols = c("#1b9e77", "#d95f02")
  )

  plot_metric_panel(
    dat = shape,
    metric = "rmse",
    scenario_levels = c("shape_strong", "shape_weak"),
    scenario_labels = shape_labels,
    main = "Treatment-specific shape benchmark: RMSE",
    xlab = "RMSE",
    cols = c("#7570b3", "#e7298a")
  )

  plot_metric_panel(
    dat = shape,
    metric = "cover",
    scenario_levels = c("shape_strong", "shape_weak"),
    scenario_labels = shape_labels,
    main = "Treatment-specific shape benchmark: coverage",
    xlab = "Empirical 95% CI coverage",
    cols = c("#7570b3", "#e7298a"),
    xlim = c(0, 1),
    vline = 0.95
  )

  mtext("Simulation summary for the principal structured and comparator estimators", outer = TRUE, cex = 1.1, font = 2)
}

pdf(out_pdf, width = 11.2, height = 8.6)
draw_all()
dev.off()

png(out_png, width = 1900, height = 1450, res = 170)
draw_all()
dev.off()
