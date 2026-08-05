actg_path <- "data/ACTG175.txt"
nsw_path <- "data/nsw_mixtape.csv"
out_pdf <- "results/empirical_outcome_distributions.pdf"
out_png <- "results/empirical_outcome_distributions_preview.png"

actg <- read.table(actg_path, header = TRUE, stringsAsFactors = FALSE)
actg <- subset(actg, is.finite(cd420) & !is.na(cd420))
actg$A <- actg$treat
actg$Y <- actg$cd420

nsw <- read.csv(nsw_path, stringsAsFactors = FALSE)
nsw$A <- nsw$treat
nsw$Y <- nsw$re78

draw_all <- function() {
  op <- par(mfrow = c(2, 2), mar = c(4.2, 4.6, 3.0, 1.2), oma = c(0.2, 0, 1.2, 0))
  on.exit(par(op))

  hist(
    actg$Y,
    breaks = "FD",
    freq = FALSE,
    col = "grey87",
    border = "white",
    main = "ACTG175: overall CD4 distribution",
    xlab = "Week-20 CD4 count",
    ylab = "Density",
    bty = "n"
  )
  lines(density(actg$Y), lwd = 2, col = "#1b9e77")
  box(bty = "l")

  dens_actg_0 <- density(actg$Y[actg$A == 0], na.rm = TRUE)
  dens_actg_1 <- density(actg$Y[actg$A == 1], na.rm = TRUE)
  plot(
    dens_actg_0,
    lwd = 2,
    col = "#1b9e77",
    main = "ACTG175: CD4 by treatment arm",
    xlab = "Week-20 CD4 count",
    ylab = "Density",
    bty = "n"
  )
  lines(dens_actg_1, lwd = 2, col = "#d95f02")
  legend(
    "topright",
    legend = c("A = 0 (zidovudine)", "A = 1 (alternative therapy)"),
    col = c("#1b9e77", "#d95f02"),
    lwd = 2,
    bty = "n",
    cex = 0.85
  )
  box(bty = "l")

  hist(
    nsw$Y,
    breaks = "FD",
    freq = FALSE,
    col = "grey87",
    border = "white",
    main = "NSW: overall earnings distribution",
    xlab = "1978 earnings",
    ylab = "Density",
    bty = "n"
  )
  lines(density(nsw$Y), lwd = 2, col = "#7570b3")
  abline(v = 0, lty = 2, col = "grey40")
  box(bty = "l")

  dens_nsw_0 <- density(nsw$Y[nsw$A == 0], na.rm = TRUE)
  dens_nsw_1 <- density(nsw$Y[nsw$A == 1], na.rm = TRUE)
  plot(
    dens_nsw_0,
    lwd = 2,
    col = "#7570b3",
    main = "NSW: earnings by treatment arm",
    xlab = "1978 earnings",
    ylab = "Density",
    bty = "n"
  )
  lines(dens_nsw_1, lwd = 2, col = "#e7298a")
  abline(v = 0, lty = 2, col = "grey40")
  legend(
    "topright",
    legend = c("A = 0 (control)", "A = 1 (treated)"),
    col = c("#7570b3", "#e7298a"),
    lwd = 2,
    bty = "n",
    cex = 0.85
  )
  box(bty = "l")

  mtext("Observed outcome distributions for the empirical illustrations", outer = TRUE, cex = 1.1, font = 2)
}

pdf(out_pdf, width = 10.5, height = 8.2)
draw_all()
dev.off()

png(out_png, width = 1700, height = 1320, res = 170)
draw_all()
dev.off()
