source("code/structured_tmle_helpers.R")

prepare_actg175 <- function(path = "data/ACTG175.txt") {
  dat <- read.table(path, header = TRUE, stringsAsFactors = FALSE)
  dat$A <- dat$treat
  dat$Y <- dat$cd420
  dat <- subset(
    dat,
    is.finite(Y) & !is.na(Y),
    select = c(
      A, Y, age, wtkg, hemo, homo, drugs, karnof, oprior, z30,
      preanti, race, gender, str2, strat, symptom, cd40, cd80
    )
  )
  factor_vars <- c("hemo", "homo", "drugs", "oprior", "z30", "race", "gender", "str2", "strat", "symptom")
  dat[factor_vars] <- lapply(dat[factor_vars], factor)
  numeric_vars <- c("age", "wtkg", "karnof", "preanti", "cd40", "cd80")
  for (v in numeric_vars) {
    dat[[paste0("z_", v)]] <- as.numeric(scale(dat[[v]], center = TRUE, scale = TRUE))
  }
  list(
    dat = dat,
    fit_formula = Y ~ A + z_age + z_wtkg + z_karnof + z_preanti + z_cd40 + z_cd80 +
      hemo + homo + drugs + oprior + z30 + race + gender + str2 + strat + symptom +
      A:z_cd40,
    title = "ACTG175 residual diagnostics",
    left_title = "Residual densities by arm",
    xlab = "Residual CD4 count",
    labels = c("A = 0 (zidovudine)", "A = 1 (alternative therapy)")
  )
}

prepare_nsw <- function(path = "data/nsw_mixtape.csv") {
  dat <- read.csv(path, stringsAsFactors = FALSE)
  dat$A <- dat$treat
  dat$Y <- dat$re78
  dat$re74_t <- asinh(dat$re74)
  dat$re75_t <- asinh(dat$re75)
  for (name in c("black", "hisp", "marr", "nodegree")) {
    dat[[name]] <- factor(dat[[name]])
  }
  list(
    dat = dat,
    fit_formula = Y ~ A + age + educ + black + hisp + marr + nodegree + re74_t + re75_t +
      A:re74_t + A:re75_t,
    title = "NSW residual diagnostics",
    left_title = "Residual densities by arm",
    xlab = "Residual 1978 earnings",
    labels = c("A = 0 (control)", "A = 1 (treated)")
  )
}

make_resid_df <- function(dat, fit_formula, treatment_var = "A", info_ridge = 1e-6) {
  fit <- fit_tmle_core(dat = dat, fit_formula = fit_formula, treatment_var = treatment_var, info_ridge = info_ridge)
  rhs_formula <- delete.response(terms(fit_formula))
  x <- model.matrix(rhs_formula, data = dat)
  y <- dat[[all.vars(fit_formula)[1L]]]
  resid <- as.numeric(y - x %*% fit$beta)
  data.frame(A = dat[[treatment_var]], resid = resid)
}

panel_plot <- function(df, main_title, pdf_path, png_path, xlab, labels, left_title) {
  cols <- c("#1b9e77", "#d95f02")
  vals0 <- df$resid[df$A == 0]
  vals1 <- df$resid[df$A == 1]
  probs <- seq(0.02, 0.98, length.out = min(length(vals0), length(vals1)))
  qq0 <- quantile(vals0, probs = probs, na.rm = TRUE, names = FALSE)
  qq1 <- quantile(vals1, probs = probs, na.rm = TRUE, names = FALSE)
  dens0 <- density(vals0, na.rm = TRUE)
  dens1 <- density(vals1, na.rm = TRUE)

  draw_one <- function() {
    op <- par(mfrow = c(1, 2), mar = c(4.2, 4.6, 3.2, 1.2), oma = c(0, 0, 1.8, 0))
    on.exit(par(op))

    plot(dens0, col = cols[1], lwd = 2, main = left_title, xlab = xlab, ylab = "Density")
    lines(dens1, col = cols[2], lwd = 2)
    legend("topright", legend = labels, col = cols, lwd = 2, bty = "n", cex = 0.88)

    lims <- range(c(qq0, qq1), finite = TRUE)
    plot(
      qq0,
      qq1,
      pch = 19,
      cex = 0.5,
      col = rgb(0.1, 0.1, 0.1, 0.45),
      xlab = "Residual quantiles (A = 0)",
      ylab = "Residual quantiles (A = 1)",
      main = "Residual Q-Q comparison",
      xlim = lims,
      ylim = lims
    )
    abline(0, 1, lty = 2, lwd = 2, col = "gray40")
    mtext(main_title, outer = TRUE, cex = 1.1, font = 2)
  }

  pdf(pdf_path, width = 10, height = 4.8)
  draw_one()
  dev.off()

  png(png_path, width = 1600, height = 768, res = 160)
  draw_one()
  dev.off()
}

actg <- prepare_actg175()
actg_df <- make_resid_df(actg$dat, actg$fit_formula)
panel_plot(
  df = actg_df,
  main_title = actg$title,
  pdf_path = "results/actg175_residual_diagnostics.pdf",
  png_path = "results/actg175_residual_diagnostics_preview.png",
  xlab = actg$xlab,
  labels = actg$labels,
  left_title = actg$left_title
)

nsw <- prepare_nsw()
nsw_df <- make_resid_df(nsw$dat, nsw$fit_formula)
panel_plot(
  df = nsw_df,
  main_title = nsw$title,
  pdf_path = "results/nsw_residual_diagnostics.pdf",
  png_path = "results/nsw_residual_diagnostics_preview.png",
  xlab = nsw$xlab,
  labels = nsw$labels,
  left_title = nsw$left_title
)
