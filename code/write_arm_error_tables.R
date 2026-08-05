args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L) {
  stop("Usage: Rscript write_arm_error_tables.R input.csv output.tex scenario1 scenario2 [label]")
}

input <- args[1L]
output <- args[2L]
scenario_left <- args[3L]
scenario_right <- args[4L]
label <- if (length(args) >= 5L) args[5L] else "tab:treatment_specific_error"
df <- read.csv(input, stringsAsFactors = FALSE)

method_col <- if ("estimator" %in% names(df)) "estimator" else "method"
coverage_col <- if ("cover" %in% names(df)) "cover" else "coverage"

method_order <- c(
  "Arm-specific-error TMLE", "Arm-specific TMLE",
  "Arm-specific-error plug-in", "Arm-specific plug-in",
  "Pooled common-error TMLE", "Common-error TMLE",
  "Pooled common-error plug-in (Kim)", "Common-error plug-in",
  "Gaussian OLS", "AIPW", "Entropy balancing", "DoubleML-IRM",
  "HAL-DR", "MA-DR", "GAM-AIPW", "NN-AIPW", "BART", "Forest-based TMLE"
)
methods <- unique(df[[method_col]])
methods <- c(intersect(method_order, methods), setdiff(methods, method_order))

scenario_name <- function(x) {
  switch(
    x,
    scale_violation = "Arm-specific scale",
    arm_scale = "Arm-specific scale",
    scale_strong = "Strong overlap",
    scale_weak = "Weak positivity",
    shape_violation = "Arm-specific shape",
    arm_shape = "Arm-specific shape",
    shape_strong = "Strong overlap",
    shape_weak = "Weak positivity",
    common = "Common error",
    covariate_scale = "Within-arm covariate scale",
    covariate_shape = "Within-arm covariate shape",
    x
  )
}

get_row <- function(method, scenario) {
  hit <- df[df[[method_col]] == method & df$scenario == scenario, , drop = FALSE]
  if (nrow(hit) == 0L) {
    return(rep(NA_real_, 5L))
  }
  c(hit$bias[1L], hit$esd[1L], hit$rmse[1L], hit[[coverage_col]][1L], hit$width[1L])
}

best_mask <- function(x, score = identity) {
  s <- score(x)
  ok <- is.finite(s)
  out <- rep(FALSE, length(x))
  if (any(ok)) {
    out[ok] <- s[ok] == min(s[ok], na.rm = TRUE)
  }
  out
}

scenario_flags <- function(scenario) {
  block <- df[df$scenario == scenario, , drop = FALSE]
  block <- block[match(methods, block[[method_col]]), , drop = FALSE]
  data.frame(
    method = methods,
    bias = best_mask(block$bias, abs),
    esd = best_mask(block$esd),
    rmse = best_mask(block$rmse),
    coverage = best_mask(block[[coverage_col]], function(x) abs(x - 0.95)),
    width = best_mask(block$width),
    stringsAsFactors = FALSE
  )
}

get_flags <- function(method, scenario, flags) {
  hit <- flags[flags$method == method, , drop = FALSE]
  if (nrow(hit) == 0L) {
    return(rep(FALSE, 5L))
  }
  as.logical(hit[1L, c("bias", "esd", "rmse", "coverage", "width")])
}

fmt <- function(x, bold = FALSE) {
  out <- ifelse(is.finite(x), formatC(x, format = "f", digits = 3), "--")
  ifelse(bold & is.finite(x), paste0("\\textbf{", out, "}"), out)
}
display_name <- function(x) {
  x <- sub("^Arm-specific TMLE$", "Arm-specific-error TMLE", x)
  x <- sub("^Arm-specific plug-in$", "Arm-specific-error plug-in", x)
  x <- sub("^Common-error TMLE$", "Pooled common-error TMLE", x)
  x <- sub("^Common-error plug-in$", "Pooled common-error plug-in", x)
  x
}

caption <- if (label == "tab:treatment_specific_scale") {
  "Treatment-specific scale simulation at $n=500$ over 1000 Monte Carlo replications under strong overlap and weak positivity."
} else if (label == "tab:treatment_specific_shape") {
  "Treatment-specific shape simulation at $n=500$ over 1000 Monte Carlo replications under strong overlap and weak positivity."
} else if (label == "tab:treatment_specific_error") {
  "Treatment-specific error simulation at $n=500$ over 1000 Monte Carlo replications under weaker overlap."
} else {
  "Pooling-efficiency and within-arm error-shape sensitivity at $n=500$ over 1000 Monte Carlo replications."
}

lines <- c(
  "\\begin{table}[H]",
  "\\centering",
  paste0("\\caption{", caption, "}"),
  paste0("\\label{", label, "}"),
  "\\scriptsize",
  "\\resizebox{\\textwidth}{!}{%",
  "\\begin{tabular}{lccccc@{\\hspace{6pt}}ccccc}",
  "\\toprule",
  paste0("& \\multicolumn{5}{c}{", scenario_name(scenario_left), "} & \\multicolumn{5}{c}{", scenario_name(scenario_right), "} \\\\"),
  "\\cmidrule(lr){2-6} \\cmidrule(lr){7-11}",
  "Estimator & Bias & ESD & RMSE & Cover. & Width & Bias & ESD & RMSE & Cover. & Width \\\\",
  "\\midrule"
)

left_flags <- scenario_flags(scenario_left)
right_flags <- scenario_flags(scenario_right)

for (method in methods) {
  left <- fmt(get_row(method, scenario_left), get_flags(method, scenario_left, left_flags))
  right <- fmt(get_row(method, scenario_right), get_flags(method, scenario_right, right_flags))
  lines <- c(lines, paste(c(display_name(method), left, right), collapse = " & "))
  lines[length(lines)] <- paste0(lines[length(lines)], " \\\\")
}

lines <- c(
  lines,
  "\\bottomrule",
  "\\end{tabular}%",
  "}",
  "\\par\\medskip",
  "\\footnotesize ESD, empirical standard deviation; Cover., empirical coverage of nominal 95\\% intervals; Width, average interval width. Boldface marks the smallest absolute bias, ESD, RMSE, and interval width, and coverage closest to 0.95 within each scenario. These are column-wise descriptors rather than an overall ranking. Arm-specific estimators use separate density scores; pooled estimators impose a common error law.",
  "\\end{table}"
)

dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
writeLines(lines, output)
