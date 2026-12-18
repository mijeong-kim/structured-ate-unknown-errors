# Render only a complete, checked four-level run. Keep all 13 estimators and metrics.
render_s2 <- function(path="sim/within_arm_shape_violation_table.tex") {
  x <- read.csv("results/s2_gradient/summary.csv")
  stopifnot(nrow(x)==52L,all(x$replications==1000L),!anyDuplicated(x[c("level","estimator")]),
            all(is.finite(as.matrix(x[c("bias","esd","rmse","coverage","width")]))))
  levels <- c("none","mild","moderate","severe")
  estimators <- x$estimator[x$level=="none"]
  stopifnot(length(estimators)==13L,all(table(x$estimator)==4L))
  row <- function(v) paste0(paste(v,collapse=" & ")," \\\\")
  panel <- function(heading,columns,metrics) {
    header <- c("\\textit{None} ($0$)","\\textit{Mild} ($1/3$)",
                "\\textit{Moderate} ($2/3$)","\\textit{Severe} ($1$)")
    body <- vapply(estimators,function(name) {
      z <- x[x$estimator==name,]
      z <- z[match(levels,z$level),]
      stopifnot(identical(z$level,levels))
      values <- vapply(metrics,function(metric) {
        v <- z[[metric]]
        if (metric=="convergence") return(ifelse(is.na(v),"--",sprintf("%.1f",100*v)))
        sprintf("%.3f",ifelse(abs(v)<.0005,0,v))
      },character(4))
      row(c(sub(" targeted-score$"," TSE",name),as.vector(t(values))))
    },character(1))
    c(row(c(paste0("\\textit{",heading,"}"),paste0("\\multicolumn{3}{c}{",header,"}"))),
      "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}\\cmidrule(lr){11-13}",
      row(c("Estimator",rep(columns,4))),"\\midrule",body)
  }
  note <- "Parentheses give the probability of a skewed-mixture error when $W_1>0$. Cov.: coverage of nominal $95\\%$ intervals; Width: mean interval width. Conv.: percentage of datasets with all 25 training fits meeting $10^{-6}$. A dash means not applicable."
  lines <- c("\\begin{table}[!htbp]","\\centering\\small","\\setlength{\\tabcolsep}{3pt}",
    "\\caption{Within-arm error-shape sensitivity ($n=500$, 1000 replications per level).}",
    "\\label{tab:within_arm_shape_violation}",
    "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}l*{4}{r@{\\hspace{3pt}}r@{\\hspace{3pt}}r}@{}}",
    "\\toprule",panel("A. Point estimates",c("Bias","ESD","RMSE"),c("bias","esd","rmse")),
    "\\midrule",panel("B. Intervals",c("Cov.","Width","Conv."),c("coverage","width","convergence")),
    "\\bottomrule\\end{tabular*}","\\par\\medskip\\footnotesize",note,"\\end{table}")
  writeLines(lines,path)
}
if (sys.nframe()==0L) render_s2()
