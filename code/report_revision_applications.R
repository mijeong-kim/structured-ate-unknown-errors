output <- "results/revision_applications_final"
estimates <- read.csv(file.path(output,"estimates.csv"))
diagnostics <- read.csv(file.path(output,"diagnostics.csv"))
full <- read.csv(file.path(output,"fullsample.csv"))
stopifnot(all(is.finite(as.matrix(estimates[c("estimate","se","ci_lower","ci_upper")]))))
stopifnot(max(abs(diagnostics$training_target_firststep_gap)) < 1e-8)
order <- c("Arm plug-in","Arm targeted-score","Arm one-step","Pooled plug-in",
           "Pooled targeted-score","AIPW","Entropy balancing","DoubleML-IRM",
           "HAL-DR","MA-DR","GAM-AIPW","NN-AIPW","BART","Forest-based TMLE","Athey EIF")
print_label <- function(x) ifelse(x=="Athey EIF","Athey EIF (shift)",
                                  sub(" targeted-score$", " TSE", x))
tex_scientific <- function(x) {
  if (!is.finite(x)) return("--")
  if (x == 0) return("$0$")
  exponent <- floor(log10(abs(x)))
  sprintf("$%.1f\\times10^{%d}$",x/10^exponent,exponent)
}
table_start <- function(caption,label,headers,alignment,fixed_font=FALSE) c(
  "\\begin{table}[!htbp]", "\\centering\\small",
  paste0("\\caption{",caption,"}"),paste0("\\label{",label,"}"),
  if(fixed_font) paste0("\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}",alignment,"@{}}")
  else c("\\resizebox{\\textwidth}{!}{%",paste0("\\begin{tabular}{",alignment,"}")),
  "\\toprule",paste0(headers," \\\\"),"\\midrule")
table_end <- function(note,fixed_font=FALSE) c(
  if(fixed_font) "\\bottomrule\\end{tabular*}" else "\\bottomrule\\end{tabular}}",
  "\\par\\medskip\\footnotesize",note,"\\end{table}")
for (application in c("ACTG175","ACTG175_log")) {
  z <- estimates[estimates$application==application,]
  z <- z[match(order,z$estimator),]
  dd <- diagnostics[diagnostics$application==application,]
  show_percent <- application == "ACTG175"
  convergence <- vapply(z$estimator,function(estimator) {
    d <- dd[dd$estimator==estimator,]
    if (!nrow(d) || all(d$method=="one_step")) "--" else if (show_percent) {
      sprintf("%.1f", 100 * mean(d$converged))
    } else {
      sprintf("%d/%d",sum(d$converged),nrow(d))
    }
  },character(1))
  caption <- switch(application,
    ACTG175="ACTG175 week-20 CD4 analysis ($n=2139$).",
    ACTG175_log="ACTG175 log-CD4 sensitivity analysis ($n=2139$).")
  label <- switch(application, ACTG175="tab:actg175_main",
                  ACTG175_log="tab:actg175_log_sensitivity")
  path <- switch(application, ACTG175="results/actg175_main_table.tex",
                 ACTG175_log="results/actg175_log_sensitivity_table.tex")
  lines <- table_start(caption,label,
    paste0("Estimator & ATE & S.E. & 95\\% CI & Width & Split s.d. & Conv.",
           if (show_percent) " (\\%)" else ""),"lrrrrrr",
    fixed_font=application=="ACTG175")
  for (i in seq_len(nrow(z))) {
    row <- z[i,]
    failed <- any(dd$estimator==row$estimator & !is.na(dd$converged) & !dd$converged)
    label <- paste0(print_label(row$estimator),if(failed) "$^{*}$" else "")
    lines <- c(lines,sprintf("%s & %.3f & %.3f & $(%.3f,%.3f)$ & %.3f & %.3f & %s \\\\",
      label,row$estimate,row$se,row$ci_lower,row$ci_upper,row$ci_upper-row$ci_lower,
      row$split_sd,convergence[i]))
  }
  conv_note <- if (show_percent) {
    "Conv.: percentage of training fits meeting the $10^{-10}$ score tolerance."
  } else {
    "Conv.: fits meeting the $10^{-10}$ score tolerance out of 50 (10 repetitions of five-fold cross-fitting)."
  }
  note <- paste(conv_note, "A dash means not applicable. Split s.d.: standard deviation across splits or runs, not the sampling standard error. Athey EIF assumes a constant marginal shift.")
  if (any(!is.na(dd$converged) & !dd$converged & dd$estimator %in% z$estimator)) {
    note <- paste(note, "$^{*}$At least one fit missed the tolerance; all returned estimates are included.")
  }
  writeLines(c(lines,table_end(note,fixed_font=application=="ACTG175")),path)
  if (application!="ACTG175_log") {
    pdf("results/actg175_ci_forest.pdf",
        width=8.5,height=7.8)
    par(mar=c(4.5,12,2,1),mgp=c(2.7,0.8,0))
    ypos <- rev(seq_len(nrow(z)))
    xlim <- range(z$ci_lower,z$ci_upper)
    plot(z$estimate,ypos,xlim=xlim,ylim=c(0.4,nrow(z)+0.6),yaxt="n",ylab="",
      xlab="ATE (CD4 cells)",
      pch=19,col=ifelse(grepl("Arm ",z$estimator),"#176C72","#4B4C50"),cex=0.9)
    abline(v=0,col="grey75",lty=2)
    segments(z$ci_lower,ypos,z$ci_upper,ypos,col="#4B4C50",lwd=1.5)
    plot_labels <- vapply(z$estimator,function(estimator) {
      failed <- any(dd$estimator==estimator & !is.na(dd$converged) & !dd$converged)
      paste0(print_label(estimator),if(failed) " *" else "")
    },character(1))
    axis(2,at=ypos,labels=plot_labels,las=1,tick=FALSE,cex.axis=.83)
    box(bty="l"); dev.off()
  }
}

z <- estimates[estimates$application=="ACTG175" & estimates$estimator %in%
                 c("Arm plug-in","Arm targeted-score"),]
lines <- table_start("ACTG175: repeated cross-fitting versus stabilized full-sample fitting.",
  "tab:actg175_implementation_sensitivity","Estimator & Implementation & ATE & S.E. & Conv.","llrrr")
for (method in c("plugin","targeted")) {
  name <- if(method=="plugin") "Arm plug-in" else "Arm targeted-score"
  row <- z[z$estimator==name,]
  reference <- full[full$application=="ACTG175" & !full$pooled & full$method==method,]
  lines <- c(lines,sprintf("%s & Repeated cross-fitted & %.3f & %.3f & 50/50 \\\\",
    print_label(name),row$estimate,row$se),sprintf("%s & Full sample & %.3f & %.3f & %d/1 \\\\",
    print_label(name),reference$estimate,reference$se,as.integer(reference$converged)))
}
writeLines(c(lines,table_end("Conv.: fits meeting the score tolerance. Cross-fitted standard errors include variation across 10 five-fold splits (50 fits); full-sample estimates use one fit.")),
  "results/actg175_implementation_sensitivity_table.tex")

audit <- do.call(rbind,lapply(split(diagnostics,list(diagnostics$application,
                                                    diagnostics$estimator),drop=TRUE),function(z) {
  data.frame(application=z$application[1],estimator=z$estimator[1],method=z$method[1],
    folds=nrow(z),converged=sum(z$converged,na.rm=TRUE),
    converged_1e8=sum(z$score_residual<=1e-8),fallback_pct=100*mean(z$fallback),
    median_updates=median(z$iterations+z$fallback_iterations),
    max_residual=max(z$score_residual),
    median_epsilon=if(all(is.na(z$epsilon))) NA_real_ else median(z$epsilon),
    p95_abs_epsilon=if(all(is.na(z$epsilon))) NA_real_ else quantile(abs(z$epsilon),.95))
}))
write.csv(audit,file.path(output,"convergence_summary.csv"),row.names=FALSE)
message("ACTG175 tables and intervals generated. The combined audit is generated with birthweight.")
