library(data.table)
input_root <- Sys.getenv("REVISION_INPUT_ROOT", "results")
refresh <- as.data.frame(fread(file.path(input_root, "revision_refresh/raw_checked.csv")))
grid <- as.data.frame(fread(file.path(input_root, "revision_production/raw_checked.csv")))
solver <- as.data.frame(fread(file.path(input_root, "revision_refresh/solver_diagnostics.csv")))
grid_solver <- as.data.frame(fread(file.path(input_root, "revision_production/solver_diagnostics.csv")))
output <- "results/revision_report"
dir.create(output, showWarnings=FALSE)
stopifnot(length(unique(refresh$scenario))==7L,
          length(unique(paste(grid$n,grid$share,grid$design)))==21L,
          max(abs(solver$training_target_firststep_gap))<1e-8,
          max(abs(grid_solver$training_target_firststep_gap))<1e-8)

summarize <- function(raw, grouping) {
  key <- do.call(interaction,c(raw[grouping],list(drop=TRUE)))
  do.call(rbind,lapply(split(raw,key),function(z) {
    finite <- is.finite(z$estimate)&is.finite(z$se)&z$se>0&
      is.finite(z$ci_lower)&is.finite(z$ci_upper)
    zz <- z[finite,]; errors <- zz$estimate-zz$true_ate
    covers <- finite & z$ci_lower<=z$true_ate & z$true_ate<=z$ci_upper
    valid <- finite & z$converged
    coverage <- sum(covers,na.rm=TRUE)/1000
    wilson_center <- (coverage+1.96^2/2000)/(1+1.96^2/1000)
    wilson_half <- 1.96*sqrt(coverage*(1-coverage)/1000+1.96^2/(4*1000^2))/
      (1+1.96^2/1000)
    cbind(z[1,grouping,drop=FALSE],data.frame(
      attempted=1000L,returned=nrow(z),finite=sum(finite),
      bias=mean(errors),esd=sd(zz$estimate),rmse=sqrt(mean(errors^2)),
      coverage=coverage,width=mean(zz$ci_upper-zz$ci_lower),
      convergence=sum(valid)/1000,coverage_mcse=sqrt(coverage*(1-coverage)/1000),
      coverage_mc95_lower=wilson_center-wilson_half,
      coverage_mc95_upper=wilson_center+wilson_half,
      bias_mcse=sd(zz$estimate)/sqrt(nrow(zz)),
      coverage_and_convergence=sum(covers&valid,na.rm=TRUE)/1000,
      coverage_conditional=if(any(valid)) mean(covers[valid]) else NA_real_,
      bias_conditional=if(any(valid)) mean(z$estimate[valid]-z$true_ate[valid]) else NA_real_,
      rmse_conditional=if(any(valid)) sqrt(mean((z$estimate[valid]-z$true_ate[valid])^2)) else NA_real_))
  }))
}
summary <- summarize(refresh,c("scenario","estimator"))
grid_summary <- summarize(grid,c("n","share","design","estimator"))
write.csv(summary,file.path(output,"main_summary.csv"),row.names=FALSE)
write.csv(grid_summary,file.path(output,"grid_summary.csv"),row.names=FALSE)
calibration<-do.call(rbind,lapply(split(refresh,interaction(refresh$scenario,refresh$estimator,
                                                          drop=TRUE)),function(z) {
  data.frame(scenario=z$scenario[1],estimator=z$estimator[1],
    mean_se=mean(z$se),esd=sd(z$estimate),mean_se_esd_ratio=mean(z$se)/sd(z$estimate),
    split_variance_fraction=mean(z$split_sd^2)/mean(z$se^2),
    p95_abs_studentized=quantile(abs((z$estimate-z$true_ate)/z$se),.95))
}))
write.csv(calibration,file.path(output,"interval_calibration.csv"),row.names=FALSE)
order <- c("Arm plug-in","Arm targeted-score","Arm one-step","Pooled plug-in",
  "Pooled targeted-score","OLS-HC3","AIPW","Entropy balancing","DoubleML-IRM",
  "HAL-DR","MA-DR","BART","Forest-based TMLE")
iterative <- c("Arm plug-in","Arm targeted-score","Pooled plug-in","Pooled targeted-score")
scenario_labels <- c(common_heavy_weak="Common heavy-tailed error",
  common_skew_weak="Common skewed-mixture error",scale_strong="Scale / strong overlap",
  scale_weak="Scale / weak positivity",shape_strong="Shape / strong overlap",
  shape_weak="Shape / weak positivity",within_shape_weak="Within-arm shape violation")
table_start <- function(caption,label,headers,alignment,width="\\textwidth",fixed_font=FALSE) c(
  "\\begin{table}[!htbp]","\\centering\\small",paste0("\\caption{",caption,"}"),
  paste0("\\label{",label,"}"),
  if(fixed_font) paste0("\\begin{tabular*}{",width,"}{@{\\extracolsep{\\fill}}",alignment,"@{}}")
  else c(paste0("\\resizebox{",width,"}{!}{%"),paste0("\\begin{tabular}{",alignment,"}")),
  "\\toprule",paste0(headers," \\\\"),"\\midrule")
table_end <- function(note,fixed_font=FALSE) c(
  if(fixed_font) "\\bottomrule\\end{tabular*}" else "\\bottomrule\\end{tabular}}",
  "\\par\\medskip\\footnotesize",note,"\\end{table}")
fmt <- function(x,digits=3) ifelse(is.finite(x),formatC(x,format="f",digits=digits),"--")
bold <- function(value,best) ifelse(best,paste0("\\textbf{",value,"}"),value)
common_note <- paste("Each scenario uses $n=500$ and 1000 datasets; structured procedures",
  "share five repeated five-fold partitions. Conv.: percentage of datasets whose 25 iterative",
  "training fits all meet $10^{-6}$; a dash denotes nonapplicability of this root criterion, not convergence failure.",
  "The final solver adds centered continuation only to unresolved full-score plug-in fits.",
  "Finite failed outputs remain in every performance metric; see Table~S11 for failure-aware",
  "sensitivities. Bias MCSE is ESD/$\\sqrt{1000}$; coverage MCSE is at most $0.016$.",
  "OLS-HC3 includes population-ATE uncertainty. Enlarged external computational budgets are",
  "documented in Supplementary Section 2. Boldface identifies the best displayed metric,",
  "not overall inferential superiority.")
write_main <- function(scenarios,path,caption,label) {
  fixed_font <- label %in% c("tab:common_error_efficiency","tab:treatment_specific_shape")
  lines <- table_start(caption,label,
    "Estimator & Bias & ESD & RMSE & Cover. & Width & Conv. (\\%)","lrrrrrr",fixed_font=fixed_font)
  for (scenario in scenarios) {
    z <- summary[summary$scenario==scenario,]
    z <- z[match(order,z$estimator),]
    stopifnot(nrow(z)==13L,all(z$returned==1000L))
    lines <- c(lines,paste0("\\multicolumn{7}{l}{\\textit{",scenario_labels[[scenario]],"}} \\\\"))
    score <- list(abs(z$bias),z$esd,z$rmse,abs(z$coverage-.95),z$width)
    for(i in seq_len(nrow(z))) {
      values <- vapply(seq_along(score),function(j) {
        name <- c("bias","esd","rmse","coverage","width")[j]
        bold(fmt(z[[name]][i]),round(score[[j]][i],3)==min(round(score[[j]],3)))
      },character(1))
      convergence <- if(z$estimator[i]%in%iterative) fmt(100*z$convergence[i],1) else "--"
      lines<-c(lines,paste0(paste(c(z$estimator[i],values,convergence),collapse=" & ")," \\\\"))
    }
    lines<-c(lines,"\\midrule")
  }
  writeLines(c(lines[-length(lines)],table_end(common_note,fixed_font=fixed_font)),path)
}
write_main(c("common_heavy_weak","common_skew_weak"),"sim/common_error_efficiency_table.tex",
  "Common-error benchmark with audited structured solvers at $n=500$ over 1000 replications.",
  "tab:common_error_efficiency")
write_main(c("shape_strong","shape_weak"),"sim/treatment_specific_shape_overlap_table.tex",
  "Treatment-specific error-shape benchmark with audited structured solvers at $n=500$ over 1000 replications.",
  "tab:treatment_specific_shape")
write_main(c("scale_strong","scale_weak"),"sim/treatment_specific_scale_overlap_table.tex",
  "Treatment-specific scale sensitivity at $n=500$ over 1000 replications.",
  "tab:treatment_specific_scale")
write_main("within_shape_weak","sim/within_arm_shape_violation_table.tex",
  "Within-arm error-shape violation at $n=500$ over 1000 replications.",
  "tab:within_arm_shape_violation")

grid_order <- c("Arm plug-in","Arm targeted-score","Arm one-step","Pooled plug-in",
                "Pooled targeted-score","OLS-HC3","AIPW")
for (design in c("Common heavy tail","Arm shape")) {
  lines<-table_start(paste(design,"extension: RMSE (top) and coverage (bottom), with 1000 replications in each cell."),
    if(design=="Common heavy tail") "tab:revision_grid_common" else "tab:revision_grid_shape",
    "$n$ & $p$ & Arm PL & Arm TS & Arm OS & Pool PL & Pool TS & OLS & AIPW","rrrrrrrrr")
  for(n in c(250,500,1000)) for(p in c(.2,.4,.75)) {
    z<-grid_summary[grid_summary$n==n & grid_summary$share==p & grid_summary$design==design,]
    z<-z[match(grid_order,z$estimator),]
    stopifnot(nrow(z)==7L,all(z$returned==1000L))
    cells<-sprintf("\\shortstack{%.3f\\\\%.3f}",z$rmse,z$coverage)
    lines<-c(lines,paste0(paste(c(n,sprintf("%.2f",p),cells),collapse=" & ")," \\\\"))
  }
  note<-paste("PL: plug-in; TS: targeted score; OS: ordinary one-step.",
    "Treatment uses the weak-positivity slopes with an intercept calibrated to the displayed",
    "population treatment share and bounds $[0.08,0.92]$.",
    "The same folds and five repetitions are used for the structured procedures and AIPW.",
    "Returned finite fits are not silently filtered for convergence; read these values together",
    "with Table~S9. Coverage MCSE is at most $0.016$.")
  writeLines(c(lines,table_end(note)),file.path(output,
    if(design=="Common heavy tail") "grid_common_table.tex" else "grid_shape_table.tex"))
}

lines<-table_start("Randomized constant-shift benchmark at $n=500$: 1000 replications at each treatment share.",
  "tab:revision_rct","$p$ & Estimator & Bias & ESD & RMSE & Cover. & Width & Conv. (\\%)","rlrrrrrr")
for(p in c(.2,.4,.75)) {
  z<-grid_summary[grid_summary$design=="RCT shift" & grid_summary$share==p,]
  z<-z[match(c(grid_order,"Athey EIF"),z$estimator),]
  for(i in seq_len(nrow(z))) lines<-c(lines,sprintf(
    "%.2f & %s & %.3f & %.3f & %.3f & %.3f & %.3f & %s \\\\",p,z$estimator[i],
    z$bias[i],z$esd[i],z$rmse[i],z$coverage[i],z$width[i],
    if(z$estimator[i]%in%iterative)fmt(100*z$convergence[i],1) else "--"))
  lines<-c(lines,"\\midrule")
}
writeLines(c(lines[-length(lines)],table_end(paste("The true ATE and constant shift are $0.75$.",
  "The prognostic mean is linear in the four covariates and the common error is standardized $t_3$.",
  "Athey EIF uses the official parTreat implementation on marginal outcomes, with the larger arm",
  "as the density reference and treatment orientation restored. It does not receive covariates;",
  "precision differences therefore include covariate adjustment, not just error-score algorithms.",
  "Finite failed solves are retained and their convergence rate is shown."))),
  file.path(output,"rct_table.tex"))

solver_summary <- function(raw_solver,groups) {
  z<-raw_solver[raw_solver$method!="one_step",]
  extra <- if ("stabilized_iterations" %in% names(z)) z$stabilized_iterations else 0
  z$total_updates <- z$iterations + z$fallback_iterations + extra
  z$any_rescue <- z$fallback
  if ("stabilized_attempted" %in% names(z)) {
    z$any_rescue <- z$any_rescue | z$stabilized_attempted
  }
  key<-do.call(interaction,c(z[groups],list(drop=TRUE)))
  do.call(rbind,lapply(split(z,key),function(d) {
    cbind(d[1,groups,drop=FALSE],data.frame(
      fold_convergence=mean(d$converged),fallback=mean(d$any_rescue),
      median_updates=median(d$total_updates),
      p95_updates=quantile(d$total_updates,.95),
      fraction_clipped=mean(d$clipped_steps>0),
      median_condition=median(d$information_condition),maximum_condition=max(d$information_condition),
      maximum_residual=max(d$score_residual),
      median_epsilon=if(all(is.na(d$epsilon)))NA_real_ else median(d$epsilon),
      p95_abs_epsilon=if(all(is.na(d$epsilon)))NA_real_ else quantile(abs(d$epsilon),.95)))
  }))
}
audit<-solver_summary(solver,c("scenario","estimator"))
grid_audit<-solver_summary(grid_solver,c("n","share","design","estimator"))
write.csv(audit,file.path(output,"main_solver_summary.csv"),row.names=FALSE)
write.csv(grid_audit,file.path(output,"grid_solver_summary.csv"),row.names=FALSE)
arm_sizes<-unique(grid[c("n","share","design","replication","n_control","n_treated")])
arm_summary<-do.call(rbind,lapply(split(arm_sizes,interaction(arm_sizes$n,arm_sizes$share,
                                                          arm_sizes$design,drop=TRUE)),function(z) {
  data.frame(n=z$n[1],share=z$share[1],design=z$design[1],
    mean_control=mean(z$n_control),mean_treated=mean(z$n_treated),
    minimum_control=min(z$n_control),minimum_treated=min(z$n_treated),
    p01_control=quantile(z$n_control,.01),p99_control=quantile(z$n_control,.99),
    p01_treated=quantile(z$n_treated,.01),p99_treated=quantile(z$n_treated,.99))
}))
write.csv(arm_summary,file.path(output,"realized_arm_sizes.csv"),row.names=FALSE)
lines<-table_start("Expanded-grid convergence audit: complete-dataset convergence (top) and rescue-use percentage (bottom).",
  "tab:revision_grid_convergence","Design & $n$ & $p$ & Mean $n_0/n_1$ & Arm PL & Arm TS & Pool PL & Pool TS","lrrrrrrr")
for(design in c("Common heavy tail","Arm shape","RCT shift")) {
  ns<-if(design=="RCT shift")500 else c(250,500,1000)
  for(n in ns)for(p in c(.2,.4,.75)) {
    a<-grid_audit[grid_audit$design==design & grid_audit$n==n & grid_audit$share==p,]
    z<-grid_summary[grid_summary$design==design & grid_summary$n==n & grid_summary$share==p,]
    a<-a[match(iterative,a$estimator),];z<-z[match(iterative,z$estimator),]
    cells<-sprintf("\\shortstack{%.1f\\\\%.1f}",100*z$convergence,100*a$fallback)
    sizes<-arm_summary[arm_summary$design==design & arm_summary$n==n & arm_summary$share==p,]
    lines<-c(lines,paste0(paste(c(design,n,sprintf("%.2f",p),
      sprintf("%.1f/%.1f",sizes$mean_control,sizes$mean_treated),cells),collapse=" & ")," \\\\"))
  }
  lines<-c(lines,"\\midrule")
}
writeLines(c(lines[-length(lines)],table_end(paste("A complete-dataset convergence event requires",
  "all 25 training fits for that estimator to meet the original score tolerance $10^{-6}$.",
  "Rescue includes numerical-Jacobian Newton solving and, for unresolved plug-in fits, centered continuation.",
  "Fold-level convergence, residual maxima, update distributions and per-method conditional",
  "performance are supplied in the machine-readable audit; a finite estimate alone is not convergence."))),
  file.path(output,"grid_convergence_table.tex"))

paired <- list();lines<-table_start("Targeting diagnostics in the seven original simulation scenarios after solver auditing.",
  "tab:revision_targeting","Scenario & Score & Med. $\\hat\\epsilon$ & Med. updates & P95 updates & Mean $\\Delta_{\\rm PL}$ & P95 $|\\Delta_{\\rm PL}|$ & Mean $\\Delta_{\\rm OS}$","llrrrrrr")
for(scenario in names(scenario_labels))for(prefix in c("Arm","Pooled")) {
  name<-paste(prefix,"targeted-score");base<-paste(prefix,"plug-in")
  z<-refresh[refresh$scenario==scenario & refresh$estimator==name,]
  b<-refresh[refresh$scenario==scenario & refresh$estimator==base,]
  b<-b[match(z$replication,b$replication),]
  os<-refresh[refresh$scenario==scenario & refresh$estimator=="Arm one-step",]
  os<-os[match(z$replication,os$replication),]
  d<-audit[audit$scenario==scenario & audit$estimator==name,]
  diff<-z$estimate-b$estimate
  os_diff<-if(prefix=="Arm")mean(z$estimate-os$estimate) else NA_real_
  paired[[length(paired)+1L]]<-data.frame(scenario=scenario,estimator=name,
    mean_difference_plugin=mean(diff),sd_difference_plugin=sd(diff),
    p95_abs_difference_plugin=quantile(abs(diff),.95),mean_difference_one_step=os_diff)
  lines<-c(lines,sprintf("%s & %s & %.3f & %.0f & %.0f & %.3f & %.3f & %s \\\\",
    scenario_labels[[scenario]],prefix,d$median_epsilon,d$median_updates,d$p95_updates,
    mean(diff),quantile(abs(diff),.95),fmt(os_diff)))
}
write.csv(do.call(rbind,paired),file.path(output,"paired_targeting_summary.csv"),row.names=FALSE)
writeLines(c(lines,table_end(paste("$\\Delta_{\\rm PL}$ is targeted-score minus plug-in ATE on the same dataset;",
  "$\\Delta_{\\rm OS}$ compares the arm targeted-score and ordinary one-step ATE.",
  "The numerical update coefficient uses the fitted-value RMS normalization in equation (12).",
  "Update summaries include initial scoring and rescue iterations. Failed finite outputs remain included.",
  "The first unrestricted scalar step matches the vector one-step training contrast to the reported numerical precision;",
  "later profiled iterations need not give identical ATEs."))),file.path(output,"targeting_table.tex"))

# An apples-to-apples conditional sensitivity uses the same complete datasets for every method.
complete <- do.call(rbind,lapply(split(refresh,refresh$scenario),function(z) {
  failed <- unique(z$replication[z$estimator%in%iterative & !z$converged])
  z<-z[!z$replication%in%failed,]
  if(!nrow(z))return(NULL)
  do.call(rbind,lapply(split(z,z$estimator),function(d) {
    data.frame(scenario=d$scenario[1],estimator=d$estimator[1],complete_datasets=nrow(d),
      bias=mean(d$estimate-d$true_ate),rmse=sqrt(mean((d$estimate-d$true_ate)^2)),
      coverage=mean(d$ci_lower<=d$true_ate & d$true_ate<=d$ci_upper))
  }))
}))
write.csv(complete,file.path(output,"common_complete_case_sensitivity.csv"),row.names=FALSE)
lines<-table_start("Failure-aware interval audit for the seven original scenarios.",
  "tab:revision_failure_aware","Scenario & Estimator & Conv. (\\%) & Cover. & Cover. and Conv. & Cover. given Conv.","llrrrr")
for(scenario in names(scenario_labels))for(estimator in iterative) {
  z<-summary[summary$scenario==scenario & summary$estimator==estimator,]
  lines<-c(lines,sprintf("%s & %s & %.1f & %.3f & %.3f & %.3f \\\\",
    scenario_labels[[scenario]],estimator,100*z$convergence,z$coverage,
    z$coverage_and_convergence,z$coverage_conditional))
}
writeLines(c(lines,table_end(paste("Cover. is empirical inclusion by every returned finite interval.",
  "Cover. and Conv. also requires every training fit in that dataset to meet the root criterion,",
  "so an unresolved fit is an unsuccessful computational analysis rather than silently excluded.",
  "The final column conditions on that estimator's numerical convergence and may select easier",
  "datasets. A common-complete-dataset sensitivity applies the same selection to all methods and",
  "is supplied in the audit CSV; neither conditional analysis replaces the unfiltered main comparison."))),
  file.path(output,"failure_aware_table.tex"))

lines<-table_start("Expanded-grid failure-aware sensitivity: joint convergence and interval inclusion (top), conditional RMSE (bottom).",
  "tab:revision_grid_failure_aware",
  "Design & $n$ & $p$ & Arm PL & Arm TS & Pool PL & Pool TS","lrrrrrr","0.90\\textwidth")
for(design in c("Common heavy tail","Arm shape","RCT shift")) {
  ns<-if(design=="RCT shift")500 else c(250,500,1000)
  for(n in ns)for(p in c(.2,.4,.75)) {
    z<-grid_summary[grid_summary$design==design & grid_summary$n==n & grid_summary$share==p,]
    z<-z[match(iterative,z$estimator),]
    cells<-sprintf("\\shortstack{%.3f\\\\%.3f}",
      z$coverage_and_convergence,z$rmse_conditional)
    lines<-c(lines,paste0(paste(c(design,n,sprintf("%.2f",p),cells),collapse=" & ")," \\\\"))
  }
  lines<-c(lines,"\\midrule")
}
writeLines(c(lines[-length(lines)],table_end(paste(
  "The upper number counts an analysis as successful only if all 25 training fits converge",
  "and the returned interval includes the true ATE, divided by 1000 attempted datasets.",
  "It is a joint computational/inferential outcome, not coverage conditional on successful fitting.",
  "The lower number is RMSE among that estimator's complete datasets; selections differ by",
  "estimator and may favor easier datasets. It must not replace the unfiltered comparison.",
  "Raw-output RMSE and coverage are in Tables S6--S8; convergence percentages are in Table S9."))),
  file.path(output,"grid_failure_aware_table.tex"))

source("code/make_simulation_summary_figure.R", local=new.env(parent=environment()))
capture.output({
  cat("FINAL MONTE CARLO AUDIT\n")
  print(summary);print(grid_summary);print(audit);print(grid_audit)
  cat("First-step training contrast maximum gaps:\n")
  print(c(main=max(abs(solver$training_target_firststep_gap)),
          expanded=max(abs(grid_solver$training_target_firststep_gap))))
},file=Sys.getenv("REVISION_AUDIT_FILE","review/numerical_20261120/monte_carlo_audit.txt"))
cat("Main and supplementary Monte Carlo tables and diagnostics regenerated.\n")
