library(data.table)
source("code/final_arm_results.R")
input_root <- Sys.getenv("REVISION_INPUT_ROOT", "results/stabilized_all_20261123")
load_final <- function(folder,family) {
  if ("--archive" %in% commandArgs(TRUE)) {
    prefix <- file.path("results/replications",family)
    return(list(raw=as.data.frame(fread(paste0(prefix,".csv"))),
                diagnostics=readRDS(paste0(prefix,"_folds.rds"))))
  }
  read_file <- function(name) as.data.frame(fread(file.path(input_root,folder,name)))
  final_arm_results(read_file("raw_checked.csv"),read_file("solver_diagnostics.csv"),family)
}
historical <- load_final("revision_refresh","historical")
expanded <- load_final("revision_production","expanded")
refresh <- historical$raw
grid <- expanded$raw
solver <- historical$diagnostics
grid_solver <- expanded$diagnostics
rm(historical,expanded)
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
print_label <- function(x) sub(" targeted-score$", " TSE", x)
fmt <- function(x,digits=3) ifelse(is.finite(x),formatC(x,format="f",digits=digits),"--")
bold <- function(value,best) ifelse(best,paste0("\\textbf{",value,"}"),value)
common_note <- "Conv.: percentage of datasets with all 25 training fits meeting $10^{-6}$. A dash means not applicable."
write_main <- function(scenarios,path,caption,label,highlight_best=TRUE) {
  fixed_font <- label %in% c("tab:common_error_efficiency","tab:treatment_specific_shape")
  note <- if (fixed_font) {
    "Conv.: percentage of datasets in which every training fit met the $10^{-6}$ score tolerance. A dash means not applicable."
  } else common_note
  if (highlight_best) {
    note <- paste(note, "Within each scenario, boldface marks the lowest absolute bias, the lowest RMSE and coverage closest to $95\\%$.")
  }
  lines <- table_start(caption,label,
    "Estimator & Bias & ESD & RMSE & Cover. & Width & Conv. (\\%)","lrrrrrr",fixed_font=fixed_font)
  for (scenario in scenarios) {
    z <- summary[summary$scenario==scenario,]
    z <- z[match(order,z$estimator),]
    stopifnot(nrow(z)==13L,all(z$returned==1000L))
    lines <- c(lines,paste0("\\multicolumn{7}{l}{\\textit{",scenario_labels[[scenario]],"}} \\\\"))
    score <- list(bias=abs(z$bias), rmse=z$rmse, coverage=abs(z$coverage-.95))
    metrics <- c("bias","esd","rmse","coverage","width")
    for(i in seq_len(nrow(z))) {
      values <- vapply(metrics,function(name) {
        best <- highlight_best && name %in% names(score) &&
          round(score[[name]][i],3) == min(round(score[[name]],3))
        bold(fmt(z[[name]][i]),best)
      },character(1))
      convergence <- if(z$estimator[i]%in%iterative) fmt(100*z$convergence[i],1) else "--"
      lines<-c(lines,paste0(paste(c(print_label(z$estimator[i]),values,convergence),collapse=" & ")," \\\\"))
    }
    lines<-c(lines,"\\midrule")
  }
  writeLines(c(lines[-length(lines)],table_end(note,fixed_font=fixed_font)),path)
}
write_main(c("common_heavy_weak","common_skew_weak"),"sim/common_error_efficiency_table.tex",
  "Common-error benchmark at $n=500$ over 1000 replications.",
  "tab:common_error_efficiency")
write_main(c("shape_strong","shape_weak"),"sim/treatment_specific_shape_overlap_table.tex",
  "Treatment-specific error-shape benchmark at $n=500$ over 1000 replications.",
  "tab:treatment_specific_shape")
write_main(c("scale_strong","scale_weak"),"sim/treatment_specific_scale_overlap_table.tex",
  "Treatment-specific scale sensitivity at $n=500$ over 1000 replications.",
  "tab:treatment_specific_scale",highlight_best=FALSE)
# The original within_shape_weak cell is now just the severe endpoint of S2.
if (file.exists("results/s2_gradient/summary.csv")) {
  source("code/render_s2_gradient.R")
  render_s2()
} else message("S2 unchanged: run the four-level sensitivity study separately.")

grid_order <- c("Arm plug-in","Arm targeted-score","Arm one-step","Pooled plug-in",
                "Pooled targeted-score","OLS-HC3","AIPW")
for (design in c("Common heavy tail","Arm shape")) {
  caption <- if (design == "Common heavy tail") "Common heavy tails: RMSE (top) and coverage (bottom), 1000 runs per cell." else
    "Arm-specific shapes: RMSE (top) and coverage (bottom), 1000 runs per cell."
  lines<-table_start(caption,
    if(design=="Common heavy tail") "tab:revision_grid_common" else "tab:revision_grid_shape",
    "$n$ & $p$ & Arm PL & Arm TSE & Arm OS & Pooled PL & Pooled TSE & OLS & AIPW","rrrrrrrrr")
  for(n in c(250,500,1000)) for(p in c(.2,.4,.75)) {
    z<-grid_summary[grid_summary$n==n & grid_summary$share==p & grid_summary$design==design,]
    z<-z[match(grid_order,z$estimator),]
    stopifnot(nrow(z)==7L,all(z$returned==1000L))
    cells<-sprintf("\\shortstack{%.3f\\\\%.3f}",z$rmse,z$coverage)
    lines<-c(lines,paste0(paste(c(n,sprintf("%.2f",p),cells),collapse=" & ")," \\\\"))
  }
  note <- "$p$: population treatment share under weak positivity. PL: plug-in; TSE: targeted-score estimator; OS: one-step. All finite estimates are included; see Table~S9 for convergence."
  writeLines(c(lines,table_end(note)),file.path(output,
    if(design=="Common heavy tail") "grid_common_table.tex" else "grid_shape_table.tex"))
}

lines<-table_start("Randomized constant shift ($n=500$, 1000 replications per treatment probability $p$).",
  "tab:revision_rct","$p$ & Estimator & Bias & ESD & RMSE & Cover. & Width & Conv. (\\%)","rlrrrrrr")
for(p in c(.2,.4,.75)) {
  z<-grid_summary[grid_summary$design=="RCT shift" & grid_summary$share==p,]
  z<-z[match(c(grid_order,"Athey EIF"),z$estimator),]
  for(i in seq_len(nrow(z))) lines<-c(lines,sprintf(
    "%.2f & %s & %.3f & %.3f & %.3f & %.3f & %.3f & %s \\\\",p,print_label(z$estimator[i]),
    z$bias[i],z$esd[i],z$rmse[i],z$coverage[i],z$width[i],
    if(z$estimator[i]%in%iterative)fmt(100*z$convergence[i],1) else "--"))
  lines<-c(lines,"\\midrule")
}
randomized_note <- paste("The true ATE is $0.75$ with common standardized $t_3$ errors. Athey EIF uses unadjusted outcomes and the larger arm as the density reference.", common_note)
writeLines(c(lines[-length(lines)],table_end(randomized_note)),
  file.path(output,"rct_table.tex"))

solver_summary <- function(raw_solver,groups) {
  z<-raw_solver[raw_solver$method!="one_step",]
  extra <- if ("stabilized_iterations" %in% names(z)) z$stabilized_iterations else 0
  z$total_updates <- z$iterations + z$fallback_iterations + extra + z$restart_iterations
  z$any_rescue <- z$fallback
  if ("stabilized_attempted" %in% names(z)) {
    z$any_rescue <- z$any_rescue | z$stabilized_attempted
  }
  key<-do.call(interaction,c(z[groups],list(drop=TRUE)))
  do.call(rbind,lapply(split(z,key),function(d) {
    cbind(d[1,groups,drop=FALSE],data.frame(
      fold_convergence=mean(d$converged),fallback=mean(d$any_rescue),
      restarted_fits=sum(d$restart_iterations>0),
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
lines<-table_start("Dataset convergence (top) and fits requiring extra steps (bottom), in percent.",
  "tab:revision_grid_convergence","Design & $n$ & $p$ & Mean $n_0/n_1$ & Arm PL & Arm TSE & Pooled PL & Pooled TSE","lrrrrrrr")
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
writeLines(c(lines[-length(lines)],table_end("Convergence requires all 25 fits to meet $10^{-6}$. Additional steps include Newton iterations, centered continuation or extra starts for the arm-specific plug-in (Section~\\ref{sec:plugin_algorithm}). PL: plug-in; TSE: targeted-score estimator.")),
  file.path(output,"grid_convergence_table.tex"))

paired <- list();lines<-table_start("TSE updates and paired ATE differences in the seven original scenarios.",
  "tab:revision_targeting","Scenario & TSE & Med. $\\hat\\epsilon$ & \\shortstack{Updates\\\\Med./P95} & \\shortstack{Newton\\\\fits (med.)} & Mean $\\Delta_{\\rm PL}$ & P95 $|\\Delta_{\\rm PL}|$ & Mean $\\Delta_{\\rm OS}$","llrrrrrr")
for(scenario in names(scenario_labels))for(prefix in c("Arm","Pooled")) {
  name<-paste(prefix,"targeted-score");base<-paste(prefix,"plug-in")
  z<-refresh[refresh$scenario==scenario & refresh$estimator==name,]
  b<-refresh[refresh$scenario==scenario & refresh$estimator==base,]
  b<-b[match(z$replication,b$replication),]
  os<-refresh[refresh$scenario==scenario & refresh$estimator=="Arm one-step",]
  os<-os[match(z$replication,os$replication),]
  d<-audit[audit$scenario==scenario & audit$estimator==name,]
  fits <- solver[solver$scenario==scenario & solver$estimator==name,]
  stopifnot(nrow(fits)==25000L, !anyNA(fits$fallback))
  # Count calls even if the candidate was rejected; omit non-calls from the median.
  newton <- fits$fallback_iterations[fits$fallback]
  stopifnot(all(is.finite(newton) & newton>0))
  newton_cell <- if(length(newton)) {
    sprintf("%s (%g)",format(length(newton),big.mark=","),median(newton))
  } else "0 (--)"
  diff<-z$estimate-b$estimate
  os_diff<-if(prefix=="Arm")mean(z$estimate-os$estimate) else NA_real_
  paired[[length(paired)+1L]]<-data.frame(scenario=scenario,estimator=name,
    mean_difference_plugin=mean(diff),sd_difference_plugin=sd(diff),
    p95_abs_difference_plugin=quantile(abs(diff),.95),mean_difference_one_step=os_diff)
  lines<-c(lines,sprintf("%s & %s & %.4f & %.0f/%.0f & %s & %.3f & %.3f & %s \\\\",
    scenario_labels[[scenario]],prefix,d$median_epsilon,d$median_updates,d$p95_updates,newton_cell,
    mean(diff),quantile(abs(diff),.95),fmt(os_diff)))
}
write.csv(do.call(rbind,paired),file.path(output,"paired_targeting_summary.csv"),row.names=FALSE)
writeLines(c(lines,table_end("$\\Delta_{\\rm PL}$: TSE minus plug-in; $\\Delta_{\\rm OS}$: arm-specific TSE minus one-step, paired by dataset. For $\\hat\\epsilon$ scaling see Section~\\ref{sec:aux_score}, before \\eqref{eq:target_direction}. Updates count Fisher scoring and Newton iterations. Newton fits: number using Newton steps out of 25,000 per row (median steps among those fits).")),
  file.path(output,"targeting_table.tex"))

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
lines<-table_start("Interval coverage and convergence in the seven original scenarios.",
  "tab:revision_failure_aware","Scenario & Estimator & Conv. (\\%) & Cover. & Cover. and Conv. & Cover. given Conv.","llrrrr")
for(scenario in names(scenario_labels))for(estimator in iterative) {
  z<-summary[summary$scenario==scenario & summary$estimator==estimator,]
  lines<-c(lines,sprintf("%s & %s & %.1f & %.3f & %.3f & %.3f \\\\",
    scenario_labels[[scenario]],print_label(estimator),100*z$convergence,z$coverage,
    z$coverage_and_convergence,z$coverage_conditional))
}
writeLines(c(lines,table_end("Conv. requires all 25 fits to converge. Cover. uses all finite intervals. The last two columns show joint coverage and convergence across all datasets, then coverage among converged datasets only.")),
  file.path(output,"failure_aware_table.tex"))

lines<-table_start("Joint convergence and coverage (top) and RMSE given convergence (bottom).",
  "tab:revision_grid_failure_aware",
  "Design & $n$ & $p$ & Arm PL & Arm TSE & Pooled PL & Pooled TSE","lrrrrrr","0.90\\textwidth")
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
writeLines(c(lines[-length(lines)],table_end("Top: fraction of 1000 datasets with all 25 fits converged and the true ATE covered. Bottom: RMSE on datasets where all 25 fits converged; these may differ by estimator. PL: plug-in; TSE: targeted-score estimator.")),
  file.path(output,"grid_failure_aware_table.tex"))

# Table S13 comes from the same final runs as Tables S7, S9 and S12.
small <- subset(grid_summary,n==250 & share==.2 & design=="Arm shape")
small <- small[match(c("Arm plug-in","Pooled plug-in","Arm targeted-score",
                       "Pooled targeted-score","Arm one-step","OLS-HC3","AIPW"),small$estimator),]
folds <- subset(grid_audit,n==250 & share==.2 & design=="Arm shape")
small$fold <- folds$fold_convergence[match(small$estimator,folds$estimator)]
small$convergence[!small$estimator %in% iterative] <- NA_real_
stopifnot(small$fold[1]==1,small$convergence[1]==1,all(small$returned==1000L))
lines <- table_start("Arm-specific shapes: performance and convergence ($n=250$, $p=0.20$, 1000 runs).",
  "tab:stabilized_validation",
  "Estimator & Bias & ESD & RMSE & Cover. & Width & Fold conv. (\\%) & Data conv. (\\%)","lrrrrrrr")
for(i in seq_len(nrow(small))) {
  z <- small[i,]
  cells <- c(print_label(z$estimator),fmt(unlist(z[c("bias","esd","rmse","coverage","width")])),
             fmt(100*c(z$fold,z$convergence),2))
  lines <- c(lines,paste0(paste(cells,collapse=" & ")," \\\\"))
}
writeLines(c(lines,table_end("Fold conv.: percentage of 25,000 fits meeting $10^{-6}$. Data conv.: percentage of datasets with all 25 fits meeting that tolerance. A dash means not applicable.")),
  file.path(output,"comparison_table.tex"))
source("code/make_simulation_summary_figure.R", local=new.env(parent=environment()))
capture.output({
  cat("FINAL MONTE CARLO AUDIT\n")
  print(summary);print(grid_summary);print(audit);print(grid_audit)
  cat("First-step training contrast maximum gaps:\n")
  print(c(main=max(abs(solver$training_target_firststep_gap)),
          expanded=max(abs(grid_solver$training_target_firststep_gap))))
},file=Sys.getenv("REVISION_AUDIT_FILE","results/final_arm/monte_carlo_audit.txt"))
cat("Main and supplementary Monte Carlo tables and diagnostics regenerated.\n")
