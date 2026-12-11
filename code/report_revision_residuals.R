# Reuse application preparation without executing its estimation loop.
preparation <- new.env(parent=globalenv())
preparation$commandArgs <- function(...) character()
for (expression in parse("code/run_revision_applications_final.R")) {
  if (is.call(expression) && identical(expression[[1]],as.name("for")) &&
      identical(expression[[2]],as.name("label"))) break
  eval(expression,preparation)
}
colors <- c("#315A7D","#BE6C34")
output <- "results/revision_applications_final"
for (label in "ACTG175") {
  dat <- preparation$actg
  formula <- preparation$actg_formula
  settings <- readRDS(file.path(output,paste0(label,"_analysis.rds")))
  cache <- file.path(output,paste0(label,"_residuals.rds"))
  if (file.exists(cache)) {
    saved <- readRDS(cache)
  } else {
    predictions <- matrix(NA_real_,nrow(dat),settings$repeats)
    diagnostics <- list(); coefficients <- list()
    set.seed(20261028L)
    for (b in seq_len(settings$repeats)) {
      fold_id <- integer(nrow(dat))
      for (a in 0:1) {
        ix <- which(dat$A==a)
        fold_id[ix] <- sample(rep(1:5,length.out=length(ix)))
      }
      for (k in 1:5) {
        test <- which(fold_id==k)
        fit <- revision_fit(dat[-test,],formula,"plugin",FALSE,settings$controls)
        design <- model.matrix(fit$rhs,dat[test,])[,fit$columns,drop=FALSE]
        predictions[test,b] <- as.numeric(design%*%fit$beta)
        diagnostics[[length(diagnostics)+1L]] <- cbind(split=b,fold=k,fit$diagnostics)
        coefficients[[length(coefficients)+1L]] <- setNames(fit$beta,fit$columns)
      }
    }
    stopifnot(all(is.finite(predictions)))
    saved <- list(predictions=predictions,diagnostics=do.call(rbind,diagnostics),
                  coefficients=coefficients,
                  signature=tools::md5sum(c("code/report_revision_residuals.R",
                    "code/revision_estimators.R","code/revision_kde.cpp")))
    # Verify refits reproduce the application plug-in convergence records.
    original <- settings$diagnostics[settings$diagnostics$estimator=="Arm plug-in",]
    stopifnot(identical(saved$diagnostics$converged,original$converged),
              max(abs(saved$diagnostics$score_residual-original$score_residual))<1e-12)
    saveRDS(saved,cache)
  }
  fitted <- rowMeans(saved$predictions)
  residual <- dat$Y-fitted
  write.csv(data.frame(row=seq_len(nrow(dat)),A=dat$A,Y=dat$Y,
    cross_fitted_mean=fitted,cross_fitted_residual=residual),
    file.path(output,paste0(label,"_residuals.csv")),row.names=FALSE)
  pdf(paste0("results/",tolower(label),"_residual_diagnostics.pdf"),width=11,height=3.7)
  par(mfrow=c(1,3),mar=c(4.5,4.6,3,1),mgp=c(2.8,.75,0),cex=.88)
  bw <- bw.nrd0(residual)
  densities <- lapply(0:1,function(a)density(residual[dat$A==a],bw=bw,n=1024))
  plot(densities[[1]],xlim=range(residual),
    ylim=c(0,max(vapply(densities,function(d)max(d$y),numeric(1)))),
    col=colors[1],lwd=2,main=paste(label,"residual densities"),xlab="Cross-fitted residual")
  lines(densities[[2]],col=colors[2],lwd=2,lty=2)
  legend("topright",legend=c("A = 0","A = 1"),col=colors,lty=c(1,2),lwd=2,bty="n",cex=.8)
  probabilities <- seq(.01,.99,length.out=199)
  q0 <- quantile(residual[dat$A==0],probabilities)
  q1 <- quantile(residual[dat$A==1],probabilities)
  plot(q0,q1,pch=19,cex=.48,col=colors[1],
       xlab="Residual quantile: A = 0",ylab="Residual quantile: A = 1",
       main="Between-arm Q-Q (1%-99%)")
  abline(0,1,col="grey45",lty=2)
  plot(fitted,abs(residual),pch=19,cex=.38,col=adjustcolor(colors[dat$A+1],.4),
       xlab="Cross-fitted conditional mean",ylab="Absolute cross-fitted residual",
       main="Within-arm scale screening")
  for(a in 0:1) {
    ix <- which(dat$A==a)
    lines(lowess(fitted[ix],abs(residual[ix])),col=colors[a+1],lwd=2,lty=a+1)
  }
  dev.off()
  cat(label,": residual graphics regenerated; plug-in refit flags verified.\n")
}
