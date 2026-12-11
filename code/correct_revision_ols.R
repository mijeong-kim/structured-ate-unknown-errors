source("code/revision_estimators.R")
source("code/revision_historical_design.R")
population_ols <- function(dat,formula) {
  objects <- make_contrast_objects(formula,dat)
  x <- model.matrix(objects$rhs_formula,dat)
  qr_x <- qr(x);keep <- qr_x$pivot[seq_len(qr_x$rank)]
  x <- x[,keep,drop=FALSE]
  fit <- lm.fit(x,dat$Y)
  delta <- as.numeric((objects$x1-objects$x0)[,keep,drop=FALSE]%*%fit$coefficients)
  cvec <- colMeans((objects$x1-objects$x0)[,keep,drop=FALSE])
  inverse <- solve(crossprod(x))
  leverage <- rowSums((x%*%inverse)*x)
  stopifnot(all(leverage<1-1e-10))
  regression_if <- as.numeric(x%*%(nrow(x)*inverse%*%cvec))*
    fit$residuals/(1-leverage)
  eif <- delta-mean(delta)+regression_if
  # The uncentered HC3 second moment reduces exactly to the usual HC3 sandwich
  # for a constant contrast, while retaining the covariate-law contribution.
  c(estimate=mean(delta),se=sqrt(mean(eif^2)/nrow(x)))
}
extended_data <- function(n,share,design,intercept) {
  w1<-rnorm(n);w2<-rnorm(n);w3<-rbinom(n,1,.5);w4<-runif(n,-1,1)
  probability<-if(design=="RCT shift")rep(share,n)else {
    pmin(pmax(plogis(intercept+.9*w1-.8*w2+.8*w3-.6*w4),.08),.92)
  }
  a<-rbinom(n,1,probability)
  error<-rt(n,3)/sqrt(3)
  if(design=="Arm shape") {
    ix<-which(a==1);indicator<-rbinom(length(ix),1,.2)
    error[ix]<-rnorm(length(ix),ifelse(indicator==1,2,-.5),
                     ifelse(indicator==1,1,.5))/sqrt(1.4)
  }
  effect<-if(design=="RCT shift")rep(.75,n)else 1+.7*w1-.5*w3
  data.frame(Y=.8*w1-.6*w2+.5*w3+.4*w4+a*effect+error,
             A=a,W1=w1,W2=w2,W3=w3,W4=w4)
}
args<-commandArgs(trailingOnly=TRUE)
studies<-if(length(args))args else c("refresh","production")
stopifnot(all(studies%in%c("refresh","production")))
audit <- list()
for (study in studies) {
  path <- file.path("results",paste0("revision_",study))
  raw <- read.csv(file.path(path,"raw.csv"))
  rows <- which(raw$estimator%in%c("Gaussian OLS","OLS"))
  if(study=="production") {
    configuration<-readRDS(file.path(path,"run_config.rds"))
    config<-configuration$config;grid<-configuration$grid
    keys<-with(grid,paste(n,share,design,replication))
    rawkeys<-with(raw[rows,],paste(n,share,design,replication))
    index<-match(rawkeys,keys)
    stopifnot(!anyNA(index))
  }
  for(j in seq_along(rows)) {
    i<-rows[j];row<-raw[i,]
    if(study=="refresh") {
      dat<-historical_data(row$replication,row$scenario)
      formula<-Y~A+W1+W2+W3+W4+A:W1+A:W3
      key<-paste(row$scenario,row$replication)
    } else {
      z<-grid[index[j],];set.seed(config$seed+index[j]*101L)
      dat<-extended_data(z$n,z$share,z$design,
                         configuration$intercepts[match(z$share,config$share)])
      formula<-if(z$design=="RCT shift")Y~A+W1+W2+W3+W4 else {
        Y~A+W1+W2+W3+W4+A:W1+A:W3
      }
      key<-rawkeys[j]
    }
    corrected<-population_ols(dat,formula)
    stopifnot(abs(corrected["estimate"]-row$estimate)<1e-9)
    audit[[length(audit)+1L]]<-data.frame(study=study,key=key,
      point_difference=unname(corrected["estimate"]-row$estimate),
      original_model_based_se=row$se,HC3_population_ATE_se=unname(corrected["se"]))
    raw$se[i]<-corrected["se"]
    raw$ci_lower[i]<-raw$estimate[i]-1.96*raw$se[i]
    raw$ci_upper[i]<-raw$estimate[i]+1.96*raw$se[i]
    raw$estimator[i]<-"OLS-HC3"
  }
  write.csv(raw,file.path(path,"raw_checked.csv"),row.names=FALSE)
  recorded<-do.call(rbind,audit)
  write.csv(recorded[recorded$study==study,],file.path("review/numerical_20261120",
    paste0("OLS_variance_correction_",study,".csv")),row.names=FALSE)
  cat(study,": corrected",length(rows),"OLS variances; all point estimates reproduced.\n")
}
paths<-file.path("review/numerical_20261120",paste0("OLS_variance_correction_",
                                                   c("refresh","production"),".csv"))
if(all(file.exists(paths)))write.csv(do.call(rbind,lapply(paths,read.csv)),
  "review/numerical_20261120/OLS_variance_correction.csv",row.names=FALSE)
