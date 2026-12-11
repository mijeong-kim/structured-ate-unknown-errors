args <- commandArgs(trailingOnly = TRUE)
repeats <- if (length(args)) as.integer(args[1]) else 10L
.libPaths(c(normalizePath("lib"), .libPaths()))
source("code/revision_estimators.R")
stopifnot(requireNamespace("parTreat", quietly = TRUE))
output <- "results/revision_applications_final"
dir.create(output, showWarnings = FALSE, recursive = TRUE)

app_aipw <- function(dat, ps_formula, wm_formula) {
  set.seed(20261028L)
  values <- numeric(repeats); variances <- numeric(repeats)
  for (b in seq_len(repeats)) {
    id <- integer(nrow(dat))
    for (a in 0:1) {
      ix <- which(dat$A == a)
      id[ix] <- sample(rep(1:5, length.out = length(ix)))
    }
    pseudo <- numeric(nrow(dat))
    for (k in 1:5) {
      train <- dat[id != k, ]; test <- dat[id == k, ]
      propensity <- glm(ps_formula, train, family = binomial())
      p <- pmin(pmax(predict(propensity, test, type = "response"), 0.02), 0.98)
      mu0 <- predict(lm(wm_formula, train[train$A == 0, ]), test)
      mu1 <- predict(lm(wm_formula, train[train$A == 1, ]), test)
      pseudo[id == k] <- mu1 - mu0 + test$A*(test$Y-mu1)/p -
        (1-test$A)*(test$Y-mu0)/(1-p)
    }
    values[b] <- mean(pseudo)
    variances[b] <- mean((pseudo-mean(pseudo))^2)/nrow(dat)
  }
  estimate <- mean(values); split_sd <- sd(values)
  se <- sqrt(mean(variances) + split_sd^2)
  c(estimate = estimate, se = se, ci_lower = estimate-1.96*se,
    ci_upper = estimate+1.96*se, split_sd = split_sd)
}

actg <- read.table("data/ACTG175.txt", header = TRUE)
actg$A <- actg$treat; actg$Y <- actg$cd420
factors <- c("hemo", "homo", "drugs", "oprior", "z30", "race", "gender",
             "str2", "strat", "symptom")
actg[factors] <- lapply(actg[factors], factor)
for (v in c("age", "wtkg", "karnof", "preanti", "cd40", "cd80")) {
  actg[[paste0("z_", v)]] <- as.numeric(scale(actg[[v]]))
}
actg_formula <- Y ~ A + z_age + z_wtkg + z_karnof + z_preanti + z_cd40 + z_cd80 +
  hemo + homo + drugs + oprior + z30 + race + gender + str2 + strat + symptom + A:z_cd40
actg_covariates <- c("z_age", "z_wtkg", "z_karnof", "z_preanti", "z_cd40", "z_cd80", factors)
actg_wm <- reformulate(actg_covariates, response = "Y")
actg_ps <- reformulate(actg_covariates, response = "A")
actg_wmgam <- Y ~ s(z_age,bs="cr",k=4)+s(z_wtkg,bs="cr",k=4)+s(z_karnof,bs="cr",k=4)+
  s(z_preanti,bs="cr",k=4)+s(z_cd40,bs="cr",k=4)+s(z_cd80,bs="cr",k=4)+
  hemo+homo+drugs+oprior+z30+race+gender+str2+strat+symptom
actg_psgam <- update(actg_wmgam, A ~ .)

all_estimates <- all_diagnostics <- all_fullsample <- list()
for (label in c("ACTG175", "ACTG175_log")) {
  path <- file.path(output, paste0(label, "_analysis.rds"))
  if (file.exists(path)) {
    result <- readRDS(path)
  } else {
    dat <- actg
    if (label == "ACTG175_log") dat$Y <- log(dat$Y)
    formula <- actg_formula
    wm <- actg_wm
    ps <- actg_ps
    wmgam <- actg_wmgam
    psgam <- actg_psgam
    covariates <- actg_covariates
    dat <- dat[complete.cases(model.frame(formula, dat)) & is.finite(dat$Y), ]
    controls <- revision_controls(); controls$tol <- 1e-10
    cat(format(Sys.time()), "Analyzing", label, "n =", nrow(dat), "repeats =", repeats, "\n")
    paired <- revision_paired(dat, formula, repeats = repeats, controls = controls)
    full <- do.call(rbind, lapply(c(FALSE, TRUE), function(pooled) {
      do.call(rbind, lapply(c("plugin", "targeted"), function(method) {
        fit <- revision_fit(dat, formula, method, pooled, controls)
        evaluated <- revision_evaluate(fit, dat, formula, pooled, controls)
        estimate <- mean(evaluated$delta)
        influence <- evaluated$delta-estimate+evaluated$regression_if
        se <- sqrt(mean((influence-mean(influence))^2)/nrow(dat))
        data.frame(pooled = pooled, method = method, estimate = estimate, se = se,
                   converged = fit$diagnostics$converged,
                   score_residual = fit$diagnostics$score_residual)
      }))
    }))
    external_errors <- list()
    one <- function(name, expression) {
      set.seed(20261120L + match(name,c("AIPW","Entropy balancing","DoubleML-IRM",
                                      "HAL-DR","MA-DR","GAM-AIPW","NN-AIPW",
                                      "BART","Forest-based TMLE","Athey EIF")))
      value <- tryCatch(suppressWarnings(force(expression)), error = function(e) {
        external_errors[[name]] <<- conditionMessage(e)
        setNames(rep(NA_real_, 5), c("estimate","se","ci_lower","ci_upper","split_sd"))
      })
      cat(format(Sys.time()), label, name, "completed\n"); flush.console()
      data.frame(estimator = name, t(value), row.names = NULL)
    }
    external <- list()
    external[[1]] <- one("AIPW", app_aipw(dat, ps, wm))
    external[[2]] <- one("Entropy balancing", fit_entropy_balance_fullsample(dat, ps))
    external[[3]] <- one("DoubleML-IRM", fit_dml_irm_repeated(dat, covariates, runs=3L))
    external[[4]] <- one("HAL-DR", fit_hal_dr_fullsample(dat, covariates, num_knots=10L))
      U <- as.matrix(dat[c("z_age","z_wtkg","z_karnof","z_preanti","z_cd40","z_cd80")])
      W <- model.matrix(~ hemo+homo+drugs+oprior+z30+race+gender+str2+strat+symptom-1, dat)
    external[[5]] <- one("MA-DR", fit_madr_bootstrap(dat$Y, dat$A, U, W,
                                                   M=200L, B=30L, seed=20261120L))
    external[[6]] <- one("GAM-AIPW", fit_gam_aipw_fullsample(dat, psgam, wmgam))
    external[[7]] <- one("NN-AIPW", fit_nnet_aipw_repeated(dat, covariates,
                        runs=5L, seed=20261120L, size=4L, maxit=400L))
    external[[8]] <- one("BART", fit_bart_repeated(dat, covariates, runs=5L,
                        seed=20261120L, n.samples=200L, n.burn=100L))
    external[[9]] <- one("Forest-based TMLE", fit_grf_repeated(dat, covariates,
                        runs=5L, seed=20261120L, num.trees=800L))
    external[[10]] <- one("Athey EIF", {
      reverse <- sum(dat$A == 1) > sum(dat$A == 0)
      fit <- parTreat::eif_additive(X=dat$Y[dat$A==as.integer(reverse)],
                                    Y=dat$Y[dat$A==as.integer(!reverse)])
      estimate <- if (reverse) -fit$tau else fit$tau
      c(estimate=estimate, se=fit$se, ci_lower=estimate-1.96*fit$se,
        ci_upper=estimate+1.96*fit$se, split_sd=0)
    })
    estimates <- rbind(paired$results, do.call(rbind, external))
    result <- list(estimates=estimates, diagnostics=paired$diagnostics,
                    splits=paired$splits, fullsample=full, errors=external_errors,
                    controls=controls, repeats=repeats, n=nrow(dat),
                    signature=tools::md5sum(c("code/run_revision_applications_final.R",
                                               "code/revision_estimators.R")))
    saveRDS(result, path)
  }
  all_estimates[[label]] <- cbind(application=label,n=result$n,repeats=result$repeats,
                                 result$estimates)
  all_diagnostics[[label]] <- cbind(application=label,result$diagnostics)
  all_fullsample[[label]] <- cbind(application=label,result$fullsample)
  write.csv(all_estimates[[label]],file.path(output,paste0(label,"_estimates.csv")),row.names=FALSE)
  write.csv(all_diagnostics[[label]],file.path(output,paste0(label,"_diagnostics.csv")),row.names=FALSE)
  write.csv(result$splits,file.path(output,paste0(label,"_paired_splits.csv")),row.names=FALSE)
}
write.csv(do.call(rbind,all_estimates),file.path(output,"estimates.csv"),row.names=FALSE)
write.csv(do.call(rbind,all_diagnostics),file.path(output,"diagnostics.csv"),row.names=FALSE)
write.csv(do.call(rbind,all_fullsample),file.path(output,"fullsample.csv"),row.names=FALSE)
saveRDS(list(repeats=repeats,session=sessionInfo()),file.path(output,"configuration.rds"))
