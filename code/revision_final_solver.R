# Source from SP_rev. Keep the signed continuation solver unchanged for replication.
source("code/revision_stabilized_solver.R")
source("code/arm_root_restart.R")
revision_fit_continuation <- revision_fit

revision_fit <- function(train, formula, method, pooled = FALSE,
                         controls = revision_controls(), start = "ols") {
  fit <- revision_fit_continuation(train, formula, method, pooled, controls, start)
  # This is a no-op for successful fits, pooled fits, TSE and one-step.
  retry_arm_plugin(fit, train, formula, controls)
}
