source("hpc/mch_regenie_clump_finemap/run_susie_staged.R")
Sys.setenv(SUSIE_STAGE_ITER = "2", SUSIE_MAX_STAGES = "3", SUSIE_STAGE_RESTART = "")
output <- tempfile("staged_test_")
dir.create(output)
calls <- 0
mock <- function(refine, verbose, max_iter, s_init = NULL) {
  stopifnot(!refine, verbose, max_iter == 2)
  calls <<- calls + 1
  if (calls > 1) stopifnot(!is.null(s_init))
  list(pip = c(0.1, 0.9), alpha = matrix(c(0.1, 0.9), 1),
    elbo = c(calls, calls + 0.5), niter = 2, converged = calls == 2)
}
fit <- staged_fit(list(), output, list(test = TRUE), mock)
stopifnot(calls == 2, fit$converged,
  file.exists(file.path(output, "stages/stage_002.rds")))
Sys.setenv(SUSIE_STAGE_RESTART = file.path(output, "stages/stage_002.rds"))
other <- tempfile("staged_resume_"); dir.create(other)
resumed <- staged_fit(list(), other, list(test = TRUE), function(s_init, ...) {
  stopifnot(identical(s_init, fit)); fit
})
stopifnot(resumed$converged)
bad <- try(staged_fit(list(), other, list(test = FALSE), mock), silent = TRUE)
stopifnot(inherits(bad, "try-error"))
Sys.setenv(SUSIE_STAGE_RESTART = "", SUSIE_MAX_STAGES = "1")
budget <- tempfile("staged_budget_"); dir.create(budget)
staged_fit(list(), budget, list(), function(...) {
  fit$converged <- FALSE; fit
})
stopifnot(grepl("NOT converged", readLines(file.path(budget, "staged_status.txt"))))
cat("PASS: staging, warm start, checkpoints, context mismatch, budget exhaustion\n")
