test_that("Cox and case-control log-likelihoods do not depend on ncores", {
  if (!isTRUE(as.logical(Sys.getenv("NOT_CRAN", "false")))) {
    skip("Cran Skip")
  }
  df <- data.frame(
    t0 = 0,
    t1 = rep(1:5, times = 10),
    event = rep(c(1, 0), each = 5, times = 5),
    dose = rep(c(0, 0.1, 0.5, 1, 2, 3, 1), length.out = 50)
  )
  loglik <- function(formula, run, ncores) {
    control <- list("ncores" = ncores, "maxiter" = 1)
    run(formula, df, control = control)$LogLik
  }

  cox <- Cox(t0, t1, event) ~ null()
  cox_multi <- replicate(20, loglik(cox, CoxRun, 2))
  expect_equal(cox_multi, rep(loglik(cox, CoxRun, 1), 20))

  casecon <- CaseCon_Strata(event, t1) ~ loglinear(dose)
  casecon_multi <- replicate(20, loglik(casecon, CaseControlRun, 2))
  expect_equal(casecon_multi, rep(loglik(casecon, CaseControlRun, 1), 20))
})
