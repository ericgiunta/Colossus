test_that("Coxph strata_gradient_CR", {
  fname <- "ll_comp_0.csv"
  col_types <- c("double", "double", "double", "integer", "integer")
  df <- fread(fname, nThread = min(c(detectCores(), 2)), data.table = TRUE, header = TRUE, colClasses = col_types, verbose = FALSE, fill = TRUE)
  set.seed(3742)
  df$rand <- floor(runif(nrow(df), min = 0, max = 5))
  keep_constant <- c(1, 0)
  a_n <- c(0, 0)
  control <- list("ncores" = 1, "lr" = 0.001, "maxiter" = 20, "halfmax" = 5, "epsilon" = 1e-6, "deriv_epsilon" = 1e-6, "step_max" = 1.0, "change_all" = TRUE, "thres_step_max" = 100.0, "verbose" = 0, "ties" = "breslow")
  df$weighting <- df$t1 / 20
  #
  event <- "lung"
  a_n <- c(-0.1, -0.1)
  keep_constant <- c(0, 0)

  control <- list("ncores" = 1, "lr" = 0.001, "maxiters" = c(1, 1), "halfmax" = 2, "epsilon" = 1e-6, "deriv_epsilon" = 1e-6, "step_max" = 1.0, "change_all" = TRUE, "thres_step_max" = 100.0, "verbose" = 0, "ties" = "breslow")
  verbose <- FALSE
  j_iterate <- 1
  a_n <- c(-0.1, -0.1)
  e <- CoxRun(Cox(t0, t1, lung) ~ loglinear(dose, fac, 0) + m(), df, a_n = a_n, keep_constant = keep_constant, control = control, gradient_control = list())
  expect_identical(e$Status, "PASSED")
  e <- CoxRun(Cox_Strata(t0, t1, lung, rand) ~ loglinear(dose, fac, 0) + m(), df, a_n = a_n, keep_constant = keep_constant, control = control, gradient_control = list())
  expect_identical(e$Status, "PASSED")
  e <- CoxRun(FineGray(t0, t1, lung, weighting) ~ loglinear(dose, fac, 0) + m(), df, a_n = a_n, keep_constant = keep_constant, control = control, gradient_control = list())
  expect_identical(e$Status, "PASSED")
  e <- CoxRun(FineGray_Strata(t0, t1, lung, rand, weighting) ~ loglinear(dose, fac, 0) + m(), df, a_n = a_n, keep_constant = keep_constant, control = control, gradient_control = list())
  expect_identical(e$Status, "PASSED")
  #
  expect_no_error(CoxRun(Cox_Strata(t0, t1, lung, rand) ~ loglinear(dose, 0) + loglinear(fac, 1) + PAE(), df, a_n = a_n, control = control, gradient_control = list("momentum" = TRUE)))
})

test_that("Coxph gradient methods", {
  fname <- "ll_comp_0.csv"
  col_types <- c("double", "double", "double", "integer", "integer")
  df <- fread(fname, nThread = min(c(detectCores(), 2)), data.table = TRUE, header = TRUE, colClasses = col_types, verbose = FALSE, fill = TRUE)
  set.seed(3742)
  df$rand <- floor(runif(nrow(df), min = 0, max = 5))
  keep_constant <- c(1, 0)
  a_n <- c(0, 0)
  control <- list("ncores" = 1, "lr" = 0.001, "maxiter" = 20, "halfmax" = 5, "epsilon" = 1e-6, "deriv_epsilon" = 1e-6, "step_max" = 1.0, "change_all" = TRUE, "thres_step_max" = 100.0, "verbose" = 0, "ties" = "breslow")
  #
  event <- "lung"
  keep_constant <- c(0, 0)
  model_control <- list("gradient" = TRUE)
  a_n <- c(-0.1, -0.1)
  control <- list("ncores" = 1, "lr" = 0.75, "maxiters" = c(1, 1), "halfmax" = 2, "epsilon" = 1e-6, "deriv_epsilon" = 1e-6, "step_max" = 1.0, "change_all" = TRUE, "thres_step_max" = 100.0, "verbose" = 0, "ties" = "breslow")
  for (method in c("momentum", "adadelta", "adam")) {
    model_control <- list("gradient" = TRUE)
    model_control[[method]] <- TRUE
    a_n <- c(-0.1, -0.1)
    control <- list("ncores" = 1, "lr" = 0.75, "maxiters" = c(1, 1), "halfmax" = 2, "epsilon" = 1e-6, "deriv_epsilon" = 1e-6, "step_max" = 1.0, "change_all" = TRUE, "thres_step_max" = 100.0, "verbose" = 0, "ties" = "breslow")
    gradient_control <- list()
    gradient_control[[method]] <- TRUE
    e <- CoxRun(Cox(t0, t1, lung) ~ loglinear(dose, fac, 0) + m(), df, a_n = a_n, keep_constant = keep_constant, control = control, gradient_control = gradient_control)
    expect_identical(e$Status, "PASSED")
  }
  #
  control <- list("ncores" = 1, "lr" = 0.001, "maxiter" = 20, "halfmax" = 5, "epsilon" = 1e-6, "deriv_epsilon" = 1e-6, "step_max" = 1.0, "change_all" = TRUE, "thres_step_max" = 100.0, "verbose" = 0, "ties" = "breslow")
  a_n <- c(1.0, 1.0)
  gradient_control <- list("adadelta" = TRUE)
  e1 <- CoxRun(Cox(t0, t1, lung) ~ loglinear(dose, 0) + loglinear(fac, 1) + A(), df, a_n = a_n, control = control, gradient_control = gradient_control)
  e2 <- CoxRun(Cox(t0, t1, lung) ~ loglinear(dose, 0) + loglinear(fac, 1) + ME(), df, a_n = a_n, control = control, gradient_control = gradient_control)
  e3 <- CoxRun(Cox(t0, t1, lung) ~ loglinear(dose, 0) + loglinear(fac, 1) + GMIX(), df, a_n = a_n, control = control, gradient_control = gradient_control)
  expect_equal(e1$beta_0, c(0.6095083, 0.5640095), tolerance = 1e-3)
  expect_equal(e2$beta_0, c(0.6660507, 0.7313366), tolerance = 1e-3)
  expect_equal(e3$beta_0, c(0.6660507, 0.7313366), tolerance = 1e-3)
})

test_that("Pois strata_gradient", {
  fname <- "ll_0.csv"
  col_types <- c("double", "double", "double", "integer", "integer")
  df <- fread(fname, nThread = min(c(detectCores(), 2)), data.table = TRUE, header = TRUE, colClasses = col_types, verbose = FALSE, fill = TRUE)
  df$pyr <- df$t1 - df$t0
  set.seed(3742)
  df$rand <- floor(runif(nrow(df), min = 0, max = 5))
  keep_constant <- c(0, 0)
  a_n <- c(0.01, 0.1)
  control <- list("ncores" = 1, "lr" = 0.001, "maxiters" = c(1, 1), "halfmax" = 5, "epsilon" = 1e-6, "deriv_epsilon" = 1e-6, "step_max" = 1.0, "change_all" = TRUE, "thres_step_max" = 100.0, "verbose" = 0, "ties" = "breslow")
  strat_col <- "fac"
  verbose <- FALSE
  j_iterate <- 1
  e <- PoisRun(Poisson(pyr, lung) ~ loglinear(dose, rand, 0) + m(), df, a_n = a_n, keep_constant = keep_constant, control = control, gradient_control = list())
  expect_identical(e$Status, "PASSED")
  e <- PoisRun(Poisson_Strata(pyr, lung, fac) ~ loglinear(dose, rand, 0) + m(), df, a_n = a_n, keep_constant = keep_constant, control = control, gradient_control = list())
  expect_identical(e$Status, "PASSED")
})

test_that("Logit Gradient Test", {
  if (system.file(package = "survival") != "") {
    data(cancer, package = "survival")
    veteran |> setDT()
    df <- copy(veteran)

    # Make the same adjustments as Epicure example 6.5
    karno <- df$karno
    karno[93] <- 20
    df$karno <- karno
    df$trt <- df$trt - 1
    df$trt <- as.integer(df$trt == 0)
    cell_lvl <- c("large", "squamous", "smallcell", "adeno")
    df$cell <- as.integer(factor(df$celltype, level = cell_lvl)) - 1
    df$karno50 <- df$karno - 50
    a_n <- c(0.1, 0.1)
    control <- list(verbose = 0, step_max = 0.1, maxiter = 100, ncores = 1)
    #
    def_rate <- log(sum(df$status) / length(df$status))
    a_n <- c(0.001, -0.95, def_rate)
    model <- logit(status) ~ plinear(karno50) + loglinear(trt, CONST)
    e <- LogisticRun(model, df, control = control, a_n = a_n, verbose = 0, gradient_control = list("adadelta" = TRUE))
    expect_equal(e$LogLik, -34.53573, tolerance = 1e-3)
  }
})

test_that("Constraint Check", {
  if (system.file(package = "survival") != "") {
    data(cancer, package = "survival")
    veteran |> setDT()
    df <- copy(veteran)
    # Make the same adjustments as Epicure example 6.5
    karno <- df$karno
    karno[93] <- 20
    df$karno <- karno
    df$trt <- df$trt - 1
    df$trt <- as.integer(df$trt == 0)
    cell_lvl <- c("large", "squamous", "smallcell", "adeno")
    df$cell <- as.integer(factor(df$celltype, level = cell_lvl)) - 1
    df$karno50 <- df$karno - 50
    cons_mat0 <- matrix(c(1, 1), nrow = 1)
    control <- list(ncores = 1)
    #
    e2 <- CoxRun(Cox_Strata(time, status, cell) ~ loglinear(karno, trt), df, a_n = c(-0.1, 0.1), control = control, cons_mat = cons_mat0, cons_vec = 0.0, gradient_control = list("adam" = TRUE))
    expect_equal(e2$beta_0, c(-0.04067073, 0.04067073), tolerance = 1e-3)
    #
    cons_mat0 <- matrix(c(1, 2, 1, 2), nrow = 2)
    e2 <- CoxRun(Cox_Strata(time, status, cell) ~ loglinear(karno, trt), df, a_n = c(-0.1, 0.1), control = control, cons_mat = cons_mat0, cons_vec = c(0.0, 0.0), gradient_control = list("adam" = TRUE))
    expect_equal(e2$beta_0, c(-0.04067073, 0.04067073), tolerance = 1e-3)
    expect_error(CoxRun(Cox_Strata(time, status, cell) ~ loglinear(karno, trt), df, a_n = c(-0.1, 0.1), control = control, cons_mat = cons_mat0, cons_vec = c(0.0, 1.0), gradient_control = list("adam" = TRUE)))
    cons_mat0 <- matrix(c(1, 0), nrow = 1)
    expect_error(CoxRun(Cox_Strata(time, status, cell) ~ loglinear(karno, trt), df, a_n = c(-0.1, 0.1), control = control, cons_mat = cons_mat0, gradient_control = list("adam" = TRUE)))
    #
    cons_mat0 <- matrix(c(1, 1), nrow = 1)
    e3 <- CoxRun(Cox_Strata(time, status, cell) ~ loglinear(karno, trt), df, a_n = c(-0.1, 0.1), control = control, cons_mat = cons_mat0, cons_vec = 0.0, gradient_control = list("momentum" = TRUE))
    e4 <- CoxRun(Cox_Strata(time, status, cell) ~ loglinear(karno, trt), df, a_n = c(-0.1, 0.1), control = control, cons_mat = cons_mat0, cons_vec = 0.0, gradient_control = list("adadelta" = TRUE))
    expect_equal(e3$beta_0, c(-0.1, 0.1), tolerance = 1e-3)
    expect_equal(e4$beta_0, c(-0.03302255, 0.03302255), tolerance = 1e-3)
    #
    cons_mat0 <- matrix(c(0, 0, 0, 0, 1), nrow = 1)
    e5 <- PoisRun(Pois(time, status) ~ loglinear(factor(cell, level = c(-1, 0, 1, 2, 3)), trt), df, control = control, cons_mat = cons_mat0, cons_vec = 0.0, gradient_control = list("adam" = TRUE))
    expect_equal(e5$LogLik, -229.4815, tolerance = 1e-1)
  }
})

test_that("Observed standard errors do not depend on subterm order", {
  set.seed(5)
  n <- 1000
  df <- data.frame(t0 = 0, dose = rexp(n, 2), m = rbinom(n, 1, 0.5))
  time <- rexp(n, 0.02 * (1 + 0.6 * df$dose^2 * exp(0.5 * df$m)))
  df$t1 <- pmin(time, 30)
  df$event <- as.integer(time < 30)
  control <- list("ncores" = 1, "maxiter" = 0)

  m_first <- CoxRun(Cox(t0, t1, event) ~ loglinear(CONST, 0) + loglinear(m, 1) + quadratic(dose, 1) + ME(), df, a_n = c(0, 0.5, 0.6), keep_constant = c(1, 0, 0), control = control, observed_info = TRUE)
  dose_first <- CoxRun(Cox(t0, t1, event) ~ loglinear(CONST, 0) + quadratic(dose, 1) + loglinear(m, 1) + ME(), df, a_n = c(0, 0.6, 0.5), keep_constant = c(1, 0, 0), control = control, observed_info = TRUE)
  expect_equal(dose_first$LogLik, m_first$LogLik)
  expect_equal(dose_first$Standard_Error[c(1, 3, 2)], m_first$Standard_Error)

  a_n <- log(sum(df$event) / sum(df$t1))
  m_first <- PoisRun(Pois(t1, event) ~ loglinear(CONST, 0) + loglinear(m, 1) + quadratic(dose, 1) + ME(), df, a_n = c(a_n, 0.5, 0.6), control = control, observed_info = TRUE)
  dose_first <- PoisRun(Pois(t1, event) ~ loglinear(CONST, 0) + quadratic(dose, 1) + loglinear(m, 1) + ME(), df, a_n = c(a_n, 0.6, 0.5), control = control, observed_info = TRUE)
  expect_equal(dose_first$LogLik, m_first$LogLik)
  expect_equal(dose_first$Standard_Error[c(1, 3, 2)], m_first$Standard_Error)
})
