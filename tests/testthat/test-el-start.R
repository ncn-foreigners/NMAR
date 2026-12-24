el_start_data <- function() {
  set.seed(1)
  d <- data.frame(X = rnorm(300))
  d$Y <- 2 + 0.5 * d$X + rnorm(300)
  d$Y[runif(300) > plogis(-0.6 + 0.4 * d$Y)] <- NA
  d
}

# The EL equations can have several solutions, so the starts stay near the usual one.
test_that("reasonable starting values, also without an intercept, give the same estimate", {
  d <- el_start_data()
  f <- function(...) nmar(Y ~ X, d, el_engine(variance_method = "none", auxiliary_means = c(X = 0), ...))$y_hat
  ref <- f()
  for (std in c(TRUE, FALSE)) {
    expect_equal(f(standardize = std, start = list(beta = c("(Intercept)" = -1, Y = 0.3), W = 0.4, lambda = c(X = 0.1))),
                 ref, tolerance = 1e-6)
    expect_equal(f(standardize = std, start = list(beta = c(Y = 0.5), z = 0.2)), ref, tolerance = 1e-6)
  }
  expect_error(f(start = list(beta = c(-1, 0.3))), "named")
})

test_that("starting values follow the scaling of the covariates", {
  s <- NMAR:::scale_coefficients
  recipe <- list(a = list(mean = 2, sd = 4))
  X <- cbind("(Intercept)" = 1, a = c(1, 5, 9), b = c(0, 1, 2))
  beta <- c("(Intercept)" = 0.5, a = 0.25, b = -1)
  scaled <- NMAR:::apply_nmar_scaling(X, recipe)
  expect_equal(c(scaled %*% s(beta, recipe, colnames(X))), c(X %*% beta))
# and back
  back <- NMAR:::unscale_coefficients(s(beta, recipe, colnames(X)), diag(3), c(recipe, list(b = list(mean = 0, sd = 1))))
  expect_equal(back$coefficients, beta)
  expect_equal(s(c(a = 1), recipe, colnames(X)), c("(Intercept)" = 2, a = 4, b = 0))
  expect_equal(s(NULL, recipe, colnames(X)), c("(Intercept)" = 0, a = 0, b = 0))
  l <- NMAR:::scale_aux_multipliers
  expect_equal(l(c(a = 1, b = 3), recipe, c("a", "b")), c(a = 4, b = 3))
  expect_equal(l(NULL, recipe, "a"), c(a = 0))
})

test_that("the solver falls back to other methods", {
  run <- NMAR:::el_run_solver
  go <- function(fn, init, method = "auto", top = list(), jac = NULL) {
    run(equation_system_func = fn, analytical_jac_func = jac, init = init,
        final_control = list(ftol = 1e-10, xtol = 1e-10, maxit = 100), top_args = top,
        solver_method = method, use_solver_jac = !is.null(jac), K_beta = 1L, K_aux = 0L,
        respondent_weights = rep(1, 5), N_pop = 10)
  }
  fn <- function(x) c(x[1]^2 - 4, x[2] - 1)
  a <- go(fn, c(1, 0))
  expect_equal(a$method, "Newton")
  expect_equal(a$solution$x, c(2, 1), tolerance = 1e-6)
  b <- go(fn, c(1, 0), method = "broyden", top = list(global = "dbldog", xscalm = "fixed"))
  expect_equal(b$method, "Broyden")
  expect_equal(b$solution$x, c(2, 1), tolerance = 1e-6)
  expect_equal(b$used_top, list(global = "dbldog", xscalm = "fixed"))
# no root: all methods are tried and the failure is visible in the result
  set.seed(1)
  n <- go(function(x) c(x[1]^2 + 1, x[2]), c(1, 0))
  expect_equal(n$method, "Broyden")
  expect_gt(n$solution$termcd, 2)
})
