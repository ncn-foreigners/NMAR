skip_on_cran()
skip_if_not_installed("survey")

d <- tools_data()
des <- tools_design(d)
f <- f_tools
engines <- tools_engines()
fits <- tools_fits(d)
ps <- function(...) tools_ps(d, ...)

test_that("tools for the outcome model agree with ps_nmar()", {
  r <- ps(model = "respondents", method = "mip")
  p <- ps(method = "calibration")
  expect_equal(nmar_gof(fits$riddles, B = 20, seed = 1)$p.value,
               nmar_gof(r, B = 20, seed = 1)$p.value)
  expect_equal(nmar_gof(fits$selection, B = 5, seed = 1)$statistic,
               nmar_gof(p, B = 5, seed = 1)$statistic, tolerance = 1e-6)
  a <- nmar_select(fits$riddles)
  b <- nmar_select(r)
  expect_equal(a$table, b$table, tolerance = 1e-5)
  a <- nmar_select(fits$selection, ~ gender, ~ gender + ly)
  b <- nmar_select(p, ~ gender, ~ gender + ly)
  expect_equal(a$table, b$table, tolerance = 1e-4)
  expect_equal(nmar_impute(fits$riddles, M = 2, seed = 5)[1:3],
               nmar_impute(r, M = 2, seed = 5), tolerance = 1e-5)
  i <- nmar_impute(fits$riddles, M = 50, seed = 1)
  expect_setequal(i$row, which(is.na(d$ly)))
  m <- (sum(d$ly, na.rm = TRUE) + sum(i$y) / 50) / nrow(d)
  expect_equal(m, fits$riddles$y_hat, tolerance = 2e-3)
  expect_equal(predict(fits$riddles), predict(r), tolerance = 1e-6)
  expect_equal(predict(fits$selection, type = "response"), predict(p, type = "response"),
               tolerance = 1e-6)
  nd <- d[1:7, ]
  expect_equal(predict(fits$riddles, nd, "population"),
               predict(fits$riddles, type = "population")[1:7], tolerance = 1e-10)
  expect_equal(residuals(fits$riddles), residuals(r), tolerance = 1e-6)
  expect_equal(residuals(fits$selection, "pit"), residuals(p, "pit"), tolerance = 1e-5)
})

test_that("likelihood and Heckman fits can be used for imputation and prediction", {
  x <- quiet(nmar(f, d, method_selection(estimator = "likelihood")))
  o <- as_ps(x)
  a <- 1 / o$p_obs
  expect_equal(sum(a * o$d$y) / sum(a), x$y_hat, tolerance = 1e-8)
  expect_equal(unname(predict(x, type = "response")[is.na(d$ly)]),
               ns(".pi_marg")(x$extra$fit$xi, x$extra$fit$d, x$extra$fit$nr$X,
                              x$extra$fit$nr$V), tolerance = 1e-8)
  expect_equal(predict(x, d[3:9, ]), predict(x)[3:9], tolerance = 1e-10)
  expect_s3_class(nmar_select(x), "nmar_select")
  h <- quiet(nmar(ly ~ gender + age + distB | gender + age + distB + earners, d,
                  method_selection(estimator = "heckman", link = "probit")))
  o <- as_ps(h)
  expect_equal(ns(".estimators")(unname(o$xi), o$d, o$nr, "mean")[["Y2"]], h$y_hat,
               tolerance = 1e-8)
  expect_equal(nrow(nmar_impute(h, M = 2, seed = 1)), 2 * sum(is.na(d$ly)))
  expect_error(nmar_weak_ci(h), "method_selection")
})

test_that("rows refer to the data, also for a domain of a design", {
  dom <- subset(survey::as.svrepdesign(des, type = "JKn", mse = TRUE), gender == 0)
  dom <- des
  dom$prob[d$gender == 1] <- Inf                 # weight zero, rows kept
  x <- quiet(nmar(ly ~ age + earners + hhsize + distB | hhsize + distB, dom,
                  method_exptilt(score = "riddles")))
  i <- nmar_impute(x, M = 1, seed = 1)
  expect_setequal(i$row, which(is.na(d$ly) & d$gender == 0))
  p <- predict(x)
  expect_length(p, nrow(d))
  expect_true(all(is.na(p[d$gender == 1])))
  expect_equal(as.integer(names(residuals(x))), which(!is.na(d$ly) & d$gender == 0))
})

test_that("nmar_boot() repeats the fit of the engine", {
  b <- quiet(nmar_boot(fits$selection, B = 20, seed = 1))
  expect_equal(b$original[["mean"]], fits$selection$y_hat)
  expect_equal(b$type, "conditional")
  t <- quiet(nmar_boot(fits$exptilt, B = 20, seed = 1))
  expect_equal(t$type, "unconditional")
  expect_equal(t$se[["mean"]], fits$exptilt$se, tolerance = 0.6)
  expect_error(nmar_boot(fits$exptilt, type = "conditional"), "conditional")
  expect_false(any(grepl("Y1", capture.output(print(t)))))
})
