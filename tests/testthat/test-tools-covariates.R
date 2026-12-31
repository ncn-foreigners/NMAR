# nmar_impute(): nonrespondents without covariates (Pfeffermann and Sikov, 2011, scenario 2)

cov_data <- function(n, seed) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n), g = factor(sample(c("a", "b"), n, TRUE)))
  d$inc <- exp(1 + d$x + 0.5 * d$z + 0.4 * (d$g == "b") + rnorm(n))
  r <- runif(n) < plogis(1 - 0.6 * log(d$inc) + 0.2 * d$z)
  m <- d
  m[!r, ] <- NA
  list(full = d, r = r, data = m,
       totals = colSums(model.matrix(~ x + z + g, d)))
}

test_that("imputed covariates are columns of the result", {
  s <- cov_data(1200, 1)
  fit <- quiet(nmar(log(inc) ~ x + I(z^2) + z + g | z, s$data,
                    method_selection(totals = c(s$totals, "I(z^2)" = sum(s$full$z^2)))))
  i <- nmar_impute(fit, M = 2, covariates = "impute", seed = 1)
  expect_named(i, c("row", "imp", "y", "x", "z", "g", "donor_row"))
  expect_equal(nrow(i), 2 * sum(!s$r))
  expect_true(all(s$r[i$donor_row]))
  k <- s$data[i$donor_row, c("x", "z", "g")]
  rownames(k) <- NULL
  expect_equal(i[c("x", "z", "g")], k)
  expect_error(nmar_impute(fit), "covariates = \"impute\"")
})

test_that("observed covariates are those of the nonrespondent, also in a domain", {
  s <- cov_data(1200, 2)
  d <- s$full
  d$inc[!s$r] <- NA
  fit <- quiet(nmar(log(inc) ~ x + z + g | z, d, method_exptilt()))
  i <- nmar_impute(fit, M = 2, seed = 1)
  expect_named(i, c("row", "imp", "y", "x", "z", "g"))
  expect_equal(i$x, d$x[i$row])
  expect_identical(i$g, d$g[i$row])
  skip_if_not_installed("survey")
  des <- survey::svydesign(ids = ~1, weights = ~w, data = transform(d, w = 2))
  fit <- quiet(nmar(log(inc) ~ x + z | z, subset(des, g == "b"), method_exptilt()))
  i <- nmar_impute(fit, M = 1, seed = 1)
  expect_equal(i$z, d$z[d$g == "b"][i$row])
})

test_that("covariates with the names of other columns are kept", {
  s <- cov_data(1200, 3)
  d <- s$full
  d$inc[!s$r] <- NA
  names(d)[1:2] <- c("y", "row")
  i <- nmar_impute(quiet(nmar(log(inc) ~ y + row | row, d, method_exptilt())), M = 1, seed = 1)
  expect_named(i, c("row", "imp", "y", "y.1", "row.1"))
  expect_equal(i$y.1, d$y[i$row])
})

test_that("imputed values have the distribution of the nonrespondents", {
  skip_on_cran()
  e <- vapply(1:40, function(b) {
    s <- cov_data(1500, 100 + b)
    fit <- quiet(nmar(log(inc) ~ x + z + g | z, s$data, method_selection(totals = s$totals)))
    i <- nmar_impute(fit, M = 5, covariates = "impute", seed = b)
    t <- s$full[!s$r, ]
    c(mean(i$x) - mean(t$x), mean(i$g == "b") - mean(t$g == "b"), mean(i$y) - mean(log(t$inc)),
      cor(i$x, i$y) - cor(t$x, log(t$inc)), mean(s$full$x[s$r]) - mean(t$x))
  }, numeric(5))
  z <- rowMeans(e) / (apply(e, 1L, sd) / sqrt(ncol(e)))
  expect_true(all(abs(z[1:4]) < 3.5))
  expect_true(all(abs(rowMeans(e)[1:4]) < 0.05))
  expect_lt(rowMeans(e)[5], -0.4)                # respondents differ
})
