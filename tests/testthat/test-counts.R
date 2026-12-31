# nmar(counts = ): one row for each combination of values
test_that("rows with counts equal single rows", {
  p <- data.frame(voting[rep(1:8, 4), c("Gender", "Age_group")], vote = rep(c("A", "B", "Other", NA), each = 8),
                  n = unlist(voting[c("Voted_A", "Voted_B", "Other", "Refusal")]))
  p$A <- ifelse(p$vote == "A", 1, 0)
  p$w <- rep(1:4, 8) / 2
  u <- p[rep(1:32, p$n), ]
  same <- function(a, b) expect_equal(list(a$y_hat, a$se, coef(a), unname(weights(a))),
                                      list(b$y_hat, b$se, coef(b), unname(weights(b))))
  f <- factor(A) ~ Age_group | Gender
  same(nmar(f, p, "exptilt_categorical", counts = n), a <- nmar(f, u, "exptilt_categorical"))
  same(nmar(f, p, "exptilt_categorical", counts = ~n), a)
  same(nmar(f, p, "exptilt_categorical", counts = p$n), a)
  expect_equal(a$sample$n, sum(p$n))
  g <- A ~ Age_group | Gender
  same(nmar(g, p, method_exptilt(family = binomial()), counts = n), nmar(g, u, method_exptilt(family = binomial())))
  skip_if_not_installed("survey")
  b <- nmar(g, u, "calib", weights = w)
  same(nmar(g, p, "calib", counts = n, weights = w), b)
  same(nmar(g, p, "calib", counts = n, weights = ~w), b)
  des <- survey::svydesign(~1, weights = ~w, data = p)
  expect_error(nmar(g, des, "calib", counts = n), "survey design")
})

test_that("wrong counts", {
  d <- data.frame(y = c(1, 0, NA, 1, 0, NA), x = c(1, 1, 1, 0, 0, 0), n = c(5, 4, 3, 2, 6, 3))
  e <- function(k, m) expect_error(nmar(y ~ x, d, "calib", counts = k), m)
  e(c("a", "b"), "numeric")
  e(1:3, "each of the 6 rows")
  e(c(1:5, NA), "missing")
  e(c(1:5, -1), "whole numbers")
  e(c(1:5, 1.5), "belong to `weights`")
  e(rep(0, 6), "all zero")
  e(~ n + x, "one variable")
})
