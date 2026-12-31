polls <- function() {
  p <- c("Voted_A", "Voted_B", "Other", "Refusal")
  d <- data.frame(voting[rep(1:8, 4), c("Gender", "Age_group")],
                  vote = rep(c("A", "B", "Other", NA), each = 8), n = unlist(voting[p]))
  d <- d[rep(1:32, d$n), ]
  d$A <- d$vote == "A"
  d
}
soft <- function(e) exp(e) / rowSums(exp(e))
draw <- function(p) max.col(t(apply(p, 1, cumsum)) > runif(nrow(p)), "first")
three <- function(n) {
  x1 <- sample(4, n, TRUE)
  x2 <- sample(2, n, TRUE)
  y <- draw(soft(cbind(0, c(-1, 0, .6, 1.2)[x1], c(.5, -.3, .4, -1)[x1] + .3 * (x2 == 2))))
  r <- runif(n) < plogis(1.6 - .8 * (y == 2) - 1.4 * (y == 3) + .4 * (x2 == 2))
  data.frame(x1 = factor(x1), x2 = factor(x2), x = x1, y = factor(ifelse(r, y, NA)),
             w = runif(n, 1, 4), h = sample(1:60, n, TRUE), z = rnorm(n))
}
quiet <- function(e) suppressWarnings(e)

test_that("the EM solutions for the voting data are found", {
  d <- polls()
  # EM algorithm of Riddles, Kim and Im (2016, Appendix 2) with 1e5 iterations: 0.51687905 and 0.53501884, 0.41896207
  expect_warning(f <- nmar(A ~ Gender | Age_group, d, method_exptilt_categorical(interactions = TRUE)),
                 "Boundary")
  expect_equal(f$y_hat, c(0.48312095, 0.51687905), tolerance = 1e-7)
  expect_warning(g <- nmar(vote ~ Age_group | Gender, d, method_exptilt_categorical(interactions = TRUE)),
                 "all units of B are")
  expect_equal(g$y_hat, c(0.53501884, 0.41896207, 0.04601909), tolerance = 1e-5)
  expect_equal(unname(coef(g)["voteB"]), Inf)
  expect_true(all(is.na(g$se)))                   # boundary solution
  expect_equal(g$y_hat[2L], 1874 / 4473)          # all voters of B respond
})

test_that("the example of Appendix 3 of Riddles, Kim and Im (2016) is reproduced", {
  k <- data.frame(x1 = rep(c("0", "1", "0", "1"), 3), x2 = rep(c("0", "0", "1", "1"), 3),
                  y = rep(c("0", "1", NA), each = 4), n = c(1, 2, 0, 1, 0, 1, 1, 1, 0, 1, 2, 0))
  d <- k[rep(1:12, k$n), ]
  f <- quiet(nmar(y ~ x2 | x1, d, method_exptilt_categorical("cells", interactions = TRUE)))
  o <- !is.na(d$y)
  p <- tapply(1 / as.numeric(weights(f, scale = "population")), d[o, c("x1", "y")], mean)
  expect_equal(unname(unclass(p)), rbind(c(1, 1 / 3), c(3 / 4, 1)), tolerance = 1e-5,
               ignore_attr = TRUE)
})

test_that("groups with respondents of a boundary category only, and no nonrespondents", {
  one <- function(N, M) {                         # shares by the EM algorithm: `share`
    n <- length(M)
    d <- data.frame(z = factor(rep(seq_len(n), 3)), y = rep(c("a", "b", NA), each = n), k = c(N, M))
    quiet(nmar(y ~ z, d[rep(seq_len(nrow(d)), d$k), ], "exptilt_categorical"))
  }
  # all of "b" respond. Group 1 has only "b"; the nonrespondent of group 2 is an "a"
  f <- one(cbind(a = c(0, 1), b = c(1, 3)), c(0, 1))
  expect_equal(f$y_hat, c(2, 4) / 6, tolerance = 1e-7)
  expect_equal(f$boundary %||% f$diagnostics$boundary, "b")
  f <- one(cbind(a = c(2, 5, 1), b = c(5, 0, 2)), c(2, 0, 1))
  expect_equal(f$y_hat, c(8, 10) / 18, tolerance = 1e-7)
})

test_that("two categories give the results of tilting with a binomial outcome", {
  set.seed(4)
  n <- 1500
  d <- three(n)
  d$b <- rbinom(n, 1, plogis(-.5 + c(-.8, 0, .4, 1)[d$x] + .5 * (d$x2 == 2)))
  d$b[runif(n) > plogis(1 - d$b + .3 * (d$x2 == 2))] <- NA
  d$f <- factor(d$b)
  des <- survey::svydesign(~h, weights = ~w, data = d)
  same <- function(data, model, link, ...) {
    a <- nmar_fit(!is.na(b) ~ b + x2, data, method = "exptilt", family = binomial(),
                  outcome = if (model == "cells") b ~ x1 * x2 else b ~ x1 + x2,
                  score = "riddles", informative = TRUE, link = link, ...)
    k <- nmar_fit(!is.na(b) ~ f + x2, data, outcome = f ~ x1 + x2, link = link,
                  method = "exptilt_categorical", outcome_model = model, ...)
    expect_equal(unname(k$coefficients), unname(a$coefficients), tolerance = 1e-6)
    expect_equal(unname(k$vcov), unname(a$vcov), tolerance = 1e-6)
    expect_equal(unlist(fit_mean(k, ~ f + z)[-1L, ]), unlist(fit_mean(a, ~ b + z)),
                 tolerance = 1e-6)
  }
  same(d, "cells", "logit")
  same(d, "logit", "probit")
  same(d, "cells", "cloglog", weights = d$w)
  same(d, "logit", "logit", weights = d$w, variance = "superpopulation")
  same(des, "cells", "logit")
  same(des, "logit", "logit")
})

test_that("the solution satisfies the mean-score equations", {
  set.seed(8)
  d <- three(10000)
  f <- expect_no_warning(nmar_fit(!is.na(y) ~ y + x2, d, outcome = y ~ x1 + x2,
                                  method = "exptilt_categorical", weights = d$w))
  g <- f$coefficients
  r <- !is.na(d$y)
  cell <- interaction(d$x1, d$x2)
  U <- lapply(1:3, function(k) cbind(1, k == 2, k == 3, d$x2 == 2))
  p <- sapply(U, function(u) plogis(u %*% g))
  f1 <- sapply(1:3, function(k)
    (tapply(d$w[r] * (d$y[r] == k), cell[r], sum) / tapply(d$w[r], cell[r], sum))[cell])
  f0 <- f1 * (1 - p) / p
  f0 <- f0 / rowSums(f0)
  s <- 0
  for (k in 1:3) s <- s + colSums(d$w * (r & d$y %in% k) * (1 - p[, k]) * U[[k]]) -
    colSums(d$w * (!r) * f0[, k] * p[, k] * U[[k]])
  expect_lt(max(abs(s)) / sum(d$w), 1e-9)
  sh <- sapply(1:3, function(k) sum(d$w * ifelse(r, d$y %in% k, f0[, k]))) / sum(d$w)
  expect_equal(unname(f$shares), sh, tolerance = 1e-8)
  expect_equal(unname(rowSums(f$shares_vcov)), numeric(3), tolerance = 1e-8)
})

test_that("analytic standard errors agree with a bootstrap", {
  skip_on_cran()
  set.seed(2)
  d <- three(15000)
  one <- function(d, ...) quiet(nmar(y ~ x1 | x2, d, method_exptilt_categorical(...)))
  for (m in c("cells", "logit")) {
    f <- one(d, outcome_model = m)
    b <- replicate(60, one(d[sample(nrow(d), replace = TRUE), ], outcome_model = m)$y_hat)
    expect_true(all(abs(log(f$se / apply(b, 1, sd))) < 0.3))
  }
})

test_that("shares are estimated without bias where the respondents' are biased", {
  skip_on_cran()
  set.seed(5)
  n <- 40000
  d <- three(n)
  p <- colMeans(soft(cbind(0, c(-1, 0, .6, 1.2)[d$x],
                           c(.5, -.3, .4, -1)[d$x] + .3 * (d$x2 == 2))))
  f <- nmar(y ~ x1 | x2, d, method_exptilt_categorical())
  expect_gt(max(abs(f$diagnostics$respondents_mean - p)), 0.04)
  expect_true(all(abs(f$y_hat - p) < 3 * f$se))
  expect_lt(max(f$se), 0.015)
  expect_equal(unname(coef(f)), c(1.6, -.8, -1.4, .4), tolerance = 0.25)
})

test_that("results do not depend on the coding of the outcome and the order of rows", {
  set.seed(6)
  d <- three(2000)
  e <- method_exptilt_categorical()
  f <- quiet(nmar(y ~ x1 | x2, d, e))
  d$rev <- factor(d$y, levels = 3:1)
  d$chr <- as.character(d$y)
  d$num <- as.integer(d$chr)
  d$ord <- factor(d$chr, ordered = TRUE)
  for (v in c("rev", "chr", "num", "ord")) {
    g <- quiet(nmar(reformulate("x1 | x2", v), d[sample(2000), ], e))
    o <- match(f$estimate_name, g$estimate_name)
    expect_equal(g$y_hat[o], f$y_hat, tolerance = 1e-6)
    expect_equal(g$se[o], f$se, tolerance = 1e-5)
  }
})

test_that("shares do not jump at the boundary, where standard errors are NA", {
  # one more nonrespondent among 40000 moves the solution from the boundary inside
  tab <- function(m) data.frame(x = rep(c("a", "b"), each = 3),
    y = rep(c("k", "l", NA), 2), n = c(12000, 6000, m, 5000, 11000, 4000))
  one <- function(m) {
    d <- tab(m)
    quiet(nmar(y ~ x, d[rep(1:6, d$n), ], method_exptilt_categorical()))
  }
  m <- 2184:2180                                  # O_k = 0 if m <= 2181
  s <- lapply(m, one)
  inside <- vapply(s, function(f) is.null(f$diagnostics$boundary), TRUE)
  expect_identical(inside, m > 2181)
  se <- vapply(s, function(f) f$se[1L], 0)
  expect_identical(is.finite(se), inside)
  est <- vapply(s, function(f) f$y_hat[1L], 0)
  expect_lt(max(abs(diff(est))), 1e-4)
})

test_that("models without a unique answer are errors", {
  set.seed(7)
  d <- three(600)
  e <- method_exptilt_categorical()
  expect_error(nmar(y ~ x2, d, e), "not identified")
  expect_error(nmar(y ~ 1 | x2, d, e), "instrument")
  expect_error(nmar(y ~ x2 | x1, d, method_exptilt_categorical(interactions = TRUE)), "not identified")
  d$c <- factor(ifelse(is.na(d$y) & d$x == 1, "new", d$x1))
  expect_error(nmar(y ~ c | x2, d, e), "cnew")
  d$x1[1] <- NA
  expect_error(nmar(y ~ x1 | x2, d, e), "missing values in|Missing values")
  d <- three(600)
  d$y[!is.na(d$y)] <- "1"
  expect_error(nmar(y ~ x1 | x2, d, e), "constant")
  # a category that does not occur for some covariate values
  d <- three(600)
  d$y[which(d$x1 == 1 & d$y == 2)] <- 1
  expect_warning(expect_warning(f <- nmar(y ~ x1 | x2, d, method_exptilt_categorical("logit")),
                                "separation"), "not solved")
  expect_true(all(is.na(f$y_hat)) && all(is.na(f$se)))
  expect_output(print(f), "no solution")
  expect_true(all(is.finite(quiet(nmar(y ~ x1 | x2, d, e))$se)))
})

test_that("result methods return one element per category", {
  skip_on_cran() # slow
  f <- quiet(nmar(vote ~ Age_group | Gender, polls(), method_exptilt_categorical()))
  k <- c("A", "B", "Other")
  expect_identical(f$estimate_name, k)
  expect_equal(sum(f$y_hat), 1)
  expect_equal(dimnames(vcov(f)), list(k, k))
  expect_equal(unname(sqrt(diag(vcov(f)))), se(f))
  expect_equal(unname(confint(f)[, 1]),
               plogis(qlogis(f$y_hat) - qnorm(.975) * f$se / (f$y_hat * (1 - f$y_hat))))
  t <- tidy(f)
  expect_identical(t$term[t$component == "estimand"], k)
  expect_equal(t$conf.high[1:3], unname(confint(f)[, 2]))
  expect_equal(nrow(glance(f)), 1L)
  expect_output(print(f), "Shares of vote.*Boundary solution: response probability 1 for B")
  expect_output(print(summary(f)), "Response model:")
  expect_output(print(method_exptilt_categorical()), "outcome_model")
  expect_equal(length(weights(f)), 3728L)
  # numeric covariates: logit
  d <- polls()
  d$age <- as.integer(factor(d$Age_group))
  expect_identical(quiet(nmar(vote ~ age | Gender, d, method_exptilt_categorical()))$diagnostics$option,
                   "logit")
})

test_that("solutions that need many steps are found", {
  # Two tables from Simulation II of Riddles, Kim and Im (2016), weak instruments. Exact
  # solutions: two linear equations for the odds in every group of x1, or zero odds
  tab <- function(n1, n2, m) {
    d <- data.frame(x1 = rep(c("1", "1", "2", "2"), 3), x2 = rep(c("1", "2"), 6),
                    y = rep(c("1", "2", NA), each = 4), w = rep(c(50, 100, 150, 200), 3))
    d[rep(1:12, c(n1, n2, m)), ]
  }
  e <- method_exptilt_categorical(interactions = TRUE)
  f <- expect_no_warning(nmar(y ~ x2 | x1, tab(c(73, 50, 39, 41), c(33, 73, 101, 96), c(94, 77, 60, 63)),
                              e, weights = w))
  expect_equal(f$y_hat[1], 0.541998873, tolerance = 1e-8)
  expect_true(all(is.finite(f$se)))
  expect_warning(g <- nmar(y ~ x2 | x1, tab(c(76, 57, 42, 45), c(40, 70, 104, 97), c(84, 73, 54, 58)), e, weights = w), "Boundary")
  expect_equal(g$y_hat[1], 0.5375, tolerance = 1e-8)
})

test_that("the warning at a boundary says that the share is the smallest possible", {
  parties <- c("Voted_A", "Voted_B", "Other", "Refusal")
  polls <- data.frame(voting[rep(1:8, 4), c("Gender", "Age_group")],
                      vote = rep(c("A", "B", "Other", NA), each = 8), n = unlist(voting[parties]))
  expect_warning(f <- nmar(vote ~ Age_group | Gender, polls, method = "exptilt_categorical", counts = n),
                 "all units of B are estimated to respond. The share of B is the smallest possible")
  # all nonrespondents voted for other parties
  expect_equal(f$y_hat[2L], sum(voting$Voted_B) / sum(voting$Total), tolerance = 1e-10)
  # only in some groups: the share is larger than the smallest possible one
  polls$A <- factor(ifelse(polls$vote == "A", "A", "other"))
  w <- capture_warnings(g <- nmar(A ~ Gender | Age_group, polls, counts = n,
                                  method = method_exptilt_categorical(interactions = TRUE)))
  expect_match(w, "some groups", all = FALSE)
  expect_false(any(grepl("smallest possible", w)))
  expect_gt(g$y_hat[1L], sum(voting$Voted_A) / sum(voting$Total) + 0.01)
})
