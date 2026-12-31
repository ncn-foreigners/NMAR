votes <- function() as.data.frame(NMAR::voting)
vote_cols <- c("Voted_A", "Voted_B", "Other")
fit_np <- function(d, ...) {
  nmar(Voted_A + Voted_B + Other ~ Gender | Age_group, data = d,
       engine = exptilt_nonparam_engine(refusal_col = "Refusal", ...))
}

test_that("completed counts add up to all sampled units, however rows are split (N1)", {
  d <- votes()
  total <- sum(d[c(vote_cols, "Refusal")])
  a <- suppressWarnings(fit_np(d, max_iter = 100))$data_final
  expect_equal(sum(a[vote_cols]), total)

# Split every row 1:3, and add a row without nonrespondents
  k <- c(vote_cols, "Refusal")
  one <- d; one[k] <- d[k] / 4
  three <- d; three[k] <- 3 * d[k] / 4
  b <- suppressWarnings(fit_np(rbind(one, three), max_iter = 100))$data_final
  expect_equal(sum(b[vote_cols]), total)
  expect_equal(b[seq_len(nrow(d)), vote_cols] * 4, a[vote_cols], ignore_attr = TRUE)

  none <- d; none$Refusal[1:2] <- 0
  z <- suppressWarnings(fit_np(none, max_iter = 100))$data_final
  expect_equal(as.numeric(as.matrix(z[1:2, vote_cols])), as.numeric(as.matrix(none[1:2, vote_cols])))
})

test_that("convergence is reported (N2)", {
  skip_on_cran() # slow
  expect_warning(a <- fit_np(votes(), max_iter = 100), "did not converge")
  expect_false(a$converged)
  expect_false(a$fit_stats$converged)
  expect_output(print(a), "Converged: FALSE")

  expect_no_warning(b <- fit_np(votes(), max_iter = 5000))
  expect_true(b$converged)
  expect_output(print(b), "Converged: TRUE")
# At the solution the completed counts reproduce the nonrespondents of each cell
  d <- votes()
  added <- rowSums(b$data_final[vote_cols]) - rowSums(d[vote_cols])
  expect_equal(as.numeric(added), as.numeric(d$Refusal), tolerance = 1e-8)

# Reaching the tolerance in the last allowed iteration counts as converged
  n <- b$fit_stats$iterations
  expect_true(fit_np(votes(), max_iter = n)$converged)
})

test_that("the default number of iterations is enough", {
  skip_on_cran() # slow
  d <- votes()
  d$Not_A <- d$Voted_B + d$Other
  f <- expect_no_warning(nmar(Voted_A + Not_A ~ Age_group | Gender, d,
                              exptilt_nonparam_engine(refusal_col = "Refusal")))
  expect_true(f$converged)
# Exact solution: with two outcomes and two genders the odds of an age group solve two
# linear equations, or one of them is zero
  a <- split(d, d$Age_group)
  exact <- sum(vapply(a, function(g) {
    N <- as.matrix(g[c("Voted_A", "Not_A")])
    ll <- function(O) sum(g$Refusal * log(N %*% O) - N %*% O)
    s <- rbind(solve(N, g$Refusal), c(sum(g$Refusal) / sum(N[, 1]), 0), c(0, sum(g$Refusal) / sum(N[, 2])))
    s <- s[apply(s, 1, min) >= 0, , drop = FALSE]
    O <- s[which.max(apply(s, 1, ll)), ]
    sum(N[, 1]) * (1 + O[1])
  }, 0)) / sum(d$Total)
# The engine stops when the odds change by less than 1e-6
  expect_equal(sum(f$data_final$Voted_A) / sum(d$Total), exact, tolerance = 1e-5)
  expect_equal(exact, 0.5168791, tolerance = 1e-6)
})
