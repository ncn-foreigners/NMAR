# The means were computed from households.xlsx of issue #79 without R.
test_that("hbsurvey has all households with complete data", {
  expect_identical(class(hbsurvey), "data.frame")
  expect_identical(dim(hbsurvey), c(32451L, 13L))
  expect_false(anyNA(hbsurvey))
  m <- colMeans(hbsurvey[c("d36", "d38", "noper", "income", "expenditure")])
  expect_equal(unname(m), c(65.387846, 2.600783, 3.066013, 2127.432944, 2012.712672),
               tolerance = 1e-6)
})

test_that("the categories of hbsurvey have labels", {
  f <- names(Filter(is.factor, hbsurvey))
  expect_identical(f, c("class", "voi", "bio", "type", "d345", "d347", "d348", "d61"))
  expect_identical(vapply(hbsurvey[f], nlevels, 1L),
                   c(class = 6L, voi = 16L, bio = 8L, type = 6L, d345 = 3L, d347 = 5L,
                     d348 = 2L, d61 = 5L))
  l <- unlist(lapply(hbsurvey[f], levels), use.names = FALSE)
  expect_true(all(grepl("^[0-9]+\\. [A-Za-z0-9-]", l)))
  expect_false(any(grepl("[^ -~]|\\s$|of of", l)))
  expect_identical(levels(hbsurvey$class)[c(1L, 2L, 6L)],
                   c("1. 500T +", "2. 200T - 500T", "6. Rural"))
  # counts of the codes in the file, without the 36 households with missing data
  expect_identical(sum(table(hbsurvey$voi)), 32451L)
  expect_true(all(table(hbsurvey$d347) > 0))
})

test_that("a sample from hbsurvey with simulated nonresponse gives the mean of the population", {
  skip_if_not_installed("survey")
  pop <- transform(hbsurvey, y = log(expenditure), N = nrow(hbsurvey))
  set.seed(1)
  s <- pop[sample(nrow(pop), 2000), ]
  s$y[runif(2000) > plogis(6.5 - 0.8 * s$y)] <- NA
  des <- survey::svydesign(ids = ~1, fpc = ~N, data = s)
  for (e in list(method_calib(), method_exptilt())) {
    f <- nmar(y ~ type + d36 + d61 + noper | noper, des, method = e)
    expect_lt(abs(f$y_hat - mean(pop$y)), 3 * se(f))
    expect_gt(mean(pop$y) - mean(s$y, na.rm = TRUE), 3 * se(f))
  }
})
