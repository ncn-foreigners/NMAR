two_party <- function() {
  v <- voting
  v$Not_A <- v$Voted_B + v$Other
  v$w <- 1:8
  v
}
eng <- function(refusal = "Refusal") exptilt_nonparam_engine(refusal_col = refusal, max_iter = 20000)

test_that("a survey design equals counts multiplied by the weights", {
  skip_on_cran() # slow
  skip_if_not_installed("survey")
  v <- two_party()
  D <- survey::svydesign(ids = ~1, weights = ~w, data = v)
  a <- nmar(Voted_A + Not_A ~ Age_group | Gender, D, eng())
  k <- c("Voted_A", "Not_A", "Refusal")
  u <- v
  u[k] <- v[k] * v$w
  b <- nmar(Voted_A + Not_A ~ Age_group | Gender, u, eng())
  expect_equal(a$data_final[k[1:2]], b$data_final[k[1:2]], tolerance = 1e-6)
  expect_equal(sum(a$data_final[k[1:2]]), sum(u[k]))
})

test_that("unusable input is refused", {
  v <- two_party()
  f <- function(d, formula = Voted_A + Not_A ~ Age_group | Gender, ...) nmar(formula, d, eng(...))
  expect_error(f(v, refusal = "Voted_A"), "used only once: Voted_A")
  bad <- function(col, value) { v[[col]][1] <- value; v }
  expect_error(f(bad("Voted_A", NA)), "^Missing values in: Voted_A\\.")
  expect_error(f(bad("Voted_A", Inf)), "^Infinite values in: Voted_A\\.")
  expect_error(f(bad("Age_group", NA)), "^Missing values in: Age_group\\.")
  expect_error(f(bad("Gender", NA)), "^Missing values in: Gender\\.")
})
