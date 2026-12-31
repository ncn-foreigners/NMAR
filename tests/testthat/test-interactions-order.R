# terms() names an interaction in the order in which a formula lists its variables, so both
# sides of `|`, or a formula and the totals, can have different names for the same term:
# x1:x2 and x2:x1.

test_that("the order of the variables in an interaction can differ between both sides", {
  d <- inter_data()
  for (k in names(e <- inter_engines())) {
    r <- fits(list(y ~ x1 * x2 + z | x1 * x2, y ~ x1 * x2 + z | x2 * x1,
                   y ~ x2:x1 + z | x1 * x2, y ~ x2 * x1 + z | x1:x2 + x2 + x1), d, e[[k]])
    for (i in 2:4) {
      expect_same_fit(r[[i]], r[[1L]], paste(k, i))
      expect_identical(r[[i]]$diagnostics$instruments, "z", info = paste(k, i))
    }
    # the response model lists x2 before x1, the left side x1 first
    r <- fits(list(y ~ x1 + z | x2 + x12, y ~ x1 + z | x2 + x1:x2), d, e[[k]])
    expect_same_fit(r[[2L]], r[[1L]], paste(k, "without main effect"))
  }
})

test_that("an interaction in both models is no instrument, whatever the order", {
  d <- inter_data()
  for (k in names(e <- inter_engines())) {
    for (f in list(y ~ x1 * x2 | x1 * x2, y ~ x1 * x2 | x2 * x1, y ~ x2:x1 | x1 * x2)) {
      expect_error(nmar(f, d, method = e[[k]]), "at least one covariate must stand only left",
                   info = k)
    }
    expect_error(nmar(y ~ I(x1 * x2) | x1 * x2, d, method = e[[k]]),
                 "not identified|no covariate outside", info = k)
  }
})

test_that("Heckman's model with interactions", {
  d <- inter_data()
  e <- method_selection("heckman")
  r <- fits(list(y ~ x1 + x2 + x12 | x1 + x2 + x12 + z, y ~ x1 * x2 | x1 * x2 + z,
                 y ~ x1 * x2 | x2 * x1 + z), d, e)
  for (i in 2:3) {
    expect_same_fit(r[[i]], r[[1L]], i)
    expect_identical(r[[i]]$diagnostics$instruments, "z")
  }
  expect_error(nmar(y ~ x1 * x2 | x2 * x1, d, method = e), "only right of `|`", fixed = TRUE)
})

test_that("totals of interactions can have either name", {
  skip_if_not_installed("survey")
  d <- inter_data()
  tot <- colSums(model.matrix(~ x1 * x2 + z, d))
  other <- setNames(tot, sub("x1:x2", "x2:x1", names(tot), fixed = TRUE))
  r <- d[!is.na(d$y), ]
  for (engine in list(function(t) method_calib(totals = t),
                      function(t) method_selection("calibration", totals = t))) {
    a <- nmar(y ~ z | x1 + x2 + x12, r, method = engine(setNames(tot, c(
      "(Intercept)", "x1", "x2", "z", "x12"))))
    for (t in list(tot, other)) {
      for (f in list(y ~ x1 * x2 + z | x1 * x2, y ~ x1 * x2 + z | x2 * x1)) {
        expect_same_fit(nmar(f, r, method = engine(t)), a, names(t)[5L])
      }
    }
  }
  # another survey: its design, or totals with a covariance matrix; svytotal() leaves
  # interactions out
  s <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  s <- update(s, x12 = x1 * x2)
  f <- function(...) nmar(y ~ x1 * x2 + z | x2 * x1, r, method = method_calib(totals = list(...)))
  size <- c("(Intercept)" = sum(d$w))
  t <- survey::svytotal(~ x1 + x2 + z + x12, s)
  ext <- function(n) nmar_totals(setNames(coef(t), n), `dimnames<-`(vcov(t), list(n, n)))
  a <- f(size, ext(c("x1", "x2", "z", "x1:x2")))
  expect_same_fit(f(size, ext(c("x1", "x2", "z", "x2:x1"))), a, "nmar_totals")
  expect_same_fit(f(size, s), a, "design")
  expect_gt(se(a), se(f(c(size, setNames(coef(t), c("x1", "x2", "z", "x1:x2"))))))
  expect_error(f(size, survey::svytotal(~ x1 * x2 + z, s)), "Missing totals: x[12]:x[12]")
  # a known total under the other name is not replaced by the total of the sample
  known <- c("x2:x1" = tot[["x1:x2"]] + 20)
  g <- function(t) nmar(y ~ x1 * x2 + z | x1 * x2, d,
                        method = method_calib(totals = list(t, "sample")))
  expect_same_fit(g(known), g(setNames(known, "x1:x2")), "known and sample")
})

test_that("auxiliary means of interactions can have either name", {
  d <- inter_data()
  m <- colMeans(cbind(x1 = d$x1, x2 = d$x2, z = d$z, "x1:x2" = d$x1 * d$x2))
  V <- crossprod(scale(cbind(d$x1, d$x2, d$z, d$x12), scale = FALSE)) / nrow(d)^2
  fit <- function(n, f) {
    names(m) <- n
    dimnames(V) <- list(n, n)
    lapply(list(m, nmar_totals(m, V)), function(a) {
      nmar(f, d, method = method_el(auxiliary_means = a))
    })
  }
  one <- c("x1", "x2", "z", "x1:x2")
  two <- c("x1", "x2", "z", "x2:x1")
  a <- fit(one, y ~ x1 * x2 + z | x1 * x2)
  expect_gt(se(a[[2L]]), se(a[[1L]]))
  for (f in list(y ~ x1 * x2 + z | x1 * x2, y ~ x1 * x2 + z | x2 * x1)) {
    for (n in list(one, two)) {
      b <- fit(n, f)
      for (i in 1:2) expect_same_fit(b[[i]], a[[i]], paste(n[4L], i))
    }
  }
})

test_that("tools give the same results for x1:x2, x2:x1 and a product column", {
  skip_if_not_installed("survey")
  d <- inter_data()
  forms <- list(y ~ x1 + x2 + x12 + z | x1 + x2 + x12, y ~ x1 * x2 + z | x1 * x2,
                y ~ x1 * x2 + z | x2 * x1)
  new <- transform(d[1:5, ], x1 = 0.5, x12 = 0.5 * x2)
  for (e in list(method_calib(), method_el(), method_exptilt(),
                 method_selection("calibration"))) {
    r <- fits(forms, d, e)
    out <- lapply(r, function(f) {
      s <- function(x) unlist(x, use.names = FALSE)
      v <- list(F = nmar_diagnostics(f)$first_stage$F, weak = s(nmar_weak_ci(f)$mean),
                bias = s(nmar_bias(f)$estimates), resp = s(nmar_bias(f, "response")$estimates),
                se = unname(tail(nmar_replicate(f, seed = 1, B = 5)$se, 1L)))
      if (isTRUE(e$method %in% c("exptilt", "selection"))) {
        v$predict <- unname(predict(f, new))
        v$impute <- nmar_impute(f, M = 1, seed = 1)$y
      }
      v
    })
    for (n in names(out[[1L]])) {
      expect_true(length(out[[1L]][[n]]) > 0 && all(is.finite(out[[1L]][[n]])), info = n)
      for (i in 2:3) {
        expect_equal(out[[i]][[n]], out[[1L]][[n]], tolerance = 1e-4,
                     info = paste(class(e)[1L], n, i))
      }
    }
  }
})
