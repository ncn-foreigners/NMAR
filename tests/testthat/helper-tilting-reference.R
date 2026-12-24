# Reference implementation of tilting with a logit response model and a normal
# working model for y among respondents. Written for clarity, not speed.
#   type = "mk"  : Morikawa & Kim (2021), sum w (1 - R/pi) g*(x; phi) = 0
#   type = "rki" : Riddles, Kim & Im (2016) mean score, by Gauss-Hermite quadrature
# Copied from the reference code of the 0.2.0 review; used only in tests.
#
# y|x, R=1 ~ N(mu, s2);  P(R=1|x,y) = plogis(v'a + g y);  l = v'a
# Nonrespondents: y|x, R=0 ~ N(mu - g s2, s2)                       (exponential tilt)
# MK optimal function, weights f1 * (1 - pi)/pi^2 = f1 * (e^-eta + e^-2eta):
#   r(x)   = exp(-l - g mu + 1.5 g^2 s2)
#   g*(x)  = (v, mu - g s2) / (1 + r)
#   E*(y|x)= {mu - g s2 + r (mu - 2 g s2)} / (1 + r)
gh_normal <- function(K) { i <- seq_len(K - 1); J <- matrix(0, K, K); J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i)
  e <- eigen(J, symmetric = TRUE); list(x = e$values, w = e$vectors[1, ]^2) }

tilt_ref <- function(data, y, outcome, response = ~1, w = NULL, type = c("mk", "rki"), nodes = 30, start = NULL) {
  type <- match.arg(type); Y <- data[[y]]; R <- !is.na(Y); Y[!R] <- 0
  if (is.null(w)) w <- rep(1, length(Y))
  X <- model.matrix(outcome, data); V <- model.matrix(response, data); q <- ncol(V); N <- sum(w)
  f <- lm.wfit(X[R, , drop = FALSE], Y[R], w[R]); mu <- drop(X %*% f$coefficients); s2 <- sum(w[R] * f$residuals^2) / sum(w[R])
  Z <- cbind(V, Y); gh <- gh_normal(nodes)
  split_par <- function(t) list(l = drop(V %*% t[seq_len(q)]), g = t[[q + 1]])
  U_rki <- function(t) { p <- split_par(t); pr <- plogis(drop(Z %*% t))
    yk <- outer(mu[!R] - p$g * s2, sqrt(s2) * gh$x, "+"); P <- plogis(p$l[!R] + p$g * yk)
    e0 <- drop(P %*% gh$w); e1 <- drop((P * yk) %*% gh$w)
    (colSums((w * (1 - pr) * Z)[R, , drop = FALSE]) - colSums(w[!R] * cbind(e0 * V[!R, , drop = FALSE], e1))) / N }
  gstar <- function(t) { p <- split_par(t); r <- exp(-p$l - p$g * mu + 1.5 * p$g^2 * s2)
    list(G = cbind(V, mu - p$g * s2) / (1 + r), Ey = (mu - p$g * s2 + r * (mu - 2 * p$g * s2)) / (1 + r)) }
  ipw <- function(t) ifelse(R, 1 + exp(-drop(Z %*% t)), 0)
  U_mk <- function(t) colSums(w * (1 - ipw(t)) * gstar(t)$G) / N
  if (is.null(start)) start <- rep(0, q + 1)
  sol <- nleqslv::nleqslv(start, U_rki, control = list(ftol = 1e-10, maxit = 200))
  if (type == "mk") sol <- nleqslv::nleqslv(sol$x, U_mk, control = list(ftol = 1e-10, maxit = 200))
  t <- setNames(sol$x, c(colnames(V), y)); ip <- ipw(t); wt <- w * ip
  p <- split_par(t); Ey <- if (type == "mk") gstar(t)$Ey else mu - p$g * s2          # E*(y|x) or E(y|x, R=0)
  hajek <- sum(wt * Y) / sum(wt)                                                     # weighted mean only
  aug <- if (type == "mk") sum(w * (ip * Y + (1 - ip) * Ey)) / N else (sum(w[R] * Y[R]) + sum(w[!R] * Ey[!R])) / N
  se <- NA_real_
  if (type == "mk" && sol$termcd <= 2) {          # sandwich; estimating f1 does not enter to first order
    psi <- function(v) { u <- v[seq_len(q + 1)]; i <- ipw(u); g <- gstar(u); cbind(w * (1 - i) * g$G, w * (i * Y + (1 - i) * g$Ey - v[[q + 2]])) }
    v0 <- c(t, aug); J <- sapply(seq_along(v0), function(j) { h <- 1e-5 * max(1, abs(v0[j])); a <- b <- v0; a[j] <- a[j] + h; b[j] <- b[j] - h; colSums(psi(a) - psi(b)) / (2 * h) })
    I <- tryCatch(solve(J, t(psi(v0))), error = function(e) NULL); if (!is.null(I)) se <- sqrt(sum(I[q + 2, ]^2)) }
  list(coef = t, mean_weighted = hajek, mean = aug, se = se, converged = sol$termcd <= 2,
       max_weight_share = max(wt[R]) / sum(wt[R]))   # use it for the safeguard: large values mean an extreme solution
}

# y depends on x1 and x2; response depends on y and, through a1, on x1.
# x2 is the instrument and E(y) = 1.
gen_tilt <- function(n, seed, a1 = 0.3) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + 0.5 * x1 + 0.8 * x2 + rnorm(n, 0, 0.8)
  r <- runif(n) < plogis(0.9 + a1 * x1 - 0.5 * y)
  data.frame(y = ifelse(r, y, NA), x1, x2, y0 = y)
}

fit_tilt <- function(formula, data, ..., stopping_threshold = 1e-8) {
  nmar(formula, data = data, engine = exptilt_engine(
    variance_method = "none", stopping_threshold = stopping_threshold, ...
  ))
}
