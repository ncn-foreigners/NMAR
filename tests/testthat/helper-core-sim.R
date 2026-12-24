# Gaussian outcome before nonresponse, logistic response depending on y.
sim_ps <- function(n = 1500, gy = -0.8, seed = 1, link = plogis) {
  set.seed(seed)
  gender <- rbinom(n, 1, 0.3)
  age <- runif(n, 25, 64)
  earners <- 1 + rbinom(n, 2, 0.4)
  hhsize <- pmin(earners + rpois(n, 1.5), 8)
  distB <- rbinom(n, 1, 0.3)
  ly <- 7.3 - 0.12 * gender + 0.02 * age + 0.25 * earners - 0.14 * hhsize +
    0.15 * distB + rnorm(n, 0, sqrt(0.155))
  lin <- -0.2 * gender + 0.1 * hhsize + 0.8 * distB + gy * ly
  g0 <- uniroot(function(a) mean(link(a + lin)) - 0.4, c(-50, 50))$root
  R <- runif(n) < link(g0 + lin)
  df <- data.frame(gender, age, earners, hhsize, distB, ly = ifelse(R, ly, NA))
  mm <- model.matrix(~ gender + age + earners + hhsize + distB,
                     data.frame(gender, age, earners, hhsize, distB))
  list(data = df, ly = ly, R = R, totals = colSums(mm),
       gamma = c(g0, -0.2, 0.1, 0.8, gy))
}

# Outcome model among respondents, logistic response (exponential tilting).
sim_resp <- function(family, n = 4000, gy = -0.5, seed = 1) {
  set.seed(seed)
  v <- rbinom(n, 1, 0.4)
  z <- runif(n, -1.5, 1.5)
  mu <- switch(family, gaussian = 2 + 0.2 * v + 0.7 * z,
               binomial = plogis(-0.3 + 0.3 * v + z),
               poisson = exp(0.6 + 0.1 * v + 0.4 * z),
               Gamma = exp(0.4 + 0.1 * v + 0.4 * z))
  lE <- switch(family, gaussian = -gy * mu + gy^2 * 0.18,
               binomial = log(1 - mu + mu * exp(-gy)),
               poisson = mu * (exp(-gy) - 1), Gamma = -4 * log(1 + gy * mu / 4))
  g0 <- uniroot(function(a) mean(plogis(a + 0.3 * v - lE)) - 0.5, c(-40, 40))$root
  R <- runif(n) < plogis(g0 + 0.3 * v - lE)
  y <- switch(family,
    gaussian = rnorm(n, ifelse(R, mu, mu - gy * 0.36), 0.6),
    binomial = rbinom(n, 1, ifelse(R, mu, plogis(qlogis(mu) - gy))),
    poisson = rpois(n, ifelse(R, mu, mu * exp(-gy))),
    Gamma = rgamma(n, 4, rate = ifelse(R, 4 / mu, 4 / mu + gy)))
  d <- data.frame(v, z, y = ifelse(R, y, NA))
  list(data = d, y = y, R = R, totals = c("(Intercept)" = n, v = sum(v), z = sum(z)),
       gy = gy)
}

f_out <- ly ~ gender + age + earners + hhsize + distB
f_resp <- ~ gender + hhsize + distB
ns <- function(x) get(x, envir = asNamespace("NMAR"))
