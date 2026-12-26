# MLE for several distributions and regression models (base R only)

## Distribution library -------------------------------------------------
# r: simulate, d: density/mass, true: values used to simulate, start: initial guess
# lower/upper: parameter limits
model <- function(type, r, d, true, start, lower, upper)
  list(type = type, r = r, d = d, true = true, start = start, lower = lower, upper = upper)

size <- 10   # binomial number of trials (treated as known)

models <- list(
  normal = model("continuous", function(n, p) rnorm(n, p[1], p[2]),
    function(x, p) dnorm(x, p[1], p[2], log = TRUE),
    c(mean = 50, sd = 8), function(x) c(mean(x), sd(x)), c(-Inf, 1e-6), c(Inf, Inf)),
  exponential = model("continuous", function(n, p) rexp(n, p[1]),
    function(x, p) dexp(x, p[1], log = TRUE),
    c(rate = 0.5), function(x) 1 / mean(x), 1e-6, Inf),
  gamma = model("continuous", function(n, p) rgamma(n, p[1], p[2]),
    function(x, p) dgamma(x, p[1], p[2], log = TRUE),
    c(shape = 3, rate = 0.5), function(x) c(mean(x)^2, mean(x)) / var(x), c(1e-6, 1e-6), c(Inf, Inf)),
  beta = model("continuous", function(n, p) rbeta(n, p[1], p[2]),
    function(x, p) dbeta(x, p[1], p[2], log = TRUE),
    c(shape1 = 2, shape2 = 5), function(x) c(1, 1), c(1e-6, 1e-6), c(Inf, Inf)),
  lognormal = model("continuous", function(n, p) rlnorm(n, p[1], p[2]),
    function(x, p) dlnorm(x, p[1], p[2], log = TRUE),
    c(meanlog = 1, sdlog = 0.5), function(x) c(mean(log(x)), sd(log(x))), c(-Inf, 1e-6), c(Inf, Inf)),
  weibull = model("continuous", function(n, p) rweibull(n, p[1], p[2]),
    function(x, p) dweibull(x, p[1], p[2], log = TRUE),
    c(shape = 1.8, scale = 10), function(x) c(1, mean(x)), c(1e-6, 1e-6), c(Inf, Inf)),
  bernoulli = model("discrete", function(n, p) rbinom(n, 1, p[1]),
    function(x, p) dbinom(x, 1, p[1], log = TRUE),
    c(prob = 0.3), function(x) 0.5, 1e-6, 1 - 1e-6),
  binomial = model("discrete", function(n, p) rbinom(n, size, p[1]),
    function(x, p) dbinom(x, size, p[1], log = TRUE),
    c(prob = 0.4), function(x) 0.5, 1e-6, 1 - 1e-6),
  poisson = model("discrete", function(n, p) rpois(n, p[1]),
    function(x, p) dpois(x, p[1], log = TRUE),
    c(lambda = 4), function(x) mean(x) + 0.1, 1e-6, Inf),
  geometric = model("discrete", function(n, p) rgeom(n, p[1]),
    function(x, p) dgeom(x, p[1], log = TRUE),
    c(prob = 0.25), function(x) 0.5, 1e-6, 1 - 1e-6),
  negbinomial = model("discrete", function(n, p) rnbinom(n, size = p[1], mu = p[2]),
    function(x, p) dnbinom(x, size = p[1], mu = p[2], log = TRUE),
    c(size = 3, mu = 5), function(x) c(1, mean(x) + 0.1), c(1e-6, 1e-6), c(Inf, Inf))
)

## Fit and plot ----------------------------------------------------------
# fit_mle("gamma")                 synthetic data
# fit_mle("poisson", x = counts)   your own data
fit_mle <- function(name, x = NULL, n = 200, plot = TRUE) {
  m <- models[[name]]
  if (is.null(m)) stop("Unknown model. Choose from: ", paste(names(models), collapse = ", "))
  synthetic <- is.null(x)
  if (synthetic) x <- m$r(n, m$true)

  nll <- function(p) {
    v <- -sum(m$d(x, p))
    if (is.finite(v)) v else 1e10
  }
  fit <- optim(m$start(x), nll, method = "L-BFGS-B",
               lower = m$lower, upper = m$upper, hessian = TRUE)
  est <- setNames(fit$par, names(m$true))
  se <- tryCatch(sqrt(diag(solve(fit$hessian))), error = function(e) rep(NA, length(est)))

  table <- data.frame(estimate = est, std_error = se,
                      lower95 = est - 1.96 * se, upper95 = est + 1.96 * se)
  if (synthetic) table$true <- m$true
  cat("\n---", name, "---\n")
  print(signif(table, 4))
  cat("log L =", -fit$value, " AIC =", 2 * fit$value + 2 * length(est),
      " converged:", fit$convergence == 0, "\n")

  if (plot) {
    old <- par(mfrow = c(1, 1 + length(est)), mar = c(4, 4, 3, 1))
    on.exit(par(old))
    if (m$type == "continuous") {
      hist(x, freq = FALSE, col = "grey85", border = "white", main = name)
      g <- seq(min(x), max(x), length.out = 300)
      lines(g, exp(m$d(g, est)), col = "blue", lwd = 2)
    } else {
      k <- min(x):max(x)
      obs <- as.numeric(table(factor(x, levels = k))) / length(x)
      plot(k, obs, type = "h", lwd = 6, col = "grey70", xlab = "x",
           ylab = "Probability", main = name, ylim = c(0, max(obs, exp(m$d(k, est)))))
      points(k, exp(m$d(k, est)), pch = 19, col = "blue")
    }
    # Profile-free slice: vary one parameter, hold the others at their estimates
    for (i in seq_along(est)) {
      half <- if (is.finite(se[i])) 3 * se[i] else abs(est[i]) / 2
      g <- seq(max(m$lower[i], est[i] - half), min(m$upper[i], est[i] + half), length.out = 100)
      ll <- sapply(g, function(v) { p <- est; p[i] <- v; -nll(p) })
      plot(g, ll, type = "l", lwd = 2, xlab = names(est)[i], ylab = "log L",
           main = "Log-likelihood slice")
      abline(v = est[i], col = "red", lty = 2)
    }
  }
  invisible(list(data = x, estimate = est, se = se, logLik = -fit$value,
                 AIC = 2 * fit$value + 2 * length(est)))
}

## Regression models -----------------------------------------------------
fit_regression <- function(type = c("linear", "logistic", "poisson"), n = 200) {
  type <- match.arg(type)
  x <- runif(n, -2, 2)
  eta <- 0.5 + 1.2 * x                      # true intercept and slope
  y <- switch(type,
    linear   = rnorm(n, eta, 1),
    logistic = rbinom(n, 1, plogis(eta)),
    poisson  = rpois(n, exp(eta)))

  nll <- function(p) {
    e <- p[1] + p[2] * x
    -sum(switch(type,
      linear   = dnorm(y, e, exp(p[3]), log = TRUE),
      logistic = dbinom(y, 1, plogis(e), log = TRUE),
      poisson  = dpois(y, exp(e), log = TRUE)))
  }
  start <- if (type == "linear") c(intercept = 0, slope = 0, log_sigma = 0) else c(intercept = 0, slope = 0)
  fit <- optim(start, nll, method = "BFGS", hessian = TRUE)

  cat("\n---", type, "regression ---\n")
  print(signif(data.frame(estimate = fit$par, std_error = sqrt(diag(solve(fit$hessian)))), 4))
  cat("log L =", -fit$value, " converged:", fit$convergence == 0, "\n")

  plot(x, y, pch = 19, col = "grey60", main = paste(type, "regression"))
  inv <- switch(type, linear = identity, logistic = plogis, poisson = exp)
  curve(inv(fit$par[1] + fit$par[2] * x), add = TRUE, col = "blue", lwd = 2)
  invisible(fit)
}

## Run everything --------------------------------------------------------
set.seed(123)
results <- lapply(setNames(names(models), names(models)), fit_mle)
for (t in c("linear", "logistic", "poisson")) fit_regression(t)

# Compare candidate models on the same data (lower AIC is better)
y <- rgamma(300, 3, 0.5)
aic <- sapply(c("exponential", "gamma", "lognormal", "weibull"),
              function(m) fit_mle(m, x = y, plot = FALSE)$AIC)
cat("\nAIC comparison\n")
print(sort(aic))
