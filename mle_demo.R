# Maximum likelihood estimation (MLE) demo, Normal model
# Base R only. plotly (3D surface) and manipulate (sliders, RStudio) are optional.

## 1. Data ---------------------------------------------------------------
my_data <- NULL          # put your own numeric vector here to use it instead
true_mu <- 50
true_sigma <- 8
set.seed(123)
x <- if (is.null(my_data)) rnorm(100, true_mu, true_sigma) else my_data[!is.na(my_data)]
n <- length(x)

## 2. Log-likelihood, by hand and with dnorm() ---------------------------
# l(mu, sigma) = -n/2*log(2*pi) - n*log(sigma) - sum((x - mu)^2) / (2*sigma^2)
loglik_manual <- function(mu, sigma) {
  -n / 2 * log(2 * pi) - n * log(sigma) - sum((x - mu)^2) / (2 * sigma^2)
}
loglik <- function(mu, sigma) sum(dnorm(x, mu, sigma, log = TRUE))

cat("Check at mu = 45, sigma = 10\n")
cat("  by hand:", loglik_manual(45, 10), "\n")
cat("  dnorm  :", loglik(45, 10), "\n\n")

# Why logs? The raw likelihood is a product of many small numbers
cat("Likelihood    :", prod(dnorm(x, mean(x), sd(x))), "\n")
cat("Log-likelihood:", loglik(mean(x), sd(x)), "\n\n")

# Point-by-point contributions
print(head(data.frame(x = x,
                      density = dnorm(x, mean(x), sd(x)),
                      log_density = dnorm(x, mean(x), sd(x), log = TRUE))))

## 3. Estimate: closed form and numerical --------------------------------
mu_hat <- mean(x)
sigma_hat <- sqrt(mean((x - mu_hat)^2))   # divides by n, unlike sd()

# Optimise log(sigma) so that sigma stays positive
neg_ll <- function(p) -loglik(p[1], exp(p[2]))
fit <- optim(c(median(x), log(mad(x))), neg_ll, method = "BFGS", hessian = TRUE)

se <- sqrt(diag(solve(fit$hessian)))
ci_mu <- fit$par[1] + c(-1.96, 1.96) * se[1]
ci_sigma <- exp(fit$par[2] + c(-1.96, 1.96) * se[2])

cat("\n")
print(data.frame(parameter = c("mu", "sigma"),
                 closed_form = c(mu_hat, sigma_hat),
                 optim = c(fit$par[1], exp(fit$par[2])),
                 lower95 = c(ci_mu[1], ci_sigma[1]),
                 upper95 = c(ci_mu[2], ci_sigma[2])))
cat("Converged:", fit$convergence == 0, "\n")

## 4. Static plots -------------------------------------------------------
mu_grid <- seq(mu_hat - sigma_hat / 2, mu_hat + sigma_hat / 2, length.out = 120)
sigma_grid <- seq(sigma_hat * 0.7, sigma_hat * 1.4, length.out = 120)
ll_mu <- sapply(mu_grid, loglik, sigma = sigma_hat)
ll_grid <- outer(mu_grid, sigma_grid, Vectorize(loglik))

old_par <- par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))

hist(x, freq = FALSE, col = "grey85", border = "white", main = "Data and fitted density")
curve(dnorm(x, mu_hat, sigma_hat), add = TRUE, col = "blue", lwd = 2)
rug(x)

plot(mu_grid, exp(ll_mu - max(ll_mu)), type = "l", lwd = 2,
     xlab = expression(mu), ylab = "L / max(L)", main = "Relative likelihood")
abline(v = mu_hat, col = "red", lty = 2)

plot(mu_grid, ll_mu, type = "l", lwd = 2,
     xlab = expression(mu), ylab = "log L", main = "Log-likelihood")
abline(v = mu_hat, col = "red", lty = 2)

contour(mu_grid, sigma_grid, ll_grid,
        levels = max(ll_grid) - c(0.5, 1, 2, 3, 5, 10, 20),
        labels = c("-0.5", "-1", "-2", "-3", "-5", "-10", "-20"),
        xlab = expression(mu), ylab = expression(sigma),
        main = "Drop from maximum log L")
points(mu_hat, sigma_hat, pch = 19, col = "red")

par(old_par)

## 5. Interactive visuals (optional) -------------------------------------
# 3D surface: drag to rotate, hover for values
if (interactive() && requireNamespace("plotly", quietly = TRUE)) {
  p <- plotly::plot_ly(x = mu_grid, y = sigma_grid, z = t(ll_grid),
                       type = "surface")
  p <- plotly::layout(p, scene = list(xaxis = list(title = "mu"),
                                      yaxis = list(title = "sigma"),
                                      zaxis = list(title = "log L")))
  print(p)
}

# Sliders (RStudio): move mu and sigma and watch log L change
if (interactive() && requireNamespace("manipulate", quietly = TRUE)) {
  manipulate::manipulate(
    {
      hist(x, freq = FALSE, col = "grey85", border = "white",
           main = sprintf("log L = %.2f (maximum %.2f)",
                          loglik(mu, sigma), loglik(mu_hat, sigma_hat)))
      curve(dnorm(x, mu, sigma), add = TRUE, col = "blue", lwd = 2)
    },
    mu = manipulate::slider(min(x), max(x), initial = min(x) + diff(range(x)) / 4),
    sigma = manipulate::slider(sigma_hat / 3, sigma_hat * 3, initial = sigma_hat * 1.5)
  )
}
