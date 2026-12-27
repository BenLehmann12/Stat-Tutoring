###############################################################################
# TIME SERIES MODELLING: FROM SIMPLE TO COMPLEX
# Data: AP0001.txt (hourly air quality and weather)
# Put this script and AP0001.txt in the same folder, set it as the working
# directory, then run section by section.
###############################################################################

## 0. Setup -------------------------------------------------------------------
pkgs <- c("forecast", "ggplot2", "plotly", "dygraphs", "htmlwidgets",
          "zoo", "randomForest", "tseries")
new <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(new)) install.packages(new)
invisible(lapply(pkgs, library, character.only = TRUE))

DATA_FILE <- "AP0001.txt"
TARGET    <- "PM2.5"   # try "PM10", "NO2", "Ozone", "AT" (ambient temperature)
H         <- 7         # forecast horizon in days
EVAL_DAYS <- 364       # length of the validation year and of the test year
REFIT     <- 4         # re-estimate parameters every 4th forecast origin
OUT       <- "outputs"
dir.create(OUT, showWarnings = FALSE)
set.seed(123)

## 1. Read and clean ----------------------------------------------------------
raw <- read.csv(DATA_FILE, check.names = FALSE, na.strings = c("", "NA"))
names(raw) <- sub(" \\(.*\\)$", "", names(raw))     # drop units from names
raw$time <- as.POSIXct(raw$`From Date`, format = "%m/%d/%Y %H:%M", tz = "UTC")
raw$date <- as.Date(raw$time)

vars <- setdiff(names(raw), c("From Date", "To Date", "time", "date"))
miss <- sort(round(100 * colMeans(is.na(raw[vars])), 1), decreasing = TRUE)
print(miss)                                          # % missing per variable
vars <- setdiff(vars, names(miss)[miss > 50])        # BP is ~98% missing

# Daily means; a day needs at least 18 of 24 hours, otherwise it is NA
day_mean <- function(x) if (sum(!is.na(x)) >= 18) mean(x, na.rm = TRUE) else NA
daily <- data.frame(date = sort(unique(raw$date)))
for (v in vars) daily[[v]] <- as.numeric(tapply(raw[[v]], raw$date, day_mean))
if ("RF" %in% vars)                                  # rainfall is a total
  daily$RF <- daily$RF * 24
stopifnot(TARGET %in% vars, all(diff(daily$date) == 1))

y <- daily[[TARGET]]
n <- length(y)
USE_LOG <- all(y > 0, na.rm = TRUE)                  # stabilises the variance
tr  <- function(x) if (USE_LOG) log(x) else x
inv <- function(x) if (USE_LOG) exp(x) else x

## 2. Explore -----------------------------------------------------------------
theme_set(theme_minimal(base_size = 12))
save_plot <- function(p, name) {
  print(p)
  ggsave(file.path(OUT, name), p, width = 11, height = 7, dpi = 130, bg = "white")
}

save_plot(ggplot(daily, aes(date, .data[[TARGET]])) +
  geom_line(colour = "steelblue", na.rm = TRUE) +
  labs(title = paste("Daily mean", TARGET), x = NULL), "01_series.png")

daily$month <- factor(month.abb[as.integer(format(daily$date, "%m"))], month.abb)
daily$year  <- format(daily$date, "%Y")
save_plot(ggplot(daily, aes(month, .data[[TARGET]])) +
  geom_boxplot(fill = "grey85", na.rm = TRUE) +
  labs(title = paste("Annual seasonality of", TARGET), x = NULL), "02_monthly.png")

cm <- cor(daily[vars], use = "pairwise.complete.obs")
cdf <- as.data.frame(as.table(cm))
save_plot(ggplot(cdf, aes(Var1, Var2, fill = Freq)) + geom_tile() +
  geom_text(aes(label = sprintf("%.1f", Freq)), size = 2.5) +
  scale_fill_gradient2(low = "#2166ac", high = "#b2182b", limits = c(-1, 1)) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(title = "Correlation between daily variables", x = NULL, y = NULL,
       fill = "r"), "03_correlation.png")

## 3. Time series diagnostics -------------------------------------------------
test_start <- n - EVAL_DAYS + 1
val_start  <- test_start - EVAL_DAYS

# Diagnostics use only data from BEFORE the validation year
y0 <- ts(as.numeric(na.interp(ts(tr(y[1:(val_start - 1)]), frequency = 7))),
         frequency = 7)

png(file.path(OUT, "04_stl.png"), 1400, 900, res = 130)
plot(stl(ts(as.numeric(y0), frequency = 365), s.window = "periodic"),
     main = "STL decomposition (annual)")
dev.off()

png(file.path(OUT, "05_acf_pacf.png"), 1400, 900, res = 130)
par(mfrow = c(2, 2))
Acf(y0, lag.max = 42, main = "ACF");                Pacf(y0, lag.max = 42, main = "PACF")
Acf(diff(y0), lag.max = 42, main = "ACF, differenced")
Pacf(diff(y0), lag.max = 42, main = "PACF, differenced")
dev.off()

# ADF: null = unit root.  KPSS: null = stationary.  (Opposite nulls!)
print(suppressWarnings(adf.test(y0)))
print(suppressWarnings(kpss.test(y0)))

## 4. Predictors for the multivariate models ----------------------------------
# We do NOT know next week's weather, so only values lagged H days are used.
xvars <- setdiff(intersect(c("WS", "RH", "AT", "SR", "RF"), vars), TARGET)
X <- sapply(daily[xvars], function(v) {
  v <- na.locf(v, na.rm = FALSE)                     # carry the PAST forward
  na.locf(v, fromLast = TRUE)                        # only fills the very start
})
lagk <- function(M, k) M[pmax(seq_len(nrow(M)) - k, 1), , drop = FALSE]
XL <- lagk(X, H)
t_all <- seq_len(n + H)
FOUR <- do.call(cbind, lapply(1:3, function(k)        # annual cycle
  cbind(sin(2 * pi * k * t_all / 365.25), cos(2 * pi * k * t_all / 365.25))))
colnames(FOUR) <- paste0(rep(c("s", "c"), 3), rep(1:3, each = 2))

# Training series as known on day `end` (gaps filled using past data only)
history <- function(end)
  ts(as.numeric(na.interp(ts(tr(y[1:end]), frequency = 7))), frequency = 7)

## 5. Random forest (machine learning on lag features) ------------------------
rf_rows <- function(z, origin, h) {
  data.frame(
    h = h,
    last = z[origin], lag1 = z[origin - 1], lag2 = z[origin - 2],
    same_wd = z[origin + h - 7],
    m7  = sapply(origin, function(i) mean(z[(i - 6):i])),
    m30 = sapply(origin, function(i) mean(z[(i - 29):i])),
    FOUR[origin + h, 1:2, drop = FALSE],
    X[origin, , drop = FALSE])
}
rf_fit <- function(z) {
  d <- do.call(rbind, lapply(1:H, function(h) {
    o <- 30:(length(z) - h)
    cbind(rf_rows(z, o, rep(h, length(o))), target = z[o + h] - z[o])
  }))
  randomForest(target ~ ., data = d, ntree = 200, sampsize = 3000, nodesize = 10)
}

## 6. The models, ordered from simple to complex ------------------------------
# Each entry has fit(z, end) and fc(fit, z, end). `z` = history up to day `end`.
future <- function(end) end + 1:H
xreg_at <- function(i) cbind(XL[pmin(i, n), , drop = FALSE], FOUR[i, ])
xreg_new <- function(end) {                           # lag-H values for t+1..t+H
  cbind(X[end - H + 1:H, , drop = FALSE], FOUR[future(end), ])
}
simple <- function(f) list(fit = function(z, end) NULL,
                           fc = function(m, z, end) as.numeric(f(z)$mean))

# Helpers for the two big families
ets_model <- function(spec, damped = NULL) list(
  fit = function(z, end) ets(z, model = spec, damped = damped),
  fc  = function(m, z, end)
    forecast(ets(z, model = m, use.initial.values = TRUE), H)$mean)
arima_model <- function(...) list(
  fit = function(z, end) auto.arima(z, ...),
  fc  = function(m, z, end) forecast(Arima(z, model = m), H)$mean)
arimax_model <- function(seasonal) list(
  fit = function(z, end) auto.arima(z, xreg = xreg_at(1:end), seasonal = seasonal),
  fc  = function(m, z, end)
    forecast(Arima(z, model = m, xreg = xreg_at(1:end)), xreg = xreg_new(end))$mean)

models <- list(
  # ---- Benchmarks ----
  "01 Mean"           = simple(function(z) meanf(z, H)),
  "02 Naive"          = simple(function(z) naive(z, H)),
  "03 Seasonal naive" = simple(function(z) snaive(z, H)),
  "04 Drift"          = simple(function(z) rwf(z, H, drift = TRUE)),
  "05 Moving average" = simple(function(z) list(mean = rep(mean(tail(z, 7)), H))),

  # ---- Exponential smoothing family: ETS(Error, Trend, Season) ----
  "06 SES"            = ets_model("ANN"),
  "07 Holt linear"    = ets_model("AAN", damped = FALSE),
  "08 Holt damped"    = ets_model("AAN", damped = TRUE),
  "09 Holt-Winters additive" = ets_model("AAA", damped = FALSE),
  "10 Holt-Winters damped"   = ets_model("AAA", damped = TRUE),
  # Multiplicative seasonality is fitted on the ORIGINAL scale, not the log scale
  "11 Holt-Winters multiplicative" = list(
    fit = function(z, end) ets(inv(z), model = "MAM"),
    fc  = function(m, z, end)
      tr(forecast(ets(inv(z), model = m, use.initial.values = TRUE), H)$mean)),
  "12 ETS automatic"  = ets_model("ZZZ"),

  # ---- ARIMA family ----
  "13 AR"       = arima_model(d = 0, max.q = 0, seasonal = FALSE),
  "14 MA"       = arima_model(d = 0, max.p = 0, seasonal = FALSE),
  "15 ARMA"     = arima_model(d = 0, seasonal = FALSE),
  "16 ARIMA"    = arima_model(d = 1, seasonal = FALSE),
  "17 SARIMA"   = arima_model(),
  "18 ARFIMA"   = list(                          # fractional differencing
    fit = function(z, end) arfima(z),
    fc  = function(m, z, end) forecast(arfima(z, model = m), h = H)$mean),
  "19 Harmonic regression" = list(
    fit = function(z, end) auto.arima(z, xreg = FOUR[1:end, ], seasonal = FALSE),
    fc  = function(m, z, end)
      forecast(Arima(z, model = m, xreg = FOUR[1:end, ]),
               xreg = FOUR[future(end), ])$mean),
  "20 ARIMAX"   = arimax_model(seasonal = FALSE),
  "21 SARIMAX"  = list(   # order fixed by hand: an automatic search here is very slow
    fit = function(z, end) Arima(z, order = c(1, 0, 1), seasonal = c(1, 0, 1),
                                 xreg = xreg_at(1:end), method = "CSS-ML"),
    fc  = function(m, z, end)
      forecast(Arima(z, model = m, xreg = xreg_at(1:end)), xreg = xreg_new(end))$mean),

  # ---- Machine learning ----
  "22 Neural net (NNAR)" = list(
    fit = function(z, end) nnetar(z, p = 7, P = 1, size = 6, repeats = 10, xreg = FOUR[1:end, ]),
    fc  = function(m, z, end)
      forecast(nnetar(z, model = m, xreg = FOUR[1:end, ]),
               xreg = FOUR[future(end), ])$mean),
  "23 Random forest" = list(
    fit = function(z, end) rf_fit(as.numeric(z)),
    fc  = function(m, z, end) {
      z <- as.numeric(z)
      z[end] + predict(m, rf_rows(z, rep(end, H), 1:H))
    })
)

## 7. Rolling-origin evaluation -----------------------------------------------
# Stand on day `end`, forecast the next H days, move forward H days, repeat.
origins <- seq(val_start - 1, n - H, by = H)

# Results are cached, so a re-run is quick. Delete outputs/cache after editing a model.
CACHE <- file.path(OUT, "cache", paste(TARGET, H, EVAL_DAYS, REFIT, sep = "_"))
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)

roll <- function(name) {
  cache_file <- file.path(CACHE, paste0(gsub("[^A-Za-z0-9]+", "_", name), ".rds"))
  if (file.exists(cache_file)) return(readRDS(cache_file))
  cat("Running", name, "...\n")
  set.seed(123)
  t0 <- Sys.time()
  m <- models[[name]]
  out <- do.call(rbind, lapply(seq_along(origins), function(k) {
    end <- origins[k]
    z <- history(end)
    if ((k - 1) %% REFIT == 0) fitted_model <<- m$fit(z, end)
    data.frame(model = name, origin = end, h = 1:H, date = daily$date[end + 1:H],
               actual = y[end + 1:H],
               pred = inv(as.numeric(m$fc(fitted_model, z, end))))
  }))
  cat("   took", format(round(Sys.time() - t0, 1)), "\n")
  saveRDS(out, cache_file)
  out
}
fitted_model <- NULL
res <- do.call(rbind, lapply(names(models), roll))
res$period <- ifelse(res$origin < test_start - 1, "validation", "test")

## 8. Metrics -----------------------------------------------------------------
# MASE scale: in-sample error of the one-week seasonal naive forecast
scale_q <- mean(abs(diff(y[1:(val_start - 1)], lag = 7)), na.rm = TRUE)

metrics <- function(d) {
  d <- d[!is.na(d$actual), ]                  # never score filled-in values
  e <- d$actual - d$pred
  data.frame(
    MAE   = mean(abs(e)),
    RMSE  = sqrt(mean(e^2)),
    MAPE  = 100 * mean(abs(e / d$actual)),
    sMAPE = 100 * mean(2 * abs(e) / (abs(d$actual) + abs(d$pred))),
    MASE  = mean(abs(e)) / scale_q,
    Bias  = mean(e),
    R2    = 1 - sum(e^2) / sum((d$actual - mean(d$actual))^2))
}
score <- function(d) do.call(rbind, lapply(split(d, d$model), function(s)
  cbind(model = s$model[1], metrics(s))))

# Ensemble = average of the 3 best models on VALIDATION (test is not peeked at)
val <- score(res[res$period == "validation", ])
top3 <- val$model[order(val$RMSE)][1:3]
ens <- aggregate(pred ~ origin + h + date + period,
                 data = res[res$model %in% top3, ], FUN = mean)
ens$actual <- y[match(ens$date, daily$date)]
ens$model  <- "24 Ensemble (top 3)"
res <- rbind(res, ens[names(res)])

val  <- score(res[res$period == "validation", ])
test <- score(res[res$period == "test", ])
table_all <- merge(val[c("model", "RMSE")], test, by = "model",
                   suffixes = c("_validation", ""))
names(table_all)[names(table_all) == "RMSE"] <- "RMSE_test"
table_all <- table_all[order(table_all$RMSE_validation), ]
rownames(table_all) <- NULL
BEST <- table_all$model[1]

cat("\nEnsemble members:", paste(top3, collapse = " | "), "\n\n")
print(format(table_all, digits = 3), row.names = FALSE)
cat("\nBEST MODEL (chosen on validation):", BEST, "\n")
write.csv(table_all, file.path(OUT, "metrics.csv"), row.names = FALSE)

# Best member of each family, chosen on validation
num <- as.integer(substr(table_all$model, 1, 2))
table_all$family <- as.character(cut(num, c(0, 5, 12, 21, 23, 24),
  c("Benchmark", "Exponential smoothing", "ARIMA", "Machine learning", "Ensemble")))
cat("\nBest of each family:\n")
print(format(table_all[!duplicated(table_all$family),
      c("family", "model", "RMSE_validation", "RMSE_test")], digits = 3),
      row.names = FALSE)

# What did the automatic searches choose? (data before the validation year)
cat("\nFitted specifications:\n")
for (name in names(models)[6:18]) {
  m <- models[[name]]$fit(y0, length(y0))
  spec <- if (inherits(m, "ets")) m$method else
    if (inherits(m, "fracdiff")) sprintf("d = %.2f", m$d) else
    as.character(forecast(m, h = 1)$method)
  cat(sprintf("  %-32s %s\n", name, spec))
}

## 9. Is the winner really better? (Diebold-Mariano, 1-step errors) -----------
one <- function(name) {
  d <- res[res$model == name & res$period == "test" & res$h == 1, ]
  d$actual - d$pred
}
for (other in c(table_all$model[2], "02 Naive", "03 Seasonal naive")) {
  a <- one(BEST); b <- one(other); ok <- complete.cases(a, b)
  p <- dm.test(a[ok], b[ok], h = 1, power = 2)$p.value
  cat(sprintf("DM test, %s vs %s: p = %.4f\n", BEST, other, p))
}

# Residual check of the SARIMA model (Ljung-Box: small p = structure left over)
png(file.path(OUT, "06_residuals.png"), 1400, 900, res = 130)
checkresiduals(auto.arima(y0), lag = 21)
dev.off()

## 10. Static visuals ---------------------------------------------------------
table_all$label <- factor(table_all$model, rev(sort(table_all$model)))
long <- rbind(
  data.frame(label = table_all$label, set = "validation", RMSE = table_all$RMSE_validation),
  data.frame(label = table_all$label, set = "test", RMSE = table_all$RMSE_test))
save_plot(ggplot(long, aes(RMSE, label, fill = set)) +
  geom_col(position = "dodge") +
  labs(title = paste0("RMSE of ", H, "-day forecasts (shorter is better)"),
       y = NULL, fill = NULL), "07_rmse.png")

show <- res[res$period == "test" & res$model %in% c(BEST, "03 Seasonal naive"), ]
act <- daily[test_start:n, ]
save_plot(ggplot() +
  geom_line(data = act, aes(date, .data[[TARGET]], colour = "Actual"), na.rm = TRUE) +
  geom_line(data = show, aes(date, pred, colour = model), linewidth = 0.7) +
  scale_colour_manual(values = setNames(c("grey30", "#d7301f", "#74a9cf"),
                      c("Actual", BEST, "03 Seasonal naive"))) +
  labs(title = "Test year: actual vs forecasts", x = NULL, colour = NULL),
  "08_best_forecast.png")

# Origins are H = 7 days apart, so each horizon always falls on the same weekday.
# Horizon and weekday effects are therefore mixed in this chart.
byh <- do.call(rbind, lapply(1:H, function(k)
  cbind(score(res[res$period == "test" & res$h == k, ]), h = k)))
save_plot(ggplot(byh[byh$model %in% c(table_all$model[1:4], "02 Naive"), ],
                 aes(h, RMSE, colour = model)) +
  geom_line() + geom_point() + scale_x_continuous(breaks = 1:H) +
  labs(title = "Test error by days ahead (each is also one fixed weekday)",
       x = "Days ahead"),
  "09_horizon.png")

## 11. Interactive visuals ----------------------------------------------------
save_html <- function(w, name) {
  f <- file.path(normalizePath(OUT), name)
  saveWidget(w, f, selfcontained = TRUE)
  unlink(sub("\\.html$", "_files", f), recursive = TRUE)   # leftover folder
}

# (a) Zoomable series explorer
z <- zoo(daily[, unique(c(TARGET, "AT"))], daily$date)
save_html(dygraph(z, main = paste("Daily", TARGET, "and temperature")) |>
            dyRangeSelector() |> dyRoller(rollPeriod = 7),
          "interactive_series.html")

# (b) Every model's test forecasts: click legend entries to show or hide
p <- plot_ly() |>
  add_lines(x = act$date, y = act[[TARGET]], name = "Actual",
            line = list(color = "black"))
for (m in sort(unique(res$model))) {
  d <- res[res$model == m & res$period == "test", ]
  p <- add_lines(p, x = d$date, y = d$pred, name = m,
                 visible = if (m == BEST) TRUE else "legendonly")
}
p <- layout(p, title = "Test year forecasts (click the legend)",
            yaxis = list(title = TARGET), hovermode = "x unified")
save_html(p, "interactive_forecasts.html")

# (c) Interactive metric comparison
save_html(plot_ly(long, x = ~RMSE, y = ~label, color = ~set, type = "bar",
                  orientation = "h") |>
            layout(title = "Model comparison", yaxis = list(title = "")),
          "interactive_rmse.html")

cat("\nDone. See the", OUT, "folder.\n")
