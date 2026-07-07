rm(list = objects())
library(zoo)
library(timeDate)
library(forecast)
library(xts)
library(dygraphs)
library(mgcv)


# ===============================
# PREPROCESSING & DATA FORMATTING
# ===============================

aapl <- read.csv("aapl.csv", header = TRUE)
colnames(aapl) <- c("datetime", "open", "high", "low", "close",
                    "volume", "adjusted")

# convert the datetime column to date format
aapl$datetime <- as.Date(aapl$datetime)

# convert the data frame to xts format
aapl_xts <- xts(aapl[, -1], order.by = aapl$datetime)

# ====================
# DESCRIPTIVE ANALYSIS
# ====================

# plot the lowest and highest price per day using dygraph
dygraph(aapl_xts[, c("low", "high")],
        main = "AAPL : Lowest vs Highest price per day (1990 -)",
        xlab = "Date",
        ylab = "Price (USD)") |>
  dyRangeSelector()

# plot the highest and lowest price per day using plot
plot(aapl_xts$high, col = "red",
     main = "AAPL : Highest vs Lowest price per day",
     xlab = "Time",
     ylab = "Price (USD)")
lines(aapl_xts$low, col = "blue")

# plot the open and close price per day using plot
plot(aapl_xts$close, col = "red",
     main = "AAPL : Open vs Close price per day",
     xlab = "Time",
     ylab = "Price (USD)")
lines(aapl_xts$open, col = "blue")

# plot the adjusted price per day using plot
plot(aapl_xts$adjusted, col = "green",
     main = "AAPL : Adjusted price per day",
     xlab = "Time",
     ylab = "Price (USD)")
lines(aapl_xts$close, col = "red")
lines(aapl_xts$open, col = "blue")

# ===================================
# TREND EXTRACTION: METHOD COMPARISON
# ===================================

price <- aapl_xts$adjusted
n <- nrow(aapl)
t <- 1:n

# --- moving average (200-day window) ---
trend_ma <- rollmean(price, k = 200, fill = NA, align = "right")

# --- local polynomials (LOESS) ---
model_loess <- loess(as.numeric(price) ~ t, span = 0.5, degree = 2)
trend_loess <- xts(fitted(model_loess), order.by = index(aapl_xts))

# --- splines regression (GAM) ---
model_gam <- gam(as.numeric(price) ~ s(t, bs = "ps"), method = "REML")
trend_gam_close <- xts(fitted(model_gam), order.by = index(aapl_xts))

# comparative plot of the trends
plot(price, col = "gray",
     main = "AAPL: Trend Extraction Comparison",
     ylab = "Price (USD)", xlab = "Time")
lines(trend_ma, col = "blue", lwd = 2)
lines(trend_loess, col = "red", lwd = 2)
lines(trend_gam_close, col = "purple", lwd = 2)

# ====================
# RESIDUALS COMPARISON
# ====================

noise_ma <- price - trend_ma
noise_loess <- price - trend_loess
noise_gam_close <- price - trend_gam_close

par(mfrow = c(3, 1), mar = c(3, 4, 2, 1))

plot(noise_ma, col = "blue", main = "Residuals: Moving Average", ylab = "Price")
abline(h = 0, col = "black", lty = 2)

plot(noise_loess, col = "red", main = "Residuals: LOESS", ylab = "Price")
abline(h = 0, col = "black", lty = 2)

plot(noise_gam_close, col = "purple", main = "Residuals: GAM", ylab = "Price")
abline(h = 0, col = "black", lty = 2)

par(mfrow = c(1, 1)) # reset plot

# =================================
# SEASONALITY CHECK (Decomposition)
# =================================

price_ts <- ts(as.numeric(price), frequency = 252, start = c(1990, 1))
decomposition <- stl(price_ts, s.window = "periodic")
plot(decomposition, main = "AAPL adjusted price: STL Decomposition")

# ================================
# ADVANCED ANALYSIS & STATIONARITY
# ================================

# --- GAM to the adjusted price ---
g_adjusted <- gam(as.numeric(price) ~ s(t, bs = "ps"), method = "REML")
trend_adjusted <- xts(fitted(g_adjusted), order.by = index(aapl_xts))

plot(price, col = "gray",
     main = "AAPL: Adjusted Price and GAM Trend",
     ylab = "Price (USD)", xlab = "Time")
lines(trend_adjusted, col = "purple", lwd = 2)

# --- residuals (noise) ---
bruit_adjusted <- price - trend_adjusted

plot(bruit_adjusted, col = "purple",
     main = "AAPL: Residuals of GAM on Adjusted Price",
     ylab = "Price", xlab = "Time")

# --- ACF of the residuals ---
par(mfrow = c(1, 1), mar = c(4.2, 5, 4, 3)) # 1x1 plotting area with margins
acf(as.numeric(bruit_adjusted), main = "ACF of Adjusted Price Residuals",
    na.action = na.pass)

par(mfrow = c(1, 1), mar = c(4.2, 5, 4, 3)) # 1x1 plotting area with margins
acf(as.numeric(diff(bruit_adjusted)), main = "ACF of Differenced Residuals",
    na.action = na.pass)

par(mfrow = c(1, 1)) # reset plot area

# ====================================================
# LOGARITHMIC TRANSFORMATION & STATIONARITY VALIDATION
# ====================================================

# --- logarithmic transformation of the price ---
log_price <- log(as.numeric(price))
log_price_xts <- xts(log_price, order.by = index(aapl_xts))

plot(log_price_xts, main = "AAPL Daily logarithmic prices",
     ylab = "Log prices", xlab = "Data", col = "blue")

# --- differentiation ---
log_returns <- na.omit(diff(log_price)) # log returns = diff(log prices)
log_returns_xts <- xts(log_returns, order.by = index(aapl_xts)[-1])

acf(log_returns, main = "ACF of Logarithmic Returns")

# --- GAM to log returns ---
t_log <- 1:(n - 1) # time index for log returns
model_log <- gam(log_returns ~ s(t_log, bs = "ps"), method = "REML")
trend_log <- xts(fitted(model_log), order.by = index(aapl_xts)[-1])

plot(log_returns_xts,
     main = "AAPL: Log Returns and GAM Trend",
     ylab = "Log Return", xlab = "Time", col = "darkgreen")
lines(trend_log, col = "blue", lwd = 2)

# =================================================
# DATA SELECTION: PIECEWISE LINEAR SPLINES WITH BIC
# =================================================

n_total <- NROW(log_price_xts) # to get the number of rows
horizon <- 15 # number of days to predict (15 trading days = 3 weeks)
n_train_global <- n_total - horizon # number of observations in the training set

price_train_global <- as.numeric(price[1:n_train_global])
t_train_global <- 1:n_train_global

min_segment <- 252 # min number of points in each segment
# 1 year of trading data to avoid overfitting with too many knots
K_max <- 6              # maximum number of knots to test
K_admissible <- 1:K_max # vector of admissible numbers of knots

rss_vec <- rep(NA_real_, K_max)  # vector to store the RSS
bic_vec <- rep(NA_real_, K_max)  # vector to store the BIC
bp_list <- vector("list", K_max) # list to store the breakpoints and models

# helper function: truncated power basis of degree 1
# builds the design matrix for a piecewise linear spline with given knots
build_design_spline <- function(t_vec, knots) {
  design <- cbind(1, t_vec)

  if (length(knots) > 0) {
    for (knot in knots) {
      design <- cbind(design, pmax(t_vec - knot, 0))
    }
  }

  return(design)
}

for (K in K_admissible) {

  # regular knots with at least min_segment points from the boundaries
  knot_min <- min_segment
  knot_max <- n_train_global - min_segment

  if (knot_min >= knot_max) next

  knots <- round(seq(from = knot_min,
                     to = knot_max, length.out = K + 2))[-c(1, K + 2)]
  knots <- unique(knots)

  if (length(knots) != K) next

  X_K <- build_design_spline(t_train_global, knots)
  df_K <- data.frame(y = price_train_global, X_K[, -1, drop = FALSE])
  colnames(df_K) <- c("y", paste0("x", 1:(ncol(df_K) - 1)))

  model_K <- lm(y ~ ., data = df_K)

  rss_vec[K] <- sum(residuals(model_K)^2)

  n_param <- ncol(X_K)
  bic_vec[K] <- n_train_global * log(rss_vec[K] / n_train_global) +
    log(n_train_global) * n_param

  bp_list[[K]] <- list(
    knots = knots,
    model = model_K,
    fitted = fitted(model_K)
  )
}

K_opt <- which.min(bic_vec)
bp_opt <- bp_list[[K_opt]]

last_break <- max(bp_opt$knots, na.rm = TRUE)
start_data <- last_break + 1
break_dates <- index(aapl_xts)[bp_opt$knots]

start_data_returns <- max(1, start_data - 1)

cat("\n===============================\n")
cat("DATA SELECTION WITH SPLINES\n")
cat("===============================\n")
cat("Minimum segment length :", min_segment, "\n")
cat("Optimal number of knots (BIC) :", K_opt, "\n")
cat("start_data index :", start_data, "\n")
cat("start_data date  :", as.character(index(aapl_xts)[start_data]), "\n")
cat("===============================\n\n")

par(mfrow = c(1, 2))

plot(1:K_max, rss_vec, type = "b", pch = 19,
     main = "RSS as a function of K",
     xlab = "Number of knots K",
     ylab = "RSS")

plot(1:K_max, bic_vec, type = "b", pch = 19,
     main = "BIC as a function of K",
     xlab = "Number of knots K",
     ylab = "BIC")
abline(v = K_opt, col = "red", lty = 2)

par(mfrow = c(1, 1))

price_train_xts <- price[1:n_train_global]
trend_breaks <- xts(bp_opt$fitted, order.by = index(price_train_xts))

model_loess_regime <- loess(price_train_global ~ t_train_global,
                            span = 0.5, degree = 2)
trend_loess_regime <- xts(fitted(model_loess_regime),
                          order.by = index(price_train_xts))

plot(price_train_xts, col = "gray",
     main = "AAPL: LOESS trend and piecewise linear spline trend",
     ylab = "Price (USD)", xlab = "Time")
lines(trend_loess_regime, col = "blue", lwd = 2)
lines(trend_breaks, col = "red", lwd = 2)

if (length(break_dates) > 0) {
  abline(v = break_dates, col = "darkgreen", lty = 2, lwd = 2)
}

legend("topleft",
       legend = c("Price", "LOESS trend",
                  "Piecewise linear spline trend", "Knots"),
       col = c("gray", "blue", "red", "darkgreen"),
       lty = c(1, 1, 1, 2),
       lwd = c(1, 2, 2, 2),
       bty = "n")

data_set_project <- log_price_xts[start_data:(n_total - horizon)]

plot(log_price_xts, col = "gray",
     main = "AAPL: Full log price and retained sample",
     ylab = "Log prices", xlab = "Time")
lines(data_set_project, col = "blue", lwd = 2)
abline(v = index(log_price_xts)[start_data], col = "red", lty = 2, lwd = 2)

# ===============================
# EXPONENTIAL SMOOTHING MODELLING
# ===============================

# we use cross-validation so instead of doing a simple "Train/Test" (cutting
# the dataset in two), we create a for loop. We take all the data,
# predict the next 15 days, calculate the error (RMSE). Then we move forward
# by 15 days, retrain, predict 15 days again, etc.

# we look for the best hyperparameters (alpha, beta) that minimize the error
# over the whole period, to then apply them to the last 15 days of Apple stock.

log_price_xts <- log_price_xts[start_data : n_total]
n <- length(log_price_xts)
start_test <- 100
end_test <- n - horizon

# --- HOLT-WINTERS ---

# we create vectors to store the RMSE and the hyperparameters for each iteration

rmse_vec <- numeric(length(seq(start_test, end_test, by = horizon)))
alpha <- numeric(length(seq(start_test, end_test, by = horizon)))
beta <- numeric(length(seq(start_test, end_test, by = horizon)))

k <- 1
for (i in seq(start_test, end_test, by = horizon)) {
  data_set <- log_price_xts[1:i]
  data_val <- log_price_xts[(i + 1) : (i + horizon)]
  fit <- HoltWinters(ts(as.numeric(data_set)), gamma = FALSE,
                     optim.start = c(alpha = 0.2, beta = 0.05, gamma = 0.0))

  pred <- predict(fit, n.ahead = horizon)
  alpha[k] <- fit$alpha
  beta[k] <- fit$beta
  rmse_vec[k] <- sqrt(mean((as.numeric(data_val) - as.numeric(pred))^2))

  k <- k + 1
}

# index of the best hyperparameters (the ones that minimize the RMSE)
best_index <- which.min(rmse_vec)

# application of the best hyperparameters to the prediction set (last 15 days)
data_set <- log_price_xts[start_test:end_test]
prediction_set <- log_price_xts[end_test:n]

best_index <- which.min(rmse_vec)

fit <- HoltWinters(ts(as.numeric(data_set)), gamma = FALSE,
                   alpha = alpha[best_index], beta = beta[best_index])
log_pred <- predict(fit, n.ahead = NROW(prediction_set))
actual_data <- log_price_xts[(n - 252):n]

plot(actual_data, main = "AAPL log prices: Actual data vs HW Prediction",
     ylab = "Log prices",
     xlab = "Time",
     col = "blue")
lines(prediction_set, col = "red")
lines(xts(drop(log_pred), order.by = index(prediction_set)), col = "green")

# price prediction (exponential of the log price prediction)
data_set <- xts(as.numeric(price),
                order.by = index(aapl_xts))[(n_total - 252): n_total]
prediction_set <- xts(as.numeric(price),
                      order.by = index(aapl_xts))[(n_total - horizon):n_total]
price_pred <- exp(log_pred)

plot(data_set, main = "AAPL prices: Actual data set vs HW Prediction",
     ylab = "Prices",
     xlab = "Time",
     col = "blue")
lines(prediction_set, col = "red")
lines(xts(drop(price_pred), order.by = index(prediction_set)), col = "green")

# plot with dygraph
price_pred_xts <- xts(as.numeric(price_pred), order.by = index(prediction_set))

hist_series <- data_set
test_series <- hist_series
test_series[index(test_series) < index(price_pred_xts)[1]] <- NA
fc_series <- hist_series
fc_series[] <- NA
fc_series[index(price_pred_xts)] <- as.numeric(price_pred_xts)

plot_df <- merge(hist_series, test_series, fc_series)
colnames(plot_df) <- c("Historical", "Real (Test)", "Forecast")

dygraph(plot_df,
        main = "AAPL - 1 Year + 15 Day Forecast") |>
  dySeries("Historical", color = "blue") |>
  dySeries("Real (Test)", color = "red") |>
  dySeries("Forecast", color = "green") |>
  dyRangeSelector() |>
  dyAxis("y", label = "Price (USD)") |>
  dyAxis("x", label = "Date")

# --- ETS exponential smoothing ---

rmse_vec_ets <- numeric(length(seq(start_test, end_test, by = horizon)))
method_ets <- character(length(seq(start_test, end_test, by = horizon)))

k <- 1
for (i in seq(start_test, end_test, by = horizon)) {
  data_set <- log_price_xts[start_test:i]
  data_val <- log_price_xts[(i + 1) : (i + 15)]
  fit <- ets(ts(as.numeric(data_set)))

  fc <- forecast::forecast(fit, h = horizon)
  pred <- as.numeric(fc$mean)
  rmse_vec_ets[k] <- sqrt(mean((as.numeric(data_val) - as.numeric(pred))^2))
  method_ets[k] <- fit$method

  k <- k + 1
}

# index of the best method (the one that minimizes the RMSE)
best_index <- which.min(rmse_vec_ets)

# application of the best method to the prediction set (last 15 days)
best_method <- method_ets[best_index]
model_code <- gsub("ETS\\(|\\)", "", best_method)  # enlève ETS( et )
model_code <- gsub(",", "", model_code)            # enlève les virgules

data_set <- log_price_xts[start_test:end_test]
prediction_set <- log_price_xts[end_test:n]
fit <- ets(ts(as.numeric(data_set)), model = model_code)
fc <- forecast::forecast(fit, h = NROW(prediction_set))
pred <- as.numeric(fc$mean)

data_set <- log_price_xts[(n - 252):n]
plot(data_set, main = "AAPL log prices: Actual data vs ETS Prediction",
     ylab = "Log prices",
     xlab = "Time", col = "blue")
lines(prediction_set, col = "red")
lines(xts(drop(pred), order.by = index(prediction_set)), col = "green")

# price prediction (exponential of the log price prediction)
data_set <- xts(as.numeric(price),
                order.by = index(aapl_xts))[(n_total - 252):n_total]
prediction_set <- xts(as.numeric(price),
                      order.by = index(aapl_xts))[(n_total - horizon):n_total]
price_pred <- exp(pred)
plot(data_set, main = "AAPL prices: Actual data vs ETS Prediction",
     ylab = "Prices",
     xlab = "Time", col = "blue")
lines(prediction_set, col = "red")
lines(xts(drop(price_pred), order.by = index(prediction_set)), col = "green")

# plot with dygraph
price_pred_xts <- xts(drop(price_pred), order.by = index(prediction_set))

hist_series <- data_set
test_series <- hist_series
test_series[index(test_series) < index(prediction_set)[1]] <- NA
fc_series <- hist_series
fc_series[] <- NA
fc_series[index(price_pred_xts)] <- as.numeric(price_pred_xts)

plot_df <- merge(hist_series, test_series, fc_series)
colnames(plot_df) <- c("Historical", "Real (Test)", "Forecast")

dygraph(plot_df,
        main = "AAPL - 1 Year + 15 Day Forecast") |>
  dySeries("Historical", color = "blue") |>
  dySeries("Real (Test)", color = "red") |>
  dySeries("Forecast", color = "green") |>
  dyRangeSelector() |>
  dyAxis("y", label = "Price (USD)") |>
  dyAxis("x", label = "Date")

# ===================
# AUTO ARIMA MODELING
# ===================

rmse_vec_arima <- numeric(length(seq(start_test, end_test, by = horizon)))
model_orders <- character(length(seq(start_test, end_test, by = horizon)))

k <- 1
for (i in seq(start_test, end_test, by = horizon)) {
  data_set <- log_price_xts[start_test:i]
  data_val <- log_price_xts[(i + 1) : (i + horizon)]

  # auto.arima() automatically finds the best (p,d,q) based on AIC/BIC
  fit <- auto.arima(ts(as.numeric(data_set)))

  fc <- forecast::forecast(fit, h = horizon)
  pred <- as.numeric(fc$mean)

  rmse_vec_arima[k] <- sqrt(mean((as.numeric(data_val) - as.numeric(pred))^2))
  model_orders[k] <- as.character(fit)

  k <- k + 1
}

# application of the best ARIMA model to the prediction set (last 15 days)

# index of the best ARIMA model (the one that minimizes the RMSE)
best_index_arima <- which.min(rmse_vec_arima)
cat("\nBest ARIMA model during CV:", model_orders[best_index_arima], "\n")

# preparation of the data for the final ARIMA prediction
data_set <- log_price_xts[start_test:end_test]
prediction_set <- log_price_xts[end_test:n]

# train the final ARIMA model on the last training window
fit_arima_final <- auto.arima(ts(as.numeric(data_set)))
fc_arima <- forecast::forecast(fit_arima_final, h = NROW(prediction_set))
pred_arima <- as.numeric(fc_arima$mean)

# ARIMA prediction on the log prices
data_plot <- log_price_xts[(n - 252):n]
plot(data_plot, main = "AAPL log prices: Actual data vs ARIMA Prediction",
     ylab = "Log prices", xlab = "Time", col = "blue")
lines(prediction_set, col = "red")
lines(xts(drop(pred_arima), order.by = index(prediction_set)), col = "green")

# ARIMA prediction on the actual prices
data_plot_price <- xts(as.numeric(price),
                       order.by = index(aapl_xts))[(n_total - 252):n_total]
prediction_set_price <- xts(as.numeric(price),
                            order.by = index(aapl_xts))[(n_total - horizon):n_total]
price_pred_arima <- exp(pred_arima)

plot(data_plot_price, main = "AAPL prices: Actual data vs ARIMA Prediction",
     ylab = "Prices", xlab = "Time", col = "blue")
lines(prediction_set_price, col = "red")
lines(xts(drop(price_pred_arima), order.by = index(prediction_set_price)),
      col = "green")

# ===================
# METHODS COMPARAISON
# ===================

# --- compare the performance (RMSE) ---
cat("--- MODEL COMPARISON (AVERAGE RMSE) ---\n\n")
cat("Holt-Winters :", mean(rmse_vec), "\n\n")
cat("ETS          :", mean(rmse_vec_ets), "\n\n")
cat("ARIMA        :", mean(rmse_vec_arima), "\n\n")
cat("---------------------------------------\n\n")

# ================================================
# COMPARAISON WITH PROCESSUS ARMA WITH LOG RETURNS
# ================================================

log_returns <- na.omit(diff(log(as.numeric(price))))
log_returns <- as.numeric(log_returns[start_data_returns:length(log_returns)])
log_returns_xts <- xts(log_returns, order.by = tail(index(log_price_xts), length(log_returns)))

matrice_rmse <- matrix(data = NA, nrow = 2, ncol = 2)
steps <- seq(start_test, end_test, by = horizon)

for (p in c(1, 2)){
  for (q in c(1, 2)){
    cat("En train de tester p =", p, " q =", q, "\n")
    error <- numeric(length = length(steps))
    idx <- 1

    for (k in steps){
      data_set <- as.numeric(log_returns[1:k]) 

      model_arima_log_returns <- tryCatch(
        arima(data_set, order = c(p, 0, q)),
        error = function(e) NULL
      )

      if (is.null(model_arima_log_returns)) { idx <- idx + 1; next }

      pred_return <- predict(model_arima_log_returns, n.ahead = 1)

      error[idx] <- as.numeric(pred_return$pred) - log_returns[k + 1]
      idx <- idx + 1
    }
    matrice_rmse[p, q] <- sqrt(mean(error^2, na.rm = TRUE))
  }
}

min_value <- min(matrice_rmse, na.rm = TRUE)
index_min <- which(matrice_rmse == min_value, arr.ind = TRUE)
p_opt <- index_min[1]
q_opt <- index_min[2]
cat("Meilleur modèle ARMA : p =", p_opt, "q =", q_opt, "\n")

pred_return <- numeric(length = horizon)
data_set <- as.numeric(log_returns[1 : end_test])

for (k in 1:horizon){
  model <- tryCatch(
    arima(data_set, order = c(p_opt, 0, q_opt)),
    error = function(e) NULL
  )
  
  if (is.null(model)) {
    val <- if(k == 1) 0 else pred_return[k-1] 
  } else {
    pred_return_value <- predict(model, n.ahead = 1)
    val <- as.numeric(pred_return_value$pred) 
  }
  
  pred_return[k] <- val
  data_set <- c(data_set, val) 
}

dates_pred <- index(log_returns_xts)[(end_test + 1) : (end_test + horizon)]
pred_return_xts <- xts(pred_return, order.by = dates_pred)

plot(tail(log_returns_xts, 252), 
     main = "Prédiction des log returns avec modèle ARMA",
     xlab = "Date", ylab = "Log returns", col = "black")
lines(log_returns_xts[dates_pred], col = "blue")
lines(pred_return_xts, col = "red")

hist_series <- tail(log_returns_xts[1:end_test], 252) 
test_series <- log_returns_xts[dates_pred]
fc_series <- pred_return_xts

plot_df <- merge(hist_series, test_series, fc_series)
colnames(plot_df) <- c("Historical", "Real (Test)", "Forecast")

dygraph(plot_df, main = "AAPL - 15 Day Forecast (Log Returns ARMA)") |>
  dySeries("Historical", color = "blue") |>
  dySeries("Real (Test)", color = "red") |>
  dySeries("Forecast", color = "green") |>
  dyRangeSelector()

data_plot <- tail(price[1:(start_data + end_test - 1)], 252) 
data_pred <- price[(start_data + end_test) : (start_data + end_test + horizon - 1)]

P0 <- as.numeric(last(data_plot))
pred_exp <- P0 * exp(cumsum(pred_return_xts))

plot(data_plot, main = "AAPL : Plot of actual prices vs ARMA Prediction",
     ylab = "Prices (USD)", xlab = "Time", col = "blue", 
     xlim = range(index(data_plot), index(data_pred)),
     ylim = range(data_plot, data_pred, pred_exp))
lines(data_pred, col = "red", lty = 2)
lines(pred_exp, col = "green", lwd = 2)

# ==============
# GARCH MODELING
# ==============

library(rugarch)

matrice_qlike <- matrix(NA_real_, nrow = 2, ncol = 2)
steps <- seq(start_test, end_test, by = horizon)

for (a in c(1, 2)) {
  for (b in c(1, 2)) {
    model <- ugarchspec(
      variance.model = list(model = "sGARCH", garchOrder = c(a, b)),
      mean.model = list(armaOrder = c(p_opt, q_opt), include.mean = TRUE),
      distribution.model = "std"
    )

    mu <- rep(NA_real_, length(steps))
    sigma <- rep(NA_real_, length(steps))
    data_train <- rep(NA_real_, length(steps))

    idx <- 1
    for (k in steps) {
      cat("Testing sGARCH a =", a, " b =", b, " step =", k, "/", end_test, "\r")
      data_set <- na.omit(as.numeric(log_returns[1:k]))
      data_train[idx] <- as.numeric(log_returns[k + 1])

      fit <- tryCatch(ugarchfit(spec = model, data = data_set, solver = "hybrid"),
                      error = function(e) NULL, warning = function(w) NULL)
      if (is.null(fit)) { idx <- idx + 1; next }

      pred <- tryCatch(ugarchforecast(fit, n.ahead = 1),
                       error = function(e) NULL)
      if (is.null(pred)) { idx <- idx + 1; next }

      mu[idx] <- as.numeric(fitted(pred))[1]
      sigma[idx] <- as.numeric(sigma(pred))[1]
      idx <- idx + 1
    }

    ok <- is.finite(sigma) & sigma > 0 & is.finite(data_train)
    matrice_qlike[a, b] <- mean(log(sigma[ok]^2) + (data_train[ok]^2) / (sigma[ok]^2))
  }
}
cat("\n")

min_value <- min(matrice_qlike, na.rm = TRUE)
index_min <- which(matrice_qlike == min_value, arr.ind = TRUE)

a_opt <- index_min[1]
b_opt <- index_min[2]

data_set <- log_returns[1:end_test]
data_pred <- log_returns[end_test : (n - 1)]

mu_pred <- numeric(length = n - end_test - 1)
sigma_pred <- numeric(length = n - end_test - 1)

model <- ugarchspec(variance.model = list(model = "sGARCH",
                                          garchOrder = c(a_opt, b_opt)),
                    mean.model = list(armaOrder = c(p_opt, q_opt),
                                      include.mean = TRUE),
                    distribution.model = "std")

for (k in 1 : horizon){
  fit <- ugarchfit(spec = model, data = data_set)
  pred <- ugarchforecast(fit, n.ahead = 1)
  mu_pred[k] <- fitted(pred)
  sigma_pred[k] <- sigma(pred)
  data_set <- c(data_set, mu_pred[k])
}

data_pred_xts <- xts(data_pred, 
                     order.by = index(log_price_xts[end_test :(n - 1)]))
pred <- mu_pred
q <- qt(0.90, df = coef(fit)["shape"]) # quantile 80% Student
pred_upper <- mu_pred + q * sigma_pred
pred_lower <- mu_pred - q * sigma_pred

pred_band_xts <- xts(
  cbind(pred_lower, pred, pred_upper),
  order.by = index(data_pred_xts)
)
colnames(pred_band_xts) <- c("Lower90", "Forecast", "Upper90")

plot(log_returns_xts[(n - 252) : (n - 1)], col = "black",
     main = "forecasting of log_returns using garch model with uncertainty bands
     ", ylab = "log returns", xlab = "date")
lines(data_pred_xts, col = "red")
lines(pred_band_xts$Forecast, col = "blue")
lines(pred_band_xts$Lower90, col = "blue", lty = 2)
lines(pred_band_xts$Upper90, col = "blue", lty = 2)

price_xts <- xts(as.numeric(price), order.by = index(aapl_xts))

t0 <- index(pred_band_xts)[1] - 1
P0 <- as.numeric(last(price_xts[index(price_xts) < index(pred_band_xts)[1]]))

cum_mu    <- cumsum(as.numeric(pred_band_xts$Forecast))
cum_lower <- cumsum(as.numeric(pred_band_xts$Lower90))
cum_upper <- cumsum(as.numeric(pred_band_xts$Upper90))

price_forecast <- P0 * exp(cum_mu)
price_lower90  <- P0 * exp(cum_lower)
price_upper90  <- P0 * exp(cum_upper)

price_band_xts <- xts(
  cbind(price_lower90, price_forecast, price_upper90),
  order.by = index(pred_band_xts)
)
colnames(price_band_xts) <- c("Lower90", "Forecast", "Upper90")

historical_xts <- actual_prices
historical_xts[index(historical_xts) >= index(price_band_xts)[1]] <- NA
real_test_xts <- actual_prices
real_test_xts[index(real_test_xts) < index(price_band_xts)[1]] <- NA

plot_df <- merge(historical_xts, real_test_xts, price_band_xts)
colnames(plot_df)[1:2] <- c("Historical", "Real")

dygraph(plot_df,
        main = "AAPL - GARCH price forecast with 90% uncertainty band") |>
  dySeries("Historical", color = "blue") |>
  dySeries("Real", color = "red", strokePattern = "dashed") |>
  dySeries("Forecast", color = "green") |>
  dySeries("Lower90", color = "green") |>
  dySeries("Upper90", color = "green") |>
  dyRangeSelector() |>
  dyAxis("y", label = "Price (USD)") |>
  dyAxis("x", label = "Date")

# ============================
# GARCH MONTE CARLO SIMULATION
# ============================

M <- 500

sim <- ugarchsim(fit, n.sim = horizon, m.sim = M, startMethod = "sample")
r_sim <- fitted(sim) # matrix H x M (simulated log_returns)

logP_sim <- apply(r_sim, 2, cumsum)

# simulated prices
P_sim <- P0 * exp(logP_sim)
q_low  <- apply(P_sim, 1, quantile, probs = 0.05)
q_med  <- apply(P_sim, 1, quantile, probs = 0.50)
q_high <- apply(P_sim, 1, quantile, probs = 0.95)

dates_future <- index(pred_band_xts)
price_band_xts <- xts(cbind(q_low, q_med, q_high), order.by = dates_future)
colnames(price_band_xts) <- c("Lower90", "Forecast", "Upper90")

# draw a random path
path_id <- sample(1:M, 1)
random_path <- P_sim[, path_id]

random_path_xts <- xts(random_path, order.by = dates_future)
colnames(random_path_xts) <- "RandomPath"

# typical trajectory (volatility close to the mean)
vol_paths <- apply(P_sim, 2, sd, na.rm = TRUE)
path_id_typ <- which.min(abs(vol_paths - mean(vol_paths, na.rm = TRUE)))
typical_path <- P_sim[, path_id_typ]

typical_path_xts <- xts(typical_path, order.by = dates_future)
colnames(typical_path_xts) <- "TypicalPath"

actual_prices <- price_xts[(NROW(price_xts) - 252):NROW(price_xts)]

historical_xts <- actual_prices
historical_xts[index(historical_xts) >= dates_future[1]] <- NA

real_test_xts <- actual_prices
real_test_xts[index(real_test_xts) < dates_future[1]] <- NA

plot_df <- merge(historical_xts, real_test_xts, price_band_xts,
                 random_path_xts, typical_path_xts)
colnames(plot_df)[1:2] <- c("Historical", "Real")

dygraph(plot_df, main = "AAPL - GARCH Monte Carlo Price Forecast (90% band)") |>
  dySeries("Historical", color = "blue") |>
  dySeries("Real", color = "red", strokePattern = "dashed") |>
  dySeries("Forecast", color = "green") |>
  dySeries("RandomPath", color = "purple") |>
  dySeries("TypicalPath", color = "orange") |>
  dyRangeSelector() |>
  dyAxis("y", label = "Price (USD)") |>
  dyAxis("x", label = "Date")

# ==================
# GJR-GARCH MODELING
# ==================

matrice_qlike_gjr <- matrix(NA_real_, nrow = 2, ncol = 2)
steps <- seq(start_test, end_test, by = horizon)

for (a in c(1, 2)) {
  for (b in c(1, 2)) {
    model <- ugarchspec(
      variance.model = list(model = "gjrGARCH", garchOrder = c(a, b)),
      mean.model = list(armaOrder = c(p_opt, q_opt), include.mean = TRUE),
      distribution.model = "std"
    )

    mu <- rep(NA_real_, length(steps))
    sigma <- rep(NA_real_, length(steps))
    data_train <- rep(NA_real_, length(steps))
    
    idx <- 1
    for (k in steps) {
      cat("Testing GJR-GARCH a =", a, " b =", b, " step =", k, "/", end_test, "\r")
      data_set <- na.omit(as.numeric(log_returns[1:k]))
      data_train[idx] <- as.numeric(log_returns[k + 1])

      fit <- tryCatch(ugarchfit(spec = model, data = data_set, solver = "hybrid"),
                      error = function(e) NULL, warning = function(w) NULL)
      if (is.null(fit)) { idx <- idx + 1; next }

      pred <- tryCatch(ugarchforecast(fit, n.ahead = 1),
                       error = function(e) NULL)
      if (is.null(pred)) { idx <- idx + 1; next }

      mu[idx] <- as.numeric(fitted(pred))[1]
      sigma[idx] <- as.numeric(sigma(pred))[1]
      idx <- idx + 1
    }

    ok <- is.finite(sigma) & sigma > 0 & is.finite(data_train)
    matrice_qlike_gjr[a, b] <- mean(log(sigma[ok]^2) + (data_train[ok]^2) / (sigma[ok]^2))
  }
}
cat("\n")

min_value <- min(matrice_qlike_gjr, na.rm = TRUE)
index_min <- which(matrice_qlike_gjr == min_value, arr.ind = TRUE)

a_opt <- index_min[1]
b_opt <- index_min[2]

data_set <- log_returns[1 : end_test]
data_pred <- log_returns[(end_test) : (n - 1)]

mu_pred <- numeric(length = horizon)
sigma_pred <- numeric(length = horizon)

model <- ugarchspec(variance.model <- list(model = "gjrGARCH",
                                           garchOrder = c(a_opt, b_opt)),
                    mean.model = list(armaOrder = c(p_opt, q_opt),
                                      include.mean = TRUE),
                    distribution.model = "std")

for (k in 1 : horizon){
  fit <- ugarchfit(spec = model, data = data_set)
  pred <- ugarchforecast(fit, n.ahead = 1)
  mu_pred[k] <- fitted(pred)
  sigma_pred[k] <- sigma(pred)
  data_set <- c(data_set, mu_pred[k])
}

data_pred_xts <- xts(data_pred,
                     order.by = index(log_returns_xts[(end_test) : (n - 1)]))

pred <- mu_pred
q <- qt(0.90, df = coef(fit)["shape"]) # quantile 80% Student
pred_upper <- mu_pred + q * sigma_pred
pred_lower <- mu_pred - q * sigma_pred

pred_band_xts <- xts(
  cbind(pred_lower, pred, pred_upper),
  order.by = index(data_pred_xts)
)
colnames(pred_band_xts) <- c("Lower90", "Forecast", "Upper90")

plot(log_returns_xts[(n - 252) : (n - 1)], col = "black",
     main = "forecasting of log_returns using garch model with uncertainty bands
     ", ylab = "log returns", xlab = "date")

lines(data_pred_xts, col = "red")
lines(pred_band_xts$Forecast, col = "blue")
lines(pred_band_xts$Lower90, col = "blue", lty = 2)
lines(pred_band_xts$Upper90, col = "blue", lty = 2)

t0 <- index(pred_band_xts)[1] - 1
P0 <- as.numeric(last(price_xts[index(price_xts) < index(pred_band_xts)[1]]))

cum_mu    <- cumsum(as.numeric(pred_band_xts$Forecast))
cum_lower <- cumsum(as.numeric(pred_band_xts$Lower90))
cum_upper <- cumsum(as.numeric(pred_band_xts$Upper90))

price_forecast <- P0 * exp(cum_mu)
price_lower90  <- P0 * exp(cum_lower)
price_upper90  <- P0 * exp(cum_upper)

price_band_xts <- xts(
  cbind(price_lower90, price_forecast, price_upper90),
  order.by = index(pred_band_xts)
)
colnames(price_band_xts) <- c("Lower90", "Forecast", "Upper90")

actual_prices <- price_xts[(n_total-252):n_total]
historical_xts <- actual_prices
historical_xts[index(historical_xts) >= index(price_band_xts)[1]] <- NA
real_test_xts <- actual_prices
real_test_xts[index(real_test_xts) < index(price_band_xts)[1]] <- NA

plot_df <- merge(historical_xts, real_test_xts, price_band_xts)
colnames(plot_df)[1:2] <- c("Historical", "Real")

dygraph(plot_df,
        main = "AAPL - gjrGARCH price forecast with 90% uncertainty band") |>
  dySeries("Historical", color = "blue") |>
  dySeries("Real", color = "red", strokePattern = "dashed") |>
  dySeries("Forecast", color = "green") |>
  dySeries("Lower90", color = "green") |>
  dySeries("Upper90", color = "green") |>
  dyRangeSelector() |>
  dyAxis("y", label = "Price (USD)") |>
  dyAxis("x", label = "Date")

# =================================
# GJR-GARCH MONTE CARLO SIMULATION
# =================================

sim <- ugarchsim(fit, n.sim = horizon, m.sim = M, startMethod = "sample")
r_sim <- fitted(sim)   # matrix H x M (simulated log_returns)
logP_sim <- apply(r_sim, 2, cumsum)

#simulated prices
P_sim <- P0 * exp(logP_sim)
q_low  <- apply(P_sim, 1, quantile, probs = 0.05)
q_med  <- apply(P_sim, 1, quantile, probs = 0.50)
q_high <- apply(P_sim, 1, quantile, probs = 0.95)
dates_future <- index(pred_band_xts)
price_band_xts <- xts(cbind(q_low, q_med, q_high), order.by = dates_future)
colnames(price_band_xts) <- c("Lower90", "Forecast", "Upper90")

# draw a random path
path_id <- sample(1:M, 1)
random_path <- P_sim[, path_id]

random_path_xts <- xts(random_path, order.by = dates_future)
colnames(random_path_xts) <- "RandomPath"

# typical trajectory (volatility close to the mean)
vol_paths <- apply(P_sim, 2, sd, na.rm = TRUE)
path_id_typ <- which.min(abs(vol_paths - mean(vol_paths, na.rm = TRUE)))
typical_path <- P_sim[, path_id_typ]

typical_path_xts <- xts(typical_path, order.by = dates_future)
colnames(typical_path_xts) <- "TypicalPath"

historical_xts <- actual_prices
historical_xts[index(historical_xts) >= dates_future[1]] <- NA

real_test_xts <- actual_prices
real_test_xts[index(real_test_xts) < dates_future[1]] <- NA

plot_df <- merge(historical_xts, real_test_xts, price_band_xts,
                 random_path_xts, typical_path_xts)
colnames(plot_df)[1:2] <- c("Historical", "Real")

dygraph(plot_df, main = "AAPL - GJR-GARCH Monte Carlo Price Forecast (90% band)") |>
  dySeries("Historical", color = "blue") |>
  dySeries("Real", color = "red", strokePattern = "dashed") |>
  dySeries("Forecast", color = "green") |>
  dySeries("RandomPath", color = "purple") |>
  dySeries("TypicalPath", color = "orange") |>
  dyRangeSelector() |>
  dyAxis("y", label = "Price (USD)") |>
  dyAxis("x", label = "Date")

# =========================================================
# GJR-GARCH WITH EXOGENOUS VARIABLES (CLEAN ALIGNED SAMPLE)
# =========================================================

library(quantmod)

# common aligned sample: AAPL returns, SPY returns, VIX level
getSymbols(c("SPY", "^VIX"), src = "yahoo", auto.assign = TRUE)

ret_SPY_raw <- diff(log(Ad(SPY)))
VIX_raw <- Cl(VIX)

exo_all <- na.omit(merge(log_returns_xts, ret_SPY_raw, VIX_raw))
colnames(exo_all) <- c("ret_AAPL", "ret_SPY", "VIX")

log_returns_xts_exo <- exo_all$ret_AAPL
X_full_xts <- exo_all[, c("ret_SPY", "VIX")]
X_full <- as.matrix(X_full_xts)

n_exo <- NROW(log_returns_xts_exo)
start_test_exo <- 100
end_test_exo <- n_exo - horizon

data_set <- as.numeric(log_returns_xts_exo[1:end_test_exo])
data_exo_set <- as.matrix(X_full_xts[1:end_test_exo, , drop = FALSE])

data_pred_xts_exo <- log_returns_xts_exo[(end_test_exo + 1):(end_test_exo + horizon)]

mu_pred <- numeric(length = horizon)
sigma_pred <- numeric(length = horizon)
shape_pred <- numeric(length = horizon)

for (k in 1:horizon) {

  cat("Rolling step =", k, "\n")

  model_x <- ugarchspec(variance.model = list(model = "gjrGARCH",
                                              garchOrder = c(a_opt, b_opt)),
                        mean.model = list(armaOrder = c(p_opt, q_opt),
                                          include.mean = TRUE,
                                          external.regressors = data_exo_set),
                        distribution.model = "std")

  fit <- ugarchfit(spec = model_x, data = data_set)

  x <- matrix(as.numeric(X_full_xts[end_test_exo + k - 1, ]), nrow = 1)

  pred_k <- ugarchforecast(fit, n.ahead = 1,
                           external.forecasts = list(mregfor = x))

  mu_pred[k] <- as.numeric(fitted(pred_k))
  sigma_pred[k] <- as.numeric(sigma(pred_k))
  shape_pred[k] <- as.numeric(coef(fit)["shape"])

  y_next_real <- as.numeric(log_returns_xts_exo[end_test_exo + k])

  data_set <- c(data_set, y_next_real)
  data_exo_set <- rbind(data_exo_set, x)
}

pred <- mu_pred

q05 <- rugarch::qdist("std", p = 0.05, shape = shape_pred)
q95 <- rugarch::qdist("std", p = 0.95, shape = shape_pred)

pred_lower <- mu_pred + q05 * sigma_pred
pred_upper <- mu_pred + q95 * sigma_pred

pred_band_xts <- xts(
  cbind(pred_lower, pred, pred_upper),
  order.by = index(data_pred_xts_exo)
)
colnames(pred_band_xts) <- c("Lower90", "Forecast", "Upper90")

plot(log_returns_xts_exo[(n_exo - 252 + 1):n_exo], col = "black",
     main = "forecasting of log_returns using gjrGARCH + exogenous variables",
     ylab = "log returns", xlab = "date")

lines(data_pred_xts_exo, col = "red")
lines(pred_band_xts$Forecast, col = "blue")
lines(pred_band_xts$Lower90, col = "blue", lty = 2)
lines(pred_band_xts$Upper90, col = "blue", lty = 2)


price_exo_xts <- price[index(price) %in% index(log_returns_xts_exo)]
price_exo_xts <- price_exo_xts[order(index(price_exo_xts))]

P0 <- as.numeric(last(price_exo_xts[index(price_exo_xts) < index(pred_band_xts)[1]]))

cum_mu <- cumsum(as.numeric(pred_band_xts$Forecast))
cum_lower <- cumsum(as.numeric(pred_band_xts$Lower90))
cum_upper <- cumsum(as.numeric(pred_band_xts$Upper90))

price_forecast <- P0 * exp(cum_mu)
price_lower90 <- P0 * exp(cum_lower)
price_upper90 <- P0 * exp(cum_upper)

price_band_xts <- xts(
  cbind(price_lower90, price_forecast, price_upper90),
  order.by = index(pred_band_xts)
)
colnames(price_band_xts) <- c("Lower90", "Forecast", "Upper90")

actual_prices <- price_exo_xts[(NROW(price_exo_xts) - 252 + 1):NROW(price_exo_xts)]

historical_xts <- actual_prices
historical_xts[index(historical_xts) >= index(price_band_xts)[1]] <- NA

real_test_xts <- actual_prices
real_test_xts[index(real_test_xts) < index(price_band_xts)[1]] <- NA

plot_df <- merge(historical_xts, real_test_xts, price_band_xts)
colnames(plot_df)[1:2] <- c("Historical", "Real")

dygraph(plot_df,
        main = "AAPL - gjrGARCH + exogenous variables price forecast with 90% uncertainty band") |>
  dySeries("Historical", color = "blue") |>
  dySeries("Real", color = "red", strokePattern = "dashed") |>
  dySeries("Forecast", color = "green") |>
  dySeries("Lower90", color = "green") |>
  dySeries("Upper90", color = "green") |>
  dyRangeSelector() |>
  dyAxis("y", label = "Price (USD)") |>
  dyAxis("x", label = "Date")