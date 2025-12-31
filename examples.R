# %%
library(forecast)
library(conformalForecast)
series <- arima.sim(list(ar = c(0.3, 0.4)), n = 200)

# Split Conformal Prediction
## using conformalForecast
fcasts <- cvforecast(series, forecastfun = function(x, h, level) {
  Arima(x, order = c(2, 0, 0)) |> forecast(h = h, level = level)
}, h = 3, level = 95, forward = TRUE, initial = 1, window = 50)
c_scp1 <- conformalForecast::scp(fcasts,
  ncal = 50, rolling = TRUE,
  weightfun = function(n) 0.99^(1:n - 1)
)

## using Conformal
c_scp2 <- cf_init(series[1:102], ncal = 50, f = function(x, h) {
  mdl <- Arima(x, order = c(2, 0, 0)) |> forecast(h = h)
  as.numeric(mdl$mean)
}, fh = 3) |> cf_fit(quantile_type = 1, rolling = TRUE, b = 0.99)
c_scp2 <- cf_update(c_scp2, new_x = series[103:200])


n_q <- NROW(c_scp2$quantile$`2.5%`$h1)
c_scp1$LOWER$`95%`[53:(53 + n_q - 1), "h=1"] - c_scp2$quantile$`2.5%`$h1
c_scp1$LOWER$`95%`[54:(54 + n_q - 1), "h=2"] - c_scp2$quantile$`2.5%`$h2
c_scp1$LOWER$`95%`[55:(55 + n_q - 1), "h=3"] - c_scp2$quantile$`2.5%`$h3

c_scp1$UPPER$`95%`[53:151, "h=1"] - c_scp2$quantile$`97.5%`$h1
c_scp1$UPPER$`95%`[54:152, "h=2"] - c_scp2$quantile$`97.5%`$h2
c_scp1$UPPER$`95%`[55:153, "h=3"] - c_scp2$quantile$`97.5%`$h3


fcasts <- cvforecast(series, forecastfun = function(x, h, level) {
  Arima(x, order = c(2, 0, 0)) |> forecast(h = h, level = level)
}, h = 3, level = 95, forward = TRUE, initial = 1, window = 50)
c_scp1 <- conformalForecast::scp(fcasts, ncal = 50, rolling = TRUE)

## using Conformal
c_scp2 <- cf_init(series[1:102], ncal = 50, f = function(x, h) {
  mdl <- Arima(x, order = c(2, 0, 0)) |> forecast(h = h)
  as.numeric(mdl$mean)
}, fh = 3) |> cf_fit(quantile_type = 1, rolling = TRUE)
c_scp2 <- cf_update(c_scp2, new_x = series[103:200])


n_q <- NROW(c_scp2$quantile$`2.5%`$h1)
c_scp1$LOWER$`95%`[53:(53 + n_q - 1), "h=1"] - c_scp2$quantile$`2.5%`$h1
c_scp1$LOWER$`95%`[54:(54 + n_q - 1), "h=2"] - c_scp2$quantile$`2.5%`$h2
c_scp1$LOWER$`95%`[55:(55 + n_q - 1), "h=3"] - c_scp2$quantile$`2.5%`$h3

c_scp1$UPPER$`95%`[53:151, "h=1"] - c_scp2$quantile$`97.5%`$h1
c_scp1$UPPER$`95%`[54:152, "h=2"] - c_scp2$quantile$`97.5%`$h2
c_scp1$UPPER$`95%`[55:153, "h=3"] - c_scp2$quantile$`97.5%`$h3
# %%


# Adaptive conformal prediction
c_acp1 <- acp(fcasts, ncal = 50, rolling = TRUE, quantiletype = 7)

fcasts2 <- cf_init(series[1:102], ncal = 50, f = function(x, h) {
  mdl <- Arima(x, order = c(2, 0, 0)) |> forecast(h = h)
  as.numeric(mdl$mean)
}, fh = 3)
c_acp2 <- cf_fit(fcasts2, method = "acp", rolling = TRUE, quantile_type = 7)
c_acp2_updated <- cf_update(c_acp2, series[103:200])

abs(c_acp1$LOWER$`95%`[51:151, "h=1"] - c_acp2_updated$quantile$`2.5%`$h1)
max(abs(c_acp1$LOWER$`95%`[53:152, "h=2"] - c_acp2_updated$quantile$`2.5%`$h2[2:101]))
max(abs(c_acp1$LOWER$`95%`[55:153, "h=3"] - c_acp2_updated$quantile$`2.5%`$h3[3:101]))


abs(c_acp1$UPPER$`95%`[51:151, "h=1"] - c_acp2_updated$quantile$`97.5%`$h1)
c_acp1$UPPER$`95%`[53:152, "h=2"] - c_acp2_updated$quantile$`97.5%`$h2[2:101]
abs(c_acp1$UPPER$`95%`[55:153, "h=3"])
c_acp2_updated$quantile$`97.5%`$h3[3:101]

# pide_idxe_idx
fcasts <- cvforecast(series, forecastfun = function(x, h, level) {
  Arima(x, order = c(2, 0, 0)) |> forecast(h = h, level = level)
}, h = 3, level = 95, forward = TRUE, initial = 1, window = 50)
Tg <- 200
delta <- 0.01
Csat <- 2 / pi * (ceiling(log(Tg) * delta) - 1 / log(Tg))
KI <- 2
lr <- 0.1
c_pid1 <- conformalForecast::pid(fcasts, ncal = 50, rolling = TRUE, scorecastfun = function(x, h) {
  thetaf(x, h)
}, Csat = Csat, KI = KI, lr = lr)

c_pid2 <- cf_fit(fcasts2,
  method = "pid", rolling = TRUE, quantile_type = 1,
  KI = 2, lr = 0.1, Csat = Csat, scorecaster = function(x, h) {
    as.numeric(thetaf(x, h)$mean)[h]
  }
)
c_pid2_update <- cf_update(c_pid2, series[103:200])


max(abs(c_pid2_update$quantile$`2.5%`$h1[51:151] - c_pid1$LOWER$`95%`[,1][51:151]))
max(abs(c_pid2_update$quantile$`2.5%`$h2[52:151] - c_pid1$LOWER$`95%`[,2][53:152]))
max(abs(c_pid2_update$quantile$`2.5%`$h3[53:151] - c_pid1$LOWER$`95%`[,3][55:153]))


max(abs(c_pid2_update$quantile$`97.5%`$h1[51:151] - c_pid1$UPPER$`95%`[,1][51:151]))
max(abs(c_pid2_update$quantile$`97.5%`$h2[52:151] - c_pid1$UPPER$`95%`[,2][53:152]))
max(abs(c_pid2_update$quantile$`97.5%`$h3[53:151] - c_pid1$UPPER$`95%`[,3][55:153]))


Tg <- 200
delta <- 0.01
Csat <- 2 / pi * (ceiling(log(Tg) * delta) - 1 / log(Tg))
KI <- 2
lr <- 0.1
c_acmcp1 <- acmcp(fcasts, ncal = 50, rolling = TRUE, Csat = Csat, KI = KI, lr = lr)

c_acmcp2 <- cf_fit(fcasts2, method = "acmcp", rolling = TRUE,KI = KI, lr = lr, Csat = Csat)
c_acmcp2_update <- cf_update(c_acmcp2, series[103:200])


max(abs(c_acmcp2_update$quantile$`2.5%`$h1[51:151] - c_acmcp1$LOWER$`95%`[,1][51:151]))
max(abs(c_acmcp2_update$quantile$`2.5%`$h2[52:151] - c_acmcp1$LOWER$`95%`[,2][53:152]))
max(abs(c_acmcp2_update$quantile$`2.5%`$h3[53:151] - c_acmcp1$LOWER$`95%`[,3][55:153]))


max(abs(c_acmcp2_update$quantile$`97.5%`$h1[51:151] - c_pid1$UPPER$`95%`[,1][51:151]))
max(abs(c_acmcp2_update$quantile$`97.5%`$h2[52:151] - c_pid1$UPPER$`95%`[,2][53:152]))
max(abs(c_acmcp2_update$quantile$`97.5%`$h3[53:151] - c_pid1$UPPER$`95%`[,3][55:153]))



