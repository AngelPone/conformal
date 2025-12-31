library(tibble)

mapr <- function(x, act) {
  purrr::map(x, act) |> do.call(rbind, args = _)
}

mapc <- function(x, act) {
  purrr::map(x, act) |> do.call(cbind, args = _)
}


saturation_function <- function(x, t, Csat, KI) {
  x <- x * log(t) / (t * Csat)
  if ((x < -pi / 2) | (x > pi / 2)) {
    KI * sign(x) * Inf
  } else {
    KI * tan(x)
  }
}


#' @param series time series
#' @param ncal number of calibration window
#' @param fh forecast horizon, default 1
#' @param f function to produce mean forecast, f(x, h) -> mean
#' @return list
#' x series
#' mean tibble of mean forecasts
#' error tibble of forecast errors
#' params settings of the conformal prediction
cf_init <- function(series, ncal, f, fh = 1) {
  start <- length(series) - ncal - fh + 2
  ft <- start - 1
  stopifnot("not enough data to fit forecasting model" = ft > 10)
  fits <- purrr::map(start:length(series), function(idx) {
    start_idx <- idx - ft
    mean <- f(series[start_idx:(idx - 1)], fh)
    list(
      mean = mean,
      resid = series[idx:(idx + fh - 1)] - mean
    )
  })
  mean <- mapr(fits, "mean") |>
    `colnames<-`(paste0("h", 1:fh)) |>
    data.frame() |>
    tibble::tibble(idx = start:length(series))
  resid <- mapr(fits, "resid") |>
    `colnames<-`(paste0("h", 1:fh)) |>
    data.frame() |>
    tibble::tibble(idx = start:length(series))
  list(
    x = series,
    mean = mean,
    error = resid,
    params = list(ft = ft, fh = fh, f = f, ncal = ncal)
  )
}
