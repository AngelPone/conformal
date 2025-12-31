#' @param obj initialized conformal forecast object,
#' returned from cf_init
#' @param new_x new time series observations, will be appended
#' to obj$x
cf_update <- function(obj, new_x) {
  stopifnot("data structure break" = length(obj$x) + 1 == max(obj$quantile[[1]]$idx))
  start_idx <- length(obj$x) + 2
  fh_names <- paste0("h", 1:obj$params$fh)
  obj$x <- c(obj$x, new_x)

  get_past_errors <- function(fo, h) {
    start_idx <- which(obj$error$idx == fo - h)
    if (length(start_idx) == 0) {
      return(start_idx)
    }
    end_idx <- ifelse(obj$params$rolling, start_idx - obj$params$ncal + 1, 1)
    end_idx <- max(end_idx, 1)
    o <- obj$error[[paste0("h", h)]][start_idx:end_idx]
    o[!is.na(o)]
  }


  update_qs <- function(fo, x, hn, value) {
    idx <- which(obj$qs[[x]]$idx == fo)
    if (length(idx) == 0) {
      obj$qs[[x]] <<- add_row(obj$qs[[x]], !!hn := value, idx = fo)
    } else {
      obj$qs[[x]][[hn]][idx] <<- value
    }
  }


  q_scp <- function(fo, prob, h) {
    past_error <- get_past_errors(fo, h)
    if (anyNA(past_error)) stop("update fails, somthing goes wrong")
    if (length(past_error) < obj$params$ncal) {
      return(list(q = NA, mean_q = NA))
    }
    q <- cf_scp(past_error, prob, obj$params$b, obj$params$quantile_type)
    m_idx <- which(obj$mean$idx == fo)
    mean_q <- obj$mean[[paste0("h", h)]][m_idx] + q
    list(
      q = unname(q),
      mean_q = unname(mean_q)
    )
  }

  get_past_events <- function(fo, x, h, rolling = rolling) {
    start_idx <- which(obj$e_event[[x]]$idx == fo - h)
    if (length(start_idx) == 0) {
      return(start_idx)
    }
    end_idx <- ifelse(rolling, start_idx - obj$params$ncal + 1, 1)
    end_idx <- max(end_idx, 1)
    o <- obj$e_event[[x]][[paste0("h", h)]][start_idx:end_idx]
    o[!is.na(o)]
  }

  update_quantile <- function(fo, x, hn, value) {
    idx <- which(obj$quantile[[x]]$idx == fo)
    if (length(idx) == 0) {
      obj$quantile[[x]] <<- add_row(
        obj$quantile[[x]], !!hn := value,
        idx = fo
      )
    } else {
      obj$quantile[[x]][[hn]][idx] <<- value
    }
  }


  update_e_event <- function(fo, x, h) {
    true_idx <- fo + h - 1
    if (true_idx > length(obj$x)) {
      return(NA)
    }
    hn <- paste0("h", h)
    a <- n_alpha[x]
    fo_idx <- which(obj$quantile[[x]]$idx == fo)
    interval <- obj$quantile[[x]][[hn]][fo_idx]
    if (a < 0.5) {
      event <- 1 - as.numeric(obj$x[true_idx] > interval[1])
    } else {
      event <- 1 - as.numeric(obj$x[true_idx] < interval[1])
    }
    e_idx <- which(obj$e_event[[x]]$idx == fo)
    if (length(e_idx) == 0) {
      obj$e_event[[x]] <<- add_row(
        obj$e_event[[x]],
        idx = fo, !!hn := event
      )
    } else {
      obj$e_event[[x]][[hn]][e_idx] <<- event
    }
    event
  }

  d_ctrl_fun <- function(fo, h) {
    past_errors <- rev(get_past_errors(fo, h))
    if (length(past_errors) < obj$params$ncal) return(0)
    if (obj$method == "pid") {
      if (is.null(obj$params$scorecaster)) return(0)
      return (as.numeric(obj$params$scorecaster(past_errors, h)))
    }
    if (obj$method == "acmcp") {
      if (h == 1) {
        m1 <- as.numeric(meanf(past_errors, h=1)$mean)[h]
      } else {
        m1 <- as.numeric(forecast(Arima(past_errors, order = c(0, 0, h-1)), h=h)$mean)[h]
      }
      fo_idx <- which(obj$lr$idx == fo)
      if (h == 1){
        obj$lr <<- add_row(obj$lr, idx=fo, h1 = m1)
        return (m1)
      } else {
        hist_h <- obj$error |> dplyr::filter(idx < fo - h + 1) |>
          dplyr::select(-idx)
        if (obj$params$rolling) {
          hist_h <- tail(hist_h, 50)
        }
        f <- reformulate(paste0("h", 1:(h-1)), response = paste0("h", h))
        mdl2 <- lm(f, data=hist_h)
        past_h <- obj$lr[fo_idx, paste0("h", 1:(h-1))]
        m2 <- predict(mdl2, newdata=past_h)
        obj$lr[[paste0("h", h)]][fo_idx] <<- m2
        # if (h == 2) {
        #   print(sprintf("lr: %.5f, ma: %.5f", m2, m1))
        # }
        return( (m1+m2) / 2)
      }
    }
  }

  for (fo in start_idx:(length(obj$x) + 1)) {
    # update error at fo-1, ... fo-h
    e_idx <- which(obj$error$idx == fo - 2)
    m_idx <- which(obj$mean$idx == fo - 2)
    if (obj$params$fh > 1) {
      for (i in 2:obj$params$fh) {
        obj$error[[paste0("h", i)]][e_idx - i + 2] <-
          obj$x[fo - 1] - obj$mean[[paste0("h", i)]][m_idx - i + 2]
      }
    }
    obj$error <- add_row(obj$error, idx = fo - 1, h1 = obj$x[fo - 1] - obj$mean[["h1"]][m_idx + 1])

    # update mean at fo
    hs <- fo - obj$params$ft
    mean <- obj$params$f(obj$x[hs:(fo - 1)], obj$params$fh) |>
      `names<-`(fh_names)
    obj$mean <- add_row(obj$mean, idx = fo, !!!mean)

    # update quantile at fo
    n_alpha <- sapply(obj$params$alpha, \(x) c(x / 2, 1 - x / 2)) |> as.vector()
    for (h in 1:obj$params$fh) {
      if (obj$method %in% c("acmcp", "pid")) {
        d_ctrl <- d_ctrl_fun(fo, h)
      }
      for (x in seq_along(n_alpha)) {
        hn <- paste0("h", h)
        q_idx <- which(obj$quantile[[x]]$idx == fo - 1)
        if (obj$method == "scp") {
          update_quantile(fo, n_alpha[x], h, q_scp(fo, n_alpha[x], h)$mean_q)
        } else if (obj$method == "acp") {
          event <- update_e_event(fo - h, x, h) # update event at last fo
          last_alpha <- obj$alpha_optimal[[x]][[hn]][q_idx]
          nominal_alpha <- ifelse(n_alpha[x] < 0.5, n_alpha[x], 1-n_alpha[x])
          new_alpha <- last_alpha + obj$params$lr * (nominal_alpha - event)
          new_alpha <- ifelse(is.na(new_alpha), n_alpha[x], new_alpha)
          new_alpha <- ifelse(n_alpha[x] < 0.5, new_alpha, 1-new_alpha)
          if (fo %in% obj$alpha_optimal[[x]]$idx) {
            obj$alpha_optimal[[x]][[hn]][q_idx + 1] <- new_alpha
          } else {
            obj$alpha_optimal[[x]] <- add_row(obj$alpha_optimal[[x]],
              idx = fo, !!hn := new_alpha
            )
          }
          update_quantile(fo, x, hn,
            q_scp(fo, ifelse(n_alpha[x]<0.5, new_alpha, 1-new_alpha), h)$mean_q)
        } else if (obj$method %in% c("pid", "acmcp")) {
          update_e_event(fo-h, x, h)
          alpha <- ifelse(n_alpha[x] < 0.5, n_alpha[x], 1 - n_alpha[x])
          past_errors <- rev(get_past_errors(fo, h))
          lr <- obj$params$lr * (max(past_errors) - min(past_errors))
          # last q
          last_q <- obj$qs[[x]][[hn]][q_idx]
          # P control
          event <- obj$e_event[[x]][[hn]][q_idx - h + 1]
          p_ctrl <- last_q + lr * (event - alpha)
          # I control
          pe <- get_past_events(fo, x, h, rolling = FALSE)
          t <- length(pe); pe <- sum(pe - alpha)
          i_ctrl <- saturation_function(pe, t, obj$params$Csat, obj$params$KI)
          # D control
          d_ctrl_x <- ifelse(n_alpha[x] < 0.5, -d_ctrl, d_ctrl)
          new_q <- p_ctrl + i_ctrl + d_ctrl_x
          update_qs(fo, x, hn, p_ctrl)
          mean <- obj$mean[[hn]][[q_idx+1]]
          update_quantile(fo, x, hn, ifelse(n_alpha[x] < 0.5, mean - new_q, mean + new_q))
          # if ((h == 2) & (n_alpha[x] > 0.5)) {
          #   print(sprintf("t:%d, lr:%.3f, last_q:%.3f, P:%.3f, pe: %.3f, I:%.3f, D:%.3f, qs:%.3f", fo-51, lr, last_q, p_ctrl, pe, i_ctrl, d_ctrl_x, new_q))
          # }
        }
      }
    }
  }
  obj
}
