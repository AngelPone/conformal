source("R/utils.R")

#' @param obj an object obtained from cf_init
#' @param method conformal prediction method, options include
#' "scp", "acp", "pid", "acmcp"
#' @param alpha target error rates, each gives two quantiles
#' default 0.05, gives [2.5%, 97.5%] quantile
#' @param rolling default TRUE, use the rolling window
#' strategy
#' @param quantile_type default 1, quantile type in ggdist::weighted_quantile
#' only effective in "scp", "acp"
#' @param b default 1 (no weights), weight decay factor, only effective in
#' "scp", "acp"
#' @param lr learning rate, in "acp", which is gamma (default 0.005),
#' in "pid" and "acmcp", which is eta (default 0.1)
#' @param KI constant, only effective in "pid" and "acmcp"
#' @param Csat constant, only effective in "pid" and "acmcp"
#' @param scorecaster function(errors, h) -> shat, only effective in "pid"
cf_fit <- function(
    obj,
    method = c("scp", "acp", "pid", "acmcp"),
    alpha = 0.05,
    rolling = FALSE,
    quantile_type = 1,
    b = 1,
    lr = ifelse(method=="acp", 0.005, 0.1),
    KI = NULL,
    Csat = NULL,
    scorecaster = NULL){
  method <- match.arg(method)
  fh_names <- paste0("h", 1:obj$params$fh)
  T <- length(obj$x)
  if (!(T + 1) %in% obj$mean$idx) {
    start_idx <- T - obj$params$ft + 1
    fcasts <- obj$params$f(obj$x[start_idx:T], obj$params$fh) |> `names<-`(fh_names)
    obj$mean <- add_row(obj$mean, idx = T + 1, !!!fcasts)
  }
  obj$method <- method

  get_past_errors <- function(fo, h) {
    start_idx <- which(obj$error$idx == fo - h)
    if (length(start_idx) == 0) {
      return(start_idx)
    }
    end_idx <- ifelse(rolling, start_idx - obj$params$ncal + 1, 1)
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
    q <- cf_scp(past_error, prob, b, quantile_type)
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
    if (method == "pid") {
      if (is.null(scorecaster)) return(0)
      return (as.numeric(scorecaster(past_errors, h)))
    }
    if (method == "acmcp") {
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
        if (rolling) {
          hist_h <- tail(hist_h, 50)
        }
        f <- reformulate(paste0("h", 1:(h-1)), response = paste0("h", h))
        mdl2 <- lm(f, data=hist_h)
        past_h <- obj$lr[fo_idx, paste0("h", 1:(h-1))]
        m2 <- predict(mdl2, newdata=past_h)
        obj$lr[[paste0("h", h)]][fo_idx] <<- m2
        return( (m1+m2) / 2)
      }
    }
  }


  # all target alphas
  n_alpha <- sapply(alpha, \(x) c(x / 2, 1 - x / 2)) |> as.vector()
  nas <- rep(NA, obj$params$fh) |> `names<-`(fh_names)

  # initialize necessary values
  if (method %in% c("scp", "acp")) {
    obj$params$quantile_type <- quantile_type
    obj$params$b <- b
  }
  if (method %in% c("acp", "pid", "acmcp")) {
    obj$params$lr <- lr
    obj$e_event <- lapply(n_alpha, \(x) tibble(idx = integer(), !!!nas))
    obj$quantile <- lapply(n_alpha, \(x) tibble(idx = integer(), !!!nas)) |>
      `names<-`(paste0(n_alpha * 100, "%"))
  }
  if (method == "acmcp") {
    obj$lr <- tibble(idx = integer(), !!!nas)
    scorecaster <- NULL
  }
  if (method %in% c("pid", "acmcp")) {
    obj$qs <- lapply(n_alpha, \(x) tibble(idx = integer(), !!!nas))
    if (is.null(KI)) stop("Constant KI should be numerical")
    if (is.null(Csat)) stop("Constant Csat should be numerical")
    obj$params$KI <- KI
    obj$params$Csat <- Csat
    obj$params$scorecaster <- scorecaster
  }


  if (method == "acp") {
    # initialize alpha and miscoverage event
    obj$alpha_optimal <- lapply(n_alpha,  \(x) tibble(idx = integer(), !!!nas))
    # update miscoverage event and optimal alpha
    indx <- (obj$params$ncal + obj$params$ft + 1):(T + 1)

    for (x in seq_along(n_alpha)) {
      obj$alpha_optimal[[x]] <- add_row(obj$alpha_optimal[[x]],
        idx = indx[1], h1=ifelse(n_alpha[x] < 0.5, n_alpha[x], 1-n_alpha[x]))
      update_quantile(indx[1], x, "h1", q_scp(indx[1], n_alpha[x], 1)$mean_q)
    }
    for (fo in indx[2]:indx[length(indx)]){
      for (x in seq_along(n_alpha)) {
        fo_idx <- which(obj$alpha_optimal[[x]]$idx == fo-1)
        for (h in 1:obj$params$fh) {
          hn <- paste0("h", h)
          event <- NA
          if ( fo - h >= indx[1]) {
            event <- update_e_event(fo-h, x, h)
          }
          if (is.na(event)) {
            update_quantile(fo, x, hn, q_scp(fo, n_alpha[x], h)$mean_q)
            next
          }
          last_alpha <- obj$alpha_optimal[[x]][[hn]][fo_idx]
          last_alpha <- ifelse((length(last_alpha) == 0) || (is.na(last_alpha)), n_alpha[x], last_alpha)
          last_alpha <- ifelse(last_alpha > 0.5, 1-last_alpha, last_alpha)
          nominal_alpha <- ifelse(n_alpha[x] < 0.5, n_alpha[x], 1-n_alpha[x])
          new_alpha <- last_alpha + obj$params$lr * (nominal_alpha - event)
          if (fo %in% obj$params_alpha[[x]]$idx) {
            obj$alpha_optimal[[x]][[hn]][fo_idx] <- new_alpha
          } else {
            obj$alpha_optimal[[x]] <- add_row(obj$alpha_optimal[[x]],
              idx = fo, !!paste0("h", h) := new_alpha)
          }
          a <- ifelse(n_alpha[x] < 0.5, last_alpha, 1-last_alpha)
          update_quantile(fo, x, hn, q_scp(fo, a, h)$mean_q)
        }
      }
    }
  }

  if (method %in% c("pid", "acmcp")) {
    indx <- (obj$params$ft + 1):(length(obj$x) + 1)
    # initialize quantile at first test point
    lapply(seq_along(n_alpha), function(x) {
      lapply(seq_len(obj$params$fh), function(h) {
        fo <- indx[1]
        hn <- paste0("h", h)
        mean <- obj$mean[[hn]][which(obj$mean$idx == fo)]
        update_qs(fo, x, hn, 0)
        update_quantile(fo, x, hn, mean)
        update_e_event(fo, x, h)
      })
    })

    # online update quantile
    for (fo in indx[2]:indx[length(indx)]) {
      e_idx <- which(obj$e_event[[1]]$idx == fo - 1)
      fo_idx <- which(obj$quantile[[1]]$idx == fo - 1)
      for (h in 1:obj$params$fh) {
        hn <- paste0("h", h)
        past_errors <- rev(get_past_errors(fo, h))
        d_ctrl <- d_ctrl_fun(fo, h)
        lr_ <- ifelse(length(past_errors) <= 1, lr, lr * (max(past_errors) - min(past_errors)))

        for (x in seq_along(n_alpha)) {
          last_q <- obj$qs[[x]][[hn]][fo_idx]
          # P control
          event <- obj$e_event[[x]][[hn]][which(obj$e_event[[x]]$idx == fo - h)]
          p_ctrl <- ifelse(n_alpha[x] < 0.5, lr_ * (event - n_alpha[x]), lr_ * (event - 1 + n_alpha[x]))
          p_ctrl <- ifelse(is.na(p_ctrl), 0, p_ctrl)
          # I control
          pe <- get_past_events(fo, x, h, rolling = FALSE)
          t <- max(length(pe), 1)
          pe <- ifelse(n_alpha[x] < 0.5, sum(pe - n_alpha[x]), sum(pe - 1 + n_alpha[x]))
          i_ctrl <- saturation_function(pe, t, Csat, KI)
          # D control
          d_ctrl_x <- ifelse(n_alpha[x] < 0.5, -d_ctrl, d_ctrl)
          new_q <- p_ctrl + i_ctrl + d_ctrl_x + last_q
          update_qs(fo, x, hn, p_ctrl + last_q)
          mean <- obj$mean[[hn]][which(obj$mean$idx == fo)]
          if (n_alpha[x] < 0.5) {
            update_quantile(fo, x, hn, mean - new_q)
          } else {
            update_quantile(fo, x, hn, mean + new_q)
          }
          update_e_event(fo, x, h)
          # if ((h == 1) & (n_alpha[x] > 0.5)) {
          #   print(sprintf("t:%d, lr:%.3f, last_q:%.3f, P:%.3f, I:%.3f, D:%.3f, qs:%.3f",
          #     fo-51, lr_, last_q, p_ctrl+last_q, i_ctrl, d_ctrl_x, new_q))
          # }
        }
      }
    }
  }
  if (method == "scp") {
    for (fo in indx) {
      lapply(seq_along(n_alpha), function(x) {
        lapply(1:obj$params$fh, function(h) {
          update_quantile(fo, x, paste0("h", h), q_scp(fo, n_alpha[x], h)$mean_q)
        })
      })
    }
  }

  obj$method <- method
  obj$params$rolling <- rolling
  obj$params$alpha <- alpha
  obj
}




cf_scp <- function(errors, prob, b, quantile_type) {
  w <- c(b^(1:length(errors)), 1)
  ggdist::weighted_quantile(c(errors, Inf),
    probs = prob,
    type = quantile_type,
    weights = w
  )
}
