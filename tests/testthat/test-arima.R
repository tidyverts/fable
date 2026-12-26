context("test-arima.R")

stats_fit <- arima(USAccDeaths, c(0, 1, 1), list(order = c(0, 1, 1), 12))
test_that("Automatic ARIMA selection", {
  skip_if_not_installed("feasts")
  # Automatic model selection
  fable_fit <- USAccDeaths_tbl %>%
    model(arima = ARIMA(value ~ pdq(0:1, 0:1, 0:1) + PDQ(0:1, 0:1, 0:1)))

  expect_identical(
    coef(fable_fit$arima[[1]]$fit$model),
    coef(stats_fit)
  )

  # Automatic (approximate) model selection
  fable_fit_approx <- USAccDeaths_tbl %>%
    model(arima = ARIMA(value ~ pdq(0:1, 0:1, 0:1) + PDQ(0:1, 0:1, 0:1), approximation = TRUE))

  expect_output(
    report(fable_fit_approx),
    "ARIMA\\(0,1,1\\)\\(1,1,0\\)\\[12\\]"
  )

  # Automatic d/D selection
  fit <- USAccDeaths_tbl %>% model(ARIMA(value ~ pdq(p = 0, q = 1) + PDQ(P = 0, Q = 1)))
  expect_identical(
    model_sum(fit[[1]][[1]]),
    "ARIMA(0,1,1)(0,1,1)[12]"
  )
})

test_that("Manual ARIMA selection", {
  # Manual model selection
  fable_fit <- USAccDeaths_tbl %>% model(model = ARIMA(value ~ 0 + pdq(0, 1, 1) + PDQ(0, 1, 1)))

  expect_identical(
    coef(fable_fit$model[[1]]$fit$model),
    coef(stats_fit)
  )

  expect_identical(
    model_sum(fable_fit$model[[1]]),
    "ARIMA(0,1,1)(0,1,1)[12]"
  )

  fable_fc <- fable_fit %>% forecast()
  stats_fc <- stats_fit %>% predict(24)

  expect_equivalent(
    fc_mean(fable_fc$value),
    unclass(stats_fc$pred)
  )

  expect_equivalent(
    tidy(fable_fit)$estimate, coef(stats_fit)
  )

  expect_equivalent(
    fitted(fable_fit)$.fitted, unclass(USAccDeaths - residuals(stats_fit))
  )

  expect_equivalent(
    residuals(fable_fit)$.resid, unclass(residuals(stats_fit))
  )

  expect_equivalent(
    fitted(fable_fit),
    fitted(refit(fable_fit, USAccDeaths_tbl))
  )

  expect_output(
    report(fable_fit),
    "log likelihood=-425.44"
  )

  USAccDeaths_miss <- USAccDeaths_tbl
  USAccDeaths_miss$value[c(10, 14, 15)] <- NA
  USAccDeaths_miss <- fable_fit %>%
    interpolate(USAccDeaths_miss)
  expect_false(
    any(is.na(USAccDeaths_miss$value))
  )
  expect_equal(
    USAccDeaths_tbl$value[-c(10, 14, 15)],
    USAccDeaths_miss$value[-c(10, 14, 15)]
  )
})

test_that("Fixed ARIMA coefficients", {
  # Manual model selection
  fable_fit <- USAccDeaths_tbl %>% model(model = ARIMA(value ~ xreg(1, fixed = list(constant = 20)) + pdq(0, 0, 1, fixed = list(ma1 = 0.3)) + PDQ(0, 1, 1, fixed = list(sma1 = 3))))
  
  expect_identical(
    tidy(fable_fit)$estimate,
    c(0.3, 3, 20)
  )
})

test_that("ARIMA with bad inputs", {
  expect_warning(
    UKLungDeaths %>%
      model(ARIMA(mdeaths ~ 1 + pdq(2, 0, 0) + pdq(d = 1) + PDQ(2, 1, 0))),
    "Only one special for `pdq\\(\\)` and `PDQ\\(\\)` is allowed"
  )

  expect_warning(
    UKLungDeaths %>%
      model(ARIMA(vars(mdeaths, fdeaths))),
    "Only univariate responses are supported by ARIMA"
  )

  expect_warning(
    UKLungDeaths %>%
      model(ARIMA(mdeaths ~ 0 + pdq(2, 2, 0) + PDQ(2, 1, 0))),
    "Having 3 or more differencing operations is not recommended"
  )

  expect_warning(
    UKLungDeaths %>%
      model(ARIMA(mdeaths ~ pdq(2, 0, 0) + PDQ(2, 2, 0))),
    "Having more than one seasonal difference is not recommended"
  )

  expect_warning(
    fit <- UKLungDeaths %>%
      model(poly = ARIMA(mdeaths ~ 1 + pdq(2, 1, 0) + PDQ(2, 1, 0))),
    "Model specification induces a quadratic or higher order polynomial trend"
  )

  expect_identical(
    model_sum(fit$poly[[1]]),
    "ARIMA(2,1,0)(2,1,0)[12] w/ poly"
  )
})

test_that("ARIMA with xregs", {
  skip_if_not_installed("feasts")
  tr <- UKLungDeaths %>% head(-12)
  ts <- UKLungDeaths %>% tail(12)
  fable_fit <- tr %>% model(model = ARIMA(mdeaths ~ 1 + fdeaths + PDQ(P = 0, Q = 0)))
  stats_fit <- arima(head(mdeaths, -12), c(1, 1, 1),
    xreg = data.frame(fdeaths = head(fdeaths, -12), intercept = seq_len(60))
  )

  expect_equivalent(
    coef(fable_fit$model[[1]]$fit$model),
    coef(stats_fit)
  )

  fable_fc <- fable_fit %>% forecast(ts)
  stats_fc <- stats_fit %>% predict(12,
    newxreg = data.frame(fdeaths = tail(fdeaths, 12), intercept = 61:72)
  )

  expect_equivalent(
    fc_mean(fable_fc$mdeaths),
    unclass(stats_fc$pred)
  )

  expect_identical(
    model_sum(fable_fit$model[[1]]),
    "LM w/ ARIMA(1,1,1) errors"
  )

  fable_fit <- tr %>%
    model(model = ARIMA(mdeaths ~ 1 + lag(fdeaths) + PDQ(P = 0, Q = 0)))
  expect_equal(
    model_sum(fable_fit$model[[1]]),
    "LM w/ ARIMA(2,0,1) errors"
  )
  fable_fc <- fable_fit %>%
    forecast(ts)
  expect_true(
    !any(is.na(fable_fc$mdeaths))
  )
})


test_that("stream.ARIMA matches a full refit (no differencing)", {
  tr <- USAccDeaths_tbl %>% head(-12)
  nw <- USAccDeaths_tbl %>% tail(12)

  fit <- tr %>% model(arima = ARIMA(value ~ 1 + pdq(2, 0, 1) + PDQ(0, 0, 0)))
  streamed <- fit %>% stream(nw)

  coef_fixed <- fit$arima[[1]]$fit$model$coef
  intercept <- fable:::arima_constant(NROW(USAccDeaths_tbl), 0, 0, 1)
  stats_fit <- arima(USAccDeaths, order = c(2, 0, 1),
    xreg = matrix(intercept, dimnames = list(NULL, "constant")),
    include.mean = FALSE, fixed = coef_fixed, method = "ML"
  )

  # Coefficients are unchanged by streaming (no re-estimation)
  expect_identical(tidy(fit)$estimate, tidy(streamed)$estimate)

  # Fitted values, residuals and fit statistics exactly match a full refit
  # with the same (fixed) coefficients, since there's no differencing.
  expect_equivalent(fitted(streamed)$.fitted, unclass(USAccDeaths - residuals(stats_fit)))
  expect_equivalent(residuals(streamed)$.resid, unclass(residuals(stats_fit)))
  expect_equal(glance(streamed)$log_lik, stats_fit$loglik)

  npar <- length(coef_fixed) + 1
  nstar <- length(USAccDeaths)
  sigma2 <- sum(residuals(stats_fit)^2) / (nstar - npar + 1)
  expect_equal(glance(streamed)$sigma2, sigma2)
  expect_equal(glance(streamed)$AIC, -2 * stats_fit$loglik + 2 * npar)

  # object$model (the underlying Arima object) is kept in sync too, since
  # predict.Arima() relies on `sigma2` for forecast standard errors.
  expect_equal(streamed$arima[[1]]$fit$model$sigma2, sigma2)
  expect_equal(streamed$arima[[1]]$fit$model$loglik, stats_fit$loglik)
})

test_that("stream.ARIMA fitted values match a full refit (with differencing)", {
  tr <- USAccDeaths_tbl %>% head(-12)
  nw <- USAccDeaths_tbl %>% tail(12)

  fit <- tr %>% model(arima = ARIMA(value ~ pdq(0, 1, 1) + PDQ(0, 1, 1)))
  streamed <- fit %>% stream(nw)

  coef_fixed <- fit$arima[[1]]$fit$model$coef
  stats_fit <- arima(USAccDeaths, order = c(0, 1, 1), seasonal = list(order = c(0, 1, 1), period = 12),
    fixed = coef_fixed, method = "ML"
  )

  # .fitted/.resid/sigma2 remain exact even with (seasonal) differencing, as
  # these come from the incrementally-updated Kalman filter state rather
  # than the (approximate, see ?stream.ARIMA) combined log-likelihood.
  expect_equivalent(fitted(streamed)$.fitted, unclass(USAccDeaths - residuals(stats_fit)))
  expect_equivalent(residuals(streamed)$.resid, unclass(residuals(stats_fit)))

  npar <- length(coef_fixed) + 1
  nstar <- length(USAccDeaths) - 1 - 12
  sigma2 <- sum(residuals(stats_fit)^2, na.rm = TRUE) / (nstar - npar + 1)
  expect_equal(glance(streamed)$sigma2, sigma2)

  # log_lik/AIC/AICc/BIC are only approximate once differencing is used, but
  # should still be reasonably close to the exact value.
  expect_equal(glance(streamed)$log_lik, stats_fit$loglik, tolerance = 0.05)
})

test_that("ARIMA keeps working when all exogenous regressors are dropped", {
  tr <- head(UKLungDeaths, -12)
  tr$unused <- 0
  nw <- tail(UKLungDeaths, 12)
  nw$unused <- seq_len(nrow(nw))
  nw$.innov <- 0

  expect_warning(
    fit <- model(tr, m = ARIMA(mdeaths ~ 1 + unused + pdq(1, 0, 0) + PDQ(0, 0, 0)),
                 .safely = FALSE),
    "rank deficient, removing regressors"
  )
  ref <- model(tr, m = ARIMA(mdeaths ~ 1 + pdq(1, 0, 0) + PDQ(0, 0, 0)))
  expect_equal(tidy(fit), tidy(ref))
  expect_equal(forecast(fit, nw)$.mean, forecast(ref, nw)$.mean)
  expect_equal(generate(fit, nw)$.sim, generate(ref, nw)$.sim)
  expect_equal(fitted(refit(fit, nw))$.fitted, fitted(refit(ref, nw))$.fitted)
})

test_that("stream.ARIMA handles exogenous regressors and rank-deficient xreg", {
  tr <- UKLungDeaths %>% head(-12)
  nw <- UKLungDeaths %>% tail(12)

  fit <- tr %>% model(model = ARIMA(mdeaths ~ 1 + fdeaths + PDQ(P = 0, Q = 0)))
  streamed <- tryCatch(stream(fit, nw), error = function(e) e)
  expect_false(inherits(streamed, "error"))
  expect_identical(tidy(fit)$estimate, tidy(streamed)$estimate)
  expect_equal(nrow(streamed$model[[1]]$fit$est), nrow(UKLungDeaths))

  # A rank-deficient regressor dropped at training time should not break
  # streaming (the same columns must be dropped consistently).
  UKLungDeaths_rd <- UKLungDeaths
  UKLungDeaths_rd$fdeaths2 <- UKLungDeaths_rd$fdeaths * 2
  tr_rd <- UKLungDeaths_rd %>% head(-12)
  nw_rd <- UKLungDeaths_rd %>% tail(12)
  fit_rd <- suppressWarnings(
    tr_rd %>% model(model = ARIMA(mdeaths ~ 1 + fdeaths + fdeaths2 + pdq(1, 0, 0) + PDQ(P = 0, Q = 0)))
  )
  streamed_rd <- tryCatch(stream(fit_rd, nw_rd), error = function(e) e)
  expect_false(inherits(streamed_rd, "error"))
})

test_that("stream.ARIMA validates that new_data starts immediately after the trained data", {
  tr <- USAccDeaths_tbl %>% head(-12)
  fit <- tr %>% model(arima = ARIMA(value ~ 1 + pdq(1, 0, 0) + PDQ(0, 0, 0)))

  gap <- USAccDeaths_tbl %>% tail(11) # skips one observation
  expect_error(
    stream(fit, gap),
    "must start one step beyond"
  )

  contiguous <- USAccDeaths_tbl %>% tail(12)
  expect_error(stream(fit, contiguous), NA)
})

test_that("Chained streaming matches one-shot streaming", {
  tr <- USAccDeaths_tbl %>% head(-24)
  fit <- tr %>% model(arima = ARIMA(value ~ 1 + pdq(1, 0, 1) + PDQ(0, 0, 0)))

  chained <- fit %>%
    stream(USAccDeaths_tbl %>% tail(24) %>% head(12)) %>%
    stream(USAccDeaths_tbl %>% tail(12))
  one_shot <- fit %>% stream(USAccDeaths_tbl %>% tail(24))

  expect_equal(fitted(chained)$.fitted, fitted(one_shot)$.fitted)
  expect_equal(residuals(chained)$.resid, residuals(one_shot)$.resid)
  expect_equal(glance(chained)$log_lik, glance(one_shot)$log_lik)
  expect_equal(glance(chained)$AIC, glance(one_shot)$AIC)
})

test_that("stream.ARIMA updates forecast standard errors via sigma2", {
  tr <- USAccDeaths_tbl %>% head(-24)
  fit <- tr %>% model(arima = ARIMA(value ~ 1 + pdq(1, 0, 0) + PDQ(0, 0, 0)))
  pre_sigma2 <- fit$arima[[1]]$fit$model$sigma2

  streamed <- fit %>% stream(USAccDeaths_tbl %>% tail(24))
  post_sigma2 <- streamed$arima[[1]]$fit$model$sigma2

  expect_false(isTRUE(all.equal(pre_sigma2, post_sigma2)))

  fc <- forecast(streamed, h = 2)
  expect_equal(
    sqrt(distributional::variance(fc$value)),
    unname(sqrt(stats::KalmanForecast(2, streamed$arima[[1]]$fit$model$model)$var * post_sigma2))
  )
})

test_that("stream.ARIMA resolves lag() regressors on a single stream() call", {
  # Requires fabletools support for lag() when streaming
  skip_if(packageVersion("fabletools") < "0.8.0.9000")
  tr <- UKLungDeaths %>% head(-24)
  fit <- tr %>% model(model = ARIMA(mdeaths ~ 1 + lag(fdeaths) + pdq(1, 0, 0) + PDQ(P = 0, Q = 0)))

  # `refit(reestimate = FALSE)` reapplies the trained coefficients to the
  # complete series in one pass, giving the correct ground truth to compare
  # against (it always sees the full history, so isn't affected by the
  # streaming boundary that `lag()` needs `self$recent_data` for).
  ground_truth <- refit(fit, UKLungDeaths, reestimate = FALSE)

  one_shot <- fit %>% stream(UKLungDeaths %>% tail(24))
  expect_equal(residuals(one_shot)$.resid, residuals(ground_truth)$.resid)
  # Only the very first observation of the whole series is unresolvable -
  # there's no earlier data for lag() to use, streamed or otherwise.
  expect_identical(which(is.na(residuals(one_shot)$.resid)), 1L)

  # Chained (repeated) streaming resolves lag() correctly too.
  chained <- fit %>%
    stream(UKLungDeaths %>% tail(24) %>% head(12)) %>%
    stream(UKLungDeaths %>% tail(12))
  expect_equal(residuals(chained)$.resid, residuals(ground_truth)$.resid)
})

test_that("Automatic ARIMA handles constant differenced seasonal data", {
  q <- tsibble::tsibble(t = tsibble::yearquarter("2000 Q1") + 0:39, y = 1:40, index = t)
  fit <- fabletools::model(q, ARIMA(y))
  expect_equal(fabletools::forecast(fit, h = 3)$.mean, 41:43)

  q$y <- rep(c(0, 3, 1, 2), 10) + rep(0:9, each = 4) * 4
  fit <- fabletools::model(q, ARIMA(y))
  expect_equal(fabletools::forecast(fit, h = 4)$.mean, c(40, 43, 41, 42))
})

test_that("ARIMA CSS information criteria use the white noise offset", {
  data <- tsibble::as_tsibble(USAccDeaths)
  fit <- fabletools::model(data, ARIMA(value ~ pdq(1, 1, 1) + PDQ(0, 1, 1), method = "CSS"))
  wn <- stats::arima(USAccDeaths, order = c(0, 1, 0), seasonal = list(order = c(0, 1, 0), period = 12))
  css <- stats::arima(USAccDeaths, order = c(1, 1, 1), seasonal = list(order = c(0, 1, 1), period = 12), method = "CSS")
  offset <- -2 * wn$loglik - length(USAccDeaths) * log(wn$sigma2)
  expect_equal(
    unname(fabletools::glance(fit)$AIC),
    unname(offset + (72 - 13) * log(css$sigma2) + 2 * 4),
    tolerance = 1e-4
  )
})

test_that("ARIMA residual variance excludes missing observations", {
  set.seed(1)
  y <- c(rep(NA, 20), as.numeric(arima.sim(list(ar = 0.5), 80)))
  data <- tsibble::tsibble(t = seq_along(y), y = y, index = t)
  fit <- fabletools::model(data, ARIMA(y ~ 1 + pdq(1, 0, 0) + PDQ(0, 0, 0)))
  ref <- stats::arima(y, order = c(1, 0, 0))
  expect_equal(
    unname(fabletools::glance(fit)$sigma2),
    sum(ref$residuals^2, na.rm = TRUE) / (80 - 2),
    tolerance = 1e-4
  )
})

test_that("ARIMA detects constant data with missing values", {
  data <- tsibble::tsibble(t = 1:30, y = c(NA, NA, rep(5, 28)), index = t)
  fit <- fabletools::model(data, ARIMA(y))
  expect_equal(fabletools::forecast(fit, h = 2)$.mean, c(5, 5))
})
