context("test-croston.R")

test_that("CROSTON forecasts from the final smoothed demand rate", {
  spec <- CROSTON(v ~ demand(initial = 3, param = 0.3) + interval(initial = 2, param = 0.3))
  v <- c(0, 3, 0, 0, 2, 0, 1, 0, 0, 4, 0, 5)
  ends_nonzero <- tsibble::tsibble(t = seq_along(v), v = v, index = t) %>% model(spec)
  ends_zero <- tsibble::tsibble(t = seq_len(13), v = c(v, 0), index = t) %>% model(spec)

  fc <- forecast(ends_nonzero, h = 2)$.mean
  expect_equal(fc, forecast(ends_zero, h = 2)$.mean)
  expect_equal(fc, rep(tail(fitted(ends_zero)$.fitted, 1), 2))
})

test_that("CROSTON gives an informative error for missing values", {
  data <- tsibble::tsibble(t = 1:10, y = c(0, 1, 0, NA, 2, 0, 0, 3, 0, 1), index = t)
  expect_error(
    train_croston(data, list(demand = list(list()), interval = list(list()))),
    "does not support missing values"
  )
})

test_that("CROSTON defaults match forecast::croston_model() optimisation", {
  skip_if_not_installed("forecast", "9.1.0")
  set.seed(2)
  y <- rbinom(100, 1, rep(c(0.2, 0.6), each = 50)) * rpois(100, rep(c(3, 8), each = 50))
  data <- tsibble::tsibble(t = seq_along(y), y = y, index = t)
  fc <- fabletools::forecast(fabletools::model(data, CROSTON(y)), h = 1)
  ref <- forecast::croston_model(ts(y), alpha = c(0.1, 0.1), opt_alpha = TRUE)
  expect_equal(fc$.mean, unname(forecast::forecast(ref, h = 1)$mean[1]), tolerance = 1e-3)
})
