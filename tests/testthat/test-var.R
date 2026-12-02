context("test-var")

test_that("Automatic VAR selection", {
  fit <- UKLungDeaths %>%
    model(VAR(vars(mdeaths, fdeaths) ~ AR(0:2)))

  expect_output(
    report(fit),
    "Model: VAR\\(2\\) w/ mean"
  )

  expect_equal(NROW(tidy(fit)), 10)

  expect_identical(
    dim(glance(fit)$sigma2[[1]]),
    rep(2L, 2)
  )

  expect_equal(
    matrix(with(augment(fit), .fitted + .resid), ncol = 2)[3:72, ],
    cbind(UKLungDeaths$mdeaths[3:72], UKLungDeaths$fdeaths[3:72])
  )
})

test_that("Univariate VAR", {
  fit <- UKLungDeaths %>%
    model(VAR(fdeaths ~ 0))
  expect_s3_class(
    forecast(fit),
    "fbl_ts"
  )
})

test_that("VAR with xregs", {
  fit <- UKLungDeaths %>%
    model(VAR(vars(mdeaths, fdeaths) ~ AR(2) + fourier(K = 5)))

  expect_equal(
    NROW(tidy(fit)),
    30
  )

  expect_s3_class(
    forecast(fit),
    "fbl_ts"
  )
})

test_that("VAR and VECM respect an explicit -1 in the formula", {
  fit <- UKLungDeaths %>%
    mutate(x = seq_along(mdeaths)) %>%
    model(
      var_minus = VAR(vars(mdeaths, fdeaths) ~ x - 1 + AR(2)),
      var_zero = VAR(vars(mdeaths, fdeaths) ~ x + 0 + AR(2)),
      vecm_minus = VECM(vars(mdeaths, fdeaths) ~ -1 + AR(2)),
      vecm_zero = VECM(vars(mdeaths, fdeaths) ~ 0 + AR(2))
    )

  expect_equal(tidy(fit$var_minus[[1]]), tidy(fit$var_zero[[1]]))
  expect_equal(tidy(fit$vecm_minus[[1]]), tidy(fit$vecm_zero[[1]]))
})
