# fable (development version)

## New features

* Added `TBATS()`, an exponential smoothing state space model with Box-Cox
  transformation, ARMA errors, and trigonometric (Fourier) representations of
  trend and seasonal components, following De Livera, Hyndman & Snyder
  (2011). A single `TBATS()` model covers both the "BATS" and "TBATS"
  variants described in the original methodology paper.
* `ARIMA()`, `ETS()`, `RW()`, `NAIVE()`, `SNAIVE()`, `AR()`, `MEAN()`, 
  `TSLM()`, `THETA()` and `TBATS()` models can now be extended with new data
  via `stream()`, which updates the fitted model without re-estimating its 
  coefficients by only needing to process the new values.
* `ARFIMA()` models can now be extended with `stream()`. Previously, the
  ARIMA method was used on data that had not been fractionally differenced,
  silently giving incorrect results.

## Improvements

* Compatible with fabletools 1.0.0 (and still works with fabletools 0.8.0).
  The minimum required versions of R (4.1.0), rlang (1.0.0) and fabletools
  (0.8.0) have been raised.
* `AR()` now uses the history of `lag()` regressors when forecasting,
  simulating and streaming. Models using `lag()` that were estimated with
  fabletools 0.8.0 or earlier must be re-estimated.
* `stream()` for models with `lag()` regressors requires fabletools 1.0.0 or
  later.
* `VARIMA()` now supports model selection by minimising the specified 
  information criterion (`ic`) when `p` or `q` are not uniquely specified. This
  identification method can be directly used with 
  `identification = "ic_search"` (#446).
* `RW()`, `NAIVE()` and `SNAIVE()` now forecast from the most recent
  non-missing value of each lag when the series ends with missing values,
  as the forecast package does, rather than forecasting missing values.
* `RW()`, `NAIVE()` and `SNAIVE()` now estimate `sigma2` as the mean squared
  residual (adjusted for an estimated drift), as the forecast package does and
  consistent with the analytic forecast intervals. Previously the residuals
  were centred, which understated `sigma2` and the spread of `generate()`.
* `forecast()` for `MEAN()` models gains an `approx_normal` argument. Setting
  `approx_normal = FALSE` gives Student's t forecast distributions, matching
  `forecast::meanf()`.
* `CROSTON()` now starts optimising from the first interval
  (`interval(method = "naive")`) and smoothing parameters of 0.1, matching the
  defaults of `forecast::croston_model()`.
* `refit(<AR>, reestimate = FALSE)` now retains the standard errors of the
  fixed coefficients.
* Faster `ETS()` estimation, by checking the admissibility of seasonal model
  parameters in compiled code and not storing the state path while optimising
  (backport from the forecast package).

## Bug fixes

* Fixed `RW()` failing with text lags such as `lag("year")`, and `RW()` and
  `SNAIVE()` accepting lags that are not positive (or not seasonal) after
  rounding to an integer.
* Fixed automatic `ARIMA()` applying first differences at the seasonal lag
  (and discarding seasonal differences) when checking for constant
  differenced data, which gave incorrect drift for trending seasonal series
  and missed exactly seasonal data.
* Fixed the information criteria of `ARIMA()` models estimated with
  `method = "CSS"` (including approximated model selection), which used an
  incorrect offset that ignored seasonal differencing and the series length.
* Fixed `ARIMA()` counting missing values as observations when computing
  `sigma2`, AICc and BIC (backport from the forecast package).
* Fixed `ARIMA()` and `NNETAR()` not detecting constant data when the series
  contains missing values.
* Fixed `NNETAR()` with `AR(p = 0)` using the response itself as an input (lag
  0). Specifying both `p = 0` and `P = 0` is now an error.
* Fixed `generate()` for `AR()` models simulating paths that were not centred
  on the forecasts, and failing when a regressor is named `x`.
* Fixed `ARFIMA()` forecasts and simulations only using the most recent
  observations when fractionally integrating, which biased the forecasts.
* Fixed `ARFIMA()` fitted values, which fractionally integrated the fitted
  values of the differenced series rather than subtracting the innovation
  residuals from the data.
* Fixed `CROSTON()` forecasts using the second last smoothed demand rate
  when the series ends with a non-zero value (backport from the forecast
  package).
* Fixed `ETS()` optimisation with `opt_crit` other than `"lik"` treating a
  failed recursion (such as a negative multiplicative trend) as a perfect fit
  (backport from the forecast package).
* `CROSTON()` now gives an informative error when the series contains missing
  values (backport from the forecast package).
* Fixed `ETS()` forecast means and intervals for damped multiplicative
  seasonal models with multiplicative errors (ETS(M,Ad,M)) ignoring the
  damping parameter (backport from the forecast package).
* Fixed `ETS()` treating parameters as admissible when the polynomial root
  search used to check them fails (backport from the forecast package).
* Fixed `THETA()` failing to estimate when multiplicative seasonal indexes are
  close to zero, which now falls back to the non-seasonal Theta method as
  intended. Additive seasonal components close to zero are no longer
  rejected.
* Fixed `MEAN()` forecast intervals counting missing observations in the
  sample size, making them too narrow (backport from the forecast package).
* Fixed `RW()` and `SNAIVE()` with a fixed drift (`drift(fixed = )`) failing to
  forecast and simulating missing values.
* Fixed `generate()` for `RW()` and `SNAIVE()` models with drift using the same
  simulated drift for every path, which made simulated forecast intervals too
  narrow.
* Fixed `refit(<TSLM>, reestimate = FALSE)` not updating the residual degrees
  of freedom when the new data has a different length to the training data,
  giving incorrect `sigma2`, standard errors and forecast intervals.
* Fixed fixed regression coefficients in `AR()` (including those used by 
  `refit(reestimate = FALSE)`) being incorrectly rescaled by the standard 
  deviation of the response.
* Fixed `refit(<ARFIMA>)` duplicating the `mu` and `d` coefficients.
* `ARIMA()` now fits a model when all exogenous regressors are dropped.
  Forecasts, simulations and fixed-coefficient refits use the retained regressors.

# fable 0.5.0

## New features

* Added `ARFIMA()` model.
* Added `fracdiff()` and `fracdiffinv()` functions for fractional
  differencing and integration.

## Improvements

* `ETS()` now supports missing values.
* Improved `ARIMA()` with constant time series after differencing (#417).
* Documentation improvements.

## Bug fixes

* Fixed `VARIMA()` not working with integer data.
* More robust calculations of `ARIMA()` AR and MA roots (#417).
* Fixed `refit()` method for `ETS()` models applying transformations twice (#407).
* Fixed recycling warning in `generate()` method for `SNAIVE()` models (#436).
* Fixed automatic `ARIMA()` with `approximation = TRUE` storing incorrect model 
  specifications when secondary MLE model estimates are all rejected (#412).

# fable 0.4.1

## Bug fixes

* Fix indexing error of short-run exogenous regressors in the `VECM()` model.
* Fix `generate()` method for `VECM()` models producing array errors.

# fable 0.4.0

## New features

* Added `generate()` and `IRF()` methods for VAR models.
* Added `IRF()` method for ARIMA models.
* Added `VECM()` and `VARIMA()` models.

## Improvements

* Documentation improvements.

# fable 0.3.4

Small patch to resolve issues in C++ R headers.

## Improvements

* Documentation improvements.

# fable 0.3.3

Small patch to resolve CRAN check issues.

## Improvements

* Documentation improvements.

## Bug fixes

* Fixed `generate(<ARIMA>)` method for some variable names.
* Fixed df in `generate(<TSLM>)`.

# fable 0.3.2

## Improvements

* Documentation improvements.
* Added `approx_normal` argument to `forecast(<TSLM>)`. This allows you to
  optionally return forecasts from the more appropriate Student's T distribution
  instead of approximating to a Normal distribution. The default behaviour 
  remains the same, which is to provide approximate Normal distribution 
  forecasts which are nicer to work with in model combination and reconciliation
  (#343).
* `ETS()` will now ignore the smoothing parameter's range when specific 
  parameter value is given (#317).
* Modified initial parameter values for `ETS()` when bounds = "admissible".
* Updated RW forecasts to use an unbiased estimate of sigma2 (#368).

## Bug fixes

* Fixed issue with characteristic equation test for admissibility of ETS 
  parameters (#341).
* Fixed ARIMA selecting differences that don't satisfy the `order_constraint` 
  (#360).
* Fixed issue with forecasting ARIMA models with intercept and exogenous 
  regressors.
* Fixed issue with VAR models not storing lagged regressor data for forecasting.


# fable 0.3.1

Small release to resolve check issues with the development and patched versions 
of R. The release includes some minor improvements to the output consistency of
initial states in `ETS()` models, the passing of arguments in `ARIMA()` models,
and handling of missing values in `NNETAR()`.

## Improvements

* Display of ETS initial states now use a `state[t]` notation to describe the
  state's position in time (#329, #261).
* Allowed specifying `method` argument in `ARIMA()` (#330).
* Improved handling of missing values in `NNETAR()` (#327).

## Bug fixes

* Fixed error with forecasting and simulating from `NNETAR()` estimated using
  a short series (#326).
* Fixed `AR()` fitted values not being re-scaled to match original data (#318).

# fable 0.3.0

The release of fabletools v0.3.0 introduced general support for computing h-step 
ahead fitted values, using the `hfitted(<mdl>, h = ???)` function. This release
adds model-specific `hfitted()` support to ARIMA and ETS models for improved
performance and accuracy.

This release adds improved support for refitting models, largely in thanks to
contributions by @Tim-TU.

It is also now possible to specify an arbitrary model selection criterion 
function for automatic `ARIMA()` model selection.

## New features

* Added `refit()` method for NNETAR, MEAN, RW, SNAIVE, and NAIVE models 
  (#287, #289, #321. @Tim-TU).
* Added `hfitted()` method for ETS and ARIMA, this allows fast estimation of 
  h-step ahead fitted values.
* Added `generate()` method for AR, the `forecast()` method now supports
  bootstrap forecasting via this new method.

## Improvements

* Added the `selection_metric` argument to `ARIMA()`, which allows more control
  over the measure used to select the best model. By default this function will
  extract the information criteria specified by the `ic` argument.
* Added `trace` argument for tracing the selection procedure used in `ARIMA()`

## Bug fixes

* Fixed unnecessary warning when forecasting short horizons using `NNETAR()`.
* Fixed `generate()` method for NNETAR models when data isn't scaled (#302).
* Fixed `refit.ARIMA()` re-selecting constant instead of using the provided
  model's constant usage.
* Fixed use of exogenous regressors in `AR()` models.

# fable 0.2.1

This release coincides with v0.2.0 of the fabletools package, which contains
some substantial changes to the output of `forecast()` methods.
These changes to fabletools emphasise the distribution in the fable 
object. The most noticeable is a change in column names of the fable, with the
distribution now stored in the column matching the response variable, and the
forecast mean now stored in the `.mean` column. 
For a complete summary of these changes, refer to the fabletools v0.2.0 release
news: https://fabletools.tidyverts.org/news/index.html

## New features

* Added the `THETA()` method.

## Improvements

* Forecasts distributions are now provided by the distributional package. They
  are now more space efficient and allows calculation of distributional 
  statistics including the `mean()`, `median()`, `variance()`, `quantile()`,
  `cdf()`, and  `density()`.
* The uncertainty of the drift parameter in random walk models (`RW()`, 
  `NAIVE()` and `SNAIVE()`) is now included in data generated with `generate()`.
* Added Syntetos-Boylan and Shale-Boylan-Johnston variants of `CROSTON()` method.
* Performance improvements.

## Bug fixes

* Fixed issue with approximation being used when refitting ARIMA models and when
  a specific model is requested.
* Fixed `glance()` for `TSLM()` models when the data contains missing values.
* Fixed typo in `glance()` output of `ETS()` models.

## Breaking changes

* The sample path means are now used instead of analytical means when forecasts 
  are produced from sample paths.

# fable 0.2.0

## Improvements

* Added autoregressive modelling with `AR()`.
* Better handling of rank deficiency in `ARIMA()`.
* Added `generate.ARIMA()` method.
* Added bootstrap forecast paths for `ARIMA()` models.
* `ARIMA()` specials now allow specifying fixed coefficients via the `fixed` argument.
* Documentation improvements.

# fable 0.1.2

## Improvements

* Added `CROSTON()` for Croston's method of intermittent demand forecasting.
* Documentation improvements

## Bug fixes

* Fixed NNETAR & VAR handling of missing values (#215).
* Fix ETS forecasting with forecast horizons less than the seasonal period (#219).
* Fixed season() special for non-seasonally based time indices (#220)
* Fix issue with simulation forecasting from damped ETS models.

# fable 0.1.1

## Improvements

* Added interpolation method for `MEAN()` model (#203).
* Added rolling mean option for `MEAN()` model (#204).

## Bug fixes

* Corrected forecast standard error for drift models.

# fable 0.1.0

* First release.

## New features

* Support for 9 models and relevant methods: `ARIMA`, `ETS`, `TSLM`, `MEAN`, `RW`, `NAIVE`, `SNAIVE`, `NNETAR`, `VAR`.
