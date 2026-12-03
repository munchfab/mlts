# Residuals for Multilevel Latent Time Series Models

Calculate observed-minus-predicted residuals on the original observation
scale from a fitted `mlts` model. Return posterior summaries or
residuals calculated separately for each posterior draw.

## Usage

``` r
mlts_residuals(
  fit_obj,
  ts,
  summary = TRUE,
  se = TRUE,
  ci = TRUE,
  ci_level = 0.95,
  output = "data.frame"
)
```

## Arguments

- fit_obj:

  A fitted model object of class `mlts.fit`, as returned by
  [`mlts_fit`](https://munchfab.github.io/mlts/reference/mlts_fit.md).
  Required; no default.

- ts:

  Character vector of time-series variable names in `fit_obj$data`, in
  the order used by the fitted model, including time-varying predictors.
  Required; no default. Output labels use the first `D_cen` entries,
  where `D_cen = fit_obj$standata$D_cen`.

- summary:

  Logical. If `TRUE` (default), return posterior mean residuals and
  optionally posterior standard errors and credible intervals. If
  `FALSE`, return an array containing residuals for individual draws.

- se:

  Logical. If `TRUE` (default), include posterior standard deviations in
  the summarized `"data.frame"` output. Ignored when `summary = FALSE`;
  disabled when person-specific draws are unavailable.

- ci:

  Logical. If `TRUE` (default), include equal-tailed credible intervals
  in the summarized `"data.frame"` output. Ignored when
  `summary = FALSE`; disabled when person-specific draws are
  unavailable.

- ci_level:

  Numeric scalar between 0 and 1 specifying the credible interval
  probability. Defaults to `0.95`. Used only when credible intervals are
  calculated.

- output:

  Character string specifying the output format: `"data.frame"`
  (default) or `"matrix_list"`. The latter requires `summary = TRUE` and
  returns point estimates only. With `summary = FALSE`, use
  `"data.frame"`; the returned object is nevertheless a list containing
  an array and an index data frame.

## Value

Let `M` be `nrow(fit_obj$data)`, `N` the number of individuals, `D_cen`
the number of modeled outcomes, and `S` the number of extracted
posterior draws across chains (one in fallback mode). The return value
depends on `summary` and `output`:

- `summary = TRUE, output = "data.frame"`:

  A data frame with `M` rows, columns `ID` and `obs_index`, and one
  `<variable>_resid` column per outcome. Optional `<variable>_se`,
  `<variable>_lower`, and `<variable>_upper` columns contain posterior
  standard deviations and credible limits. `ID` contains the stored
  numeric individual IDs from `fit_obj$data$num_id`; `obs_index` counts
  observations within each individual from one.

- `summary = TRUE, output = "matrix_list"`:

  An unnamed list of length `N`, in fitted individual order. Element `i`
  is a numeric matrix with `N_obs_id[i]` rows and `D_cen` columns
  containing point residuals. Columns are named using
  `ts[seq_len(D_cen)]`, without suffixes. No SEs, credible limits, or
  index columns are returned.

- `summary = FALSE`:

  A list with components `residuals` and `index`. `residuals` is a
  numeric array with dimensions `S` by `M` by `D_cen`, corresponding to
  draws, observations, and outcomes. Its third dimension is named using
  `ts[seq_len(D_cen)]`. `index` is an `M`-row data frame with columns
  `ID` and `obs_index`, identifying the observations along the second
  array dimension.

## Details

The function calls
[`mlts_predict`](https://munchfab.github.io/mlts/reference/mlts_predict.md)
with `summary = FALSE` and subtracts each draw-specific prediction from
the corresponding observed outcome in `fit_obj$data`. Residuals are
therefore on the original observation scale and are not standardized.
Predictions include the person-specific mean, dynamic predictor effects,
and, for residual dynamic structural equation models, the
contemporaneous effects restored by
[`mlts_predict()`](https://munchfab.github.io/mlts/reference/mlts_predict.md).
No new innovations are simulated.

With full posterior draws available, `summary = TRUE` averages residuals
across draws. The reported SE is their posterior standard deviation, not
a Monte Carlo standard error or the residual standard deviation across
time. Credible limits are residual quantiles at `(1 - ci_level) / 2` and
`1 - (1 - ci_level) / 2`. These summaries describe uncertainty induced
by the model parameters with the observed outcomes held fixed. They are
not posterior predictive intervals for new observations.

If the model contains random parameters but person-specific `b_free`
draws are unavailable, as when fitted with
`monitor_person_pars = FALSE`,
[`mlts_predict()`](https://munchfab.github.io/mlts/reference/mlts_predict.md)
issues a warning and calculates predictions using posterior mean
person-specific parameters and, when present, posterior mean fixed
parameters. This requires those posterior means to be available in the
fitted Stan object. Residuals then equal observations minus these single
predictions. For nonlinear parameter combinations, these need not equal
posterior mean residuals. Posterior SEs and credible intervals are
disabled because a single parameter-based calculation does not provide a
distribution across draws. With `summary = FALSE`, the draw dimension
has length one.

The first `fit_obj$standata$maxLag` observations of every individual
have `NA` residuals and uncertainty summaries because lagged predictions
are unavailable. These rows are retained in all output formats. Missing
observations or predictors can also produce missing residuals; no
missing values are imputed.

Only the `D_cen` modeled, within-person-centered outcomes are returned.
Latent multi-indicator models are not supported and cause an error.
Calculations use the stored observations and do not accept new data or
apply censoring adjustments. The implementation assumes contiguous
individual records consistent with the fitted observation counts, and
each individual must have more observations than the maximum lag. When
`summary = FALSE`, `se`, `ci`, and `ci_level` are ignored; a warning is
issued if `se` or `ci` is `TRUE`.

## See also

[`mlts_fit`](https://munchfab.github.io/mlts/reference/mlts_fit.md),
[`mlts_predict`](https://munchfab.github.io/mlts/reference/mlts_predict.md),
[`mlts_pp_check`](https://munchfab.github.io/mlts/reference/mlts_pp_check.md).
