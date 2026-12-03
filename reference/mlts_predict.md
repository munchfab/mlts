# Predictions for Multilevel Latent Time Series Models

Calculate fitted conditional means on the original observation scale
from a fitted `mlts` model. Return posterior summaries or predictions
calculated separately for each posterior draw.

## Usage

``` r
mlts_predict(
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

  Logical. If `TRUE` (default), return posterior mean predictions and
  optionally posterior standard errors and credible intervals. If
  `FALSE`, return arrays containing predictions for individual draws.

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
  `"data.frame"`; the returned object is nevertheless a list of arrays
  and an index data frame.

## Value

Let `M` be `nrow(fit_obj$data)`, `N` the number of individuals, `D_cen`
the number of modeled outcomes, and `S` the number of extracted
posterior draws across chains (one in fallback mode). The return value
depends on `summary` and `output`:

- `summary = TRUE, output = "data.frame"`:

  A data frame with `M` rows, columns `num_id` and `obs_index`, and one
  `<variable>_pred` column per outcome. Optional `<variable>_se`,
  `<variable>_lower`, and `<variable>_upper` columns contain posterior
  standard deviations and credible limits. `num_id` is the stored
  numeric individual ID; `obs_index` counts observations within each
  individual from one.

- `summary = TRUE, output = "matrix_list"`:

  An unnamed list of length `N`, in fitted individual order. Element `i`
  is a numeric matrix with `N_obs_id[i]` rows and `D_cen` columns
  containing point predictions. Matrices have no variable column names.
  No SEs, credible limits, or index columns are returned.

- `summary = FALSE`:

  A list with components `mu`, `y_pred`, and `index`. Both arrays have
  dimensions `S` by `M` by `D_cen`, corresponding to draws,
  observations, and outcomes. `mu` contains dynamic conditional means
  and `y_pred` contains predictions on the original observation scale.
  Their third dimensions are named using `ts[seq_len(D_cen)]`. `index`
  is an `M`-row data frame with columns `ID` and `obs_index`,
  identifying the observations along the second array dimension.

## Details

Predictions are calculated for the observations stored in
`fit_obj$data`. For each posterior draw, modeled outcome variables are
centered using their person-specific means, whereas uncentered
predictors retain their observed values. The within-person conditional
mean is calculated from the model's predictor terms, including their
specified lags and product terms. The person-specific mean is then added
to obtain predictions on the original observation scale. Fixed
parameters are assigned according to group membership.

For residual dynamic structural equation models, contemporaneous effects
are removed before calculating the dynamic component and added back when
constructing predictions on the observation scale. The returned `mu`
component contains the dynamic conditional mean before adding
person-specific means and these contemporaneous effects. An outcome
without predictor terms has a dynamic conditional mean of zero.

No innovations are simulated. With posterior draws available, the
reported SE is the standard deviation of the conditional mean
predictions across draws, not a Monte Carlo standard error. Credible
limits are the posterior quantiles at `(1 - ci_level) / 2` and
`1 - (1 - ci_level) / 2`. These quantities describe parameter
uncertainty in fitted conditional means, rather than posterior
predictive uncertainty for new observations.

If the model contains random parameters but person-specific `b_free`
draws are unavailable, as when fitted with
`monitor_person_pars = FALSE`, a warning is issued. Predictions are then
calculated once using posterior mean person-specific parameters and,
when present, posterior mean fixed parameters obtained from the fitted
Stan object. This requires those posterior means to be available. The
resulting prediction at posterior mean parameters need not equal the
posterior mean prediction. Because there is no distribution of
draw-specific predictions in this mode, posterior SEs and credible
intervals cannot be computed and are disabled. With `summary = FALSE`,
the draw dimension has length one.

The first `fit_obj$standata$maxLag` observations of every individual are
retained as `NA`, including for outcomes with shorter individual lag
requirements. Rows follow the stored data order; the implementation
assumes contiguous individual records consistent with the fitted
observation counts. Each individual must have more observations than the
maximum lag.

Only the `D_cen` modeled, within-person-centered outcomes are returned.
Latent multi-indicator models are not supported and cause an error. The
function does not accept new data or produce forecasts beyond the fitted
observations, impute missing observations, or apply censoring
adjustments. Missing input values can therefore propagate into
predictions. Draw-based uncertainty summaries require multiple posterior
draws. When `summary = FALSE`, `se`, `ci`, and `ci_level` are ignored; a
warning is issued if `se` or `ci` is `TRUE`.

## See also

[`mlts_fit`](https://munchfab.github.io/mlts/reference/mlts_fit.md),
[`mlts_residuals`](https://munchfab.github.io/mlts/reference/mlts_residuals.md),
[`mlts_posterior_sample`](https://munchfab.github.io/mlts/reference/mlts_posterior_sample.md).
