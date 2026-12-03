# Fit Bayesian Multilevel Manifest or Latent Time-Series Models

Fit Bayesian Multilevel Manifest or Latent Time-Series Models

## Usage

``` r
mlts_fit(
  model,
  data = NULL,
  id,
  group = NULL,
  ts,
  covariates = NULL,
  outcomes = NULL,
  outcome_pred_btw = NULL,
  center_covs = TRUE,
  time = NULL,
  tinterval = NULL,
  beep = NULL,
  days = NULL,
  n_overnight_NAs,
  max_NA_seq = NULL,
  na.rm = FALSE,
  iter = 500,
  chains = 2,
  cores = 2,
  monitor_person_pars = FALSE,
  monitor_all_pars = FALSE,
  get_SD_latent = FALSE,
  fit_model = TRUE,
  print_message = TRUE,
  print_warning = TRUE,
  check_within_variance = TRUE,
  ...
)
```

## Arguments

- model:

  `data.frame`. Output of
  [`mlts_model`](https://munchfab.github.io/mlts/reference/mlts_model.md)
  and related functions.

- data:

  An object of class `data.frame` (or one that can be coerced to that
  class) containing data of all variables used in the model.
  Alternatively, a list object with simulated data created by `mlts_sim`
  can be entered directly and allows for comparison of estimates and
  true population paramter values used in the data generation.

- id:

  Character. The variable in `data` that identifies the observational
  cluster unit. Not necessary when `data` is a list object of simulated
  data generated with `mlts_sim`.

- group:

  Character. The variable in `data` that identifies the grouping
  variable across cluster units.

- ts:

  Character. The variable(s) in `data` that contain the time-series
  construct(s) or their indicator variable(s). If multiple constructs
  are provided in the `model`, multiple entries are necessary. Note that
  the order of variable names provided in `ts` has to match the
  specification made in the `model`. E.g., if multiple constructs (e.g.,
  `mlts_model(q = 2)`) are provided the order of variables names
  provided in `ts` determines which construct is referred to as mu_1,
  phi(1)\_11, etc..

- covariates:

  Named character vector. An optional named vector of characters to
  refer to predictors of random effects as specified in the `model`.
  Note that specifying `covariates` is only necessary if the respective
  variable name(s) in `data` differ from the variables names specified
  in `model`.

- outcomes:

  Named character vector. Similar to `covariates`, an optional named
  vector of characters to refer to outcome predicted by random effects
  as specified in the `model`. Note that specifying `outcomes` is only
  necessary if the respective variable name(s) in `data` differ from the
  outcome variable name(s) specified in `model`.

- outcome_pred_btw:

  Named character vector. Similar to `covariates`, an optional named
  vector of characters to refer to additional between-level variables
  entered as outcome predictor(s) as specified in the `model`. Note that
  specifying `outcome_pred_btw` is only necessary if the respective
  variable name(s) in `data` differ from the variable name(s) specified
  in `model`.

- center_covs:

  Logical. Between-level covariates used as predictors of random effects
  will be grand-mean centered before model fitting by default. Set
  `center_covs` to `FALSE` when including categorical predictors into
  the set of `covariates`. Note that in this case, additional continuous
  covariates should be grand-mean centered prior to using `mlts_fit`. If
  `group` is specified, covariates will be centered on their respective
  group mean.

- time:

  Character. The variable in `data` that contains the (continuous) time
  of observation.

- tinterval:

  The step interval for approximating equally spaced observations in
  time by insertion of missing values, to be specified with respect to
  the time stamp variable provided in time. Procedure for inserting
  missing values resembles the procedure for time shift transformation
  as described in Asparouhov, Hamaker, & Muthén (2018).

- beep:

  Character. The variable in `data` that contains the running beep
  number starting with 1 for each person.

- days:

  Optional. If a running beep identifier is provided via the `beep`
  argument and observations are nested within days (or similar grouping
  unit), the variable in `data` that contains the day identifier can be
  added to correct for overnight lags (see Details).

- n_overnight_NAs:

  Optional. The number of `NA` rows to add after the last observation of
  each day (if `days` is provided).

- max_NA_seq:

  Integer. Specify a maximum number of consecutive missing values. Can
  decrease estimation times drastically in the presence of very long
  sequences of missing values (e.g., when setting tinterval to values of
  small time steps).

- na.rm:

  logical. Per default, missing values remain in the data and will be
  imputed during model estimation. Set to `TRUE` to remove all rows with
  missing values in variables given in `ts`.

- iter:

  A positive integer specifying the number of iterations for each chain
  (including 50% used as warmup). The default is 500.

- chains:

  A positive integer specifying the number of Markov chains. The default
  is 2.

- cores:

  The number of cores to use when executing the Markov chains in
  parallel. The default is 2 (see
  [`stan`](https://mc-stan.org/rstan/reference/stan.html)).

- monitor_person_pars:

  Logical. Should person parameters (i.e., values of the latent
  variables) be stored? Default is FALSE.

- monitor_all_pars:

  Logical. Should all parameters be stored? Default is FALSE.

- get_SD_latent:

  Logical. Set to `TRUE` to obtain standardized estimates in
  multiple-indicator models.

- fit_model:

  Logical. Set to FALSE to avoid fitting the model which may be helpful
  to inspect prepared data used for model estimation (default = TRUE).

- print_message:

  Logical. Print messages based on defined inputs (default = TRUE).

- print_warning:

  Logical. Print warnings based on defined inputs (default = TRUE).

- check_within_variance:

  Logical. Set to `FALSE` to avoid initial checks to identify clusters
  with no within-cluster variance on any of the time series variables
  (not recommended).

- ...:

  Additional arguments passed to
  [`sampling`](https://mc-stan.org/rstan/reference/stanmodel-method-sampling.html).

## Value

An object of class `mltsfit`. The object is a list containing the
following components:

- model:

  the model object passed to `mlts_fit`

- data:

  the preprocessed data used for fitting the model

- param.labels:

  a `data.frame` that provides the names of parameters used in the stan
  model. These parameter names are necessary when running standard
  post-processing functions using `mlts_fit$stanfit`

- pop.pars.summary:

  a `data.frame` that contains summary statistics for all parameter in
  `model`

- person.pars.summary:

  if `monitor_person_pars = TRUE`, a `data.frame` containing summary
  statistics for cluster-specific parameters is provided

- standata:

  a `list` with the data as passed to
  [`sampling`](https://mc-stan.org/rstan/reference/stanmodel-method-sampling.html)

- stanfit:

  an object of class `stanfit` with the raw output created by
  [`sampling`](https://mc-stan.org/rstan/reference/stanmodel-method-sampling.html)

- posteriors:

  an `array` of the MCMC chain results for all parameters in `model`
  created by
  [`rstan::extract`](https://mc-stan.org/rstan/reference/stanfit-method-extract.html)
  with `dimnames` adapted to match the parameter names provided in
  `model`

## References

Asparouhov, T., Hamaker, E. L., & Muthén, B. (2018). Dynamic Structural
Equation Models. Structural Equation Modeling: *A Multidisciplinary
Journal*, *25*(3), 359–388.
[doi:10.1080/10705511.2017.1406803](https://doi.org/10.1080/10705511.2017.1406803)

## Examples

``` r
# \donttest{
# build simple vector-autoregressive mlts model for two time-series variables
var_model <- mlts_model(q = 2)

# fit model with (artificial) dataset ts_data
fit <- mlts_fit(
  model = var_model,
  data = ts_data,
  ts = c("Y1", "Y2"), # time-series variables
  id = "ID", # cluster identifier variable
  time = "time", # time variable
  tinterval = 1 # interval for approximation of equidistant measurements,
)
#> Time series variables as indicated by parameter subscripts: 
#>    1 --> Y1
#>    2 --> Y2
#> 
#>  Note that obtaining (standardized) estimates by cluster,
#>     requires settting `monitor_person_pars = TRUE`. However, keeping the default option
#>     (`monitor_person_pars = FALSE`) can improve sampling times.
#> Warning: There were 19 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
#> Warning: There were 2 chains where the estimated Bayesian Fraction of Missing Information was low. See
#> https://mc-stan.org/misc/warnings.html#bfmi-low
#> Warning: Examine the pairs() plot to diagnose sampling problems
#> Warning: The largest R-hat is NA, indicating chains have not mixed.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#r-hat
#> Warning: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#bulk-ess
#> Warning: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#tail-ess

# inspect model summary
summary(fit)
#> Time series variables as indicated by parameter subscripts: 
#>    1 --> Y1
#>    2 --> Y2
#> Data: 1100 observations in 55 IDs
#> Model convergence criteria: 
#>   Maximum Potential Scale Reduction Factor (PSR; Rhat): 1.137 (should be < 1.01)
#>   Minimum Bulk ESS: 12 (should be > 200, 100 per chain) 
#>   Minimum Tail ESS: 17 (should be > 200, 100 per chain) 
#>   Number of divergent transitions: 19 (should be 0) 
#> 
#> Posterior Summary Statistics
#> Fixed Effects:
#>                Mean    SD   2.5%  97.5%  Rhat Bulk_ESS Tail_ESS
#>         mu_1  0.779 0.152  0.504  1.068 1.009      171      217
#>         mu_2  0.312 0.189 -0.030  0.690 1.006      123       87
#>    phi(1)_11  0.353 0.040  0.275  0.448 1.099       17       31
#>    phi(1)_12 -0.107 0.043 -0.200 -0.027 1.017      176      164
#>    phi(1)_21  0.061 0.039 -0.014  0.140 1.027       63      154
#>    phi(1)_22  0.134 0.037  0.070  0.208 1.005      102      195
#>  ln.sigma2_1 -0.199 0.060 -0.314 -0.088 1.137       12       59
#>  ln.sigma2_2 -0.308 0.058 -0.427 -0.199 1.006       94      162
#>    r.zeta_12 -0.144 0.033 -0.205 -0.083 1.015      170      171
#> 
#> Random Effects SDs:
#>                     Mean    SD  2.5% 97.5%  Rhat Bulk_ESS Tail_ESS
#>         sigma_mu_1 1.022 0.106 0.843 1.228 1.008      116      125
#>         sigma_mu_2 1.311 0.147 1.058 1.677 1.026       70       74
#>    sigma_phi(1)_11 0.090 0.046 0.024 0.185 1.026       22      110
#>    sigma_phi(1)_12 0.230 0.048 0.145 0.330 1.035       76      111
#>    sigma_phi(1)_21 0.180 0.046 0.105 0.268 1.060       35      100
#>    sigma_phi(1)_22 0.177 0.049 0.091 0.277 1.110       15       78
#>  sigma_ln.sigma2_1 0.144 0.062 0.035 0.259 1.018       27       81
#>  sigma_ln.sigma2_2 0.293 0.072 0.131 0.426 1.016       51       61
#> 
#> Random Effects Correlations:
#>                            Mean    SD   2.5% 97.5%  Rhat Bulk_ESS Tail_ESS
#>                mu_1.mu_2 -0.120 0.128 -0.380 0.143 1.019      172      129
#>           mu_1.phi(1)_11 -0.031 0.299 -0.562 0.622 1.021       65       35
#>           mu_1.phi(1)_12  0.236 0.185 -0.111 0.585 1.005       96      161
#>           mu_1.phi(1)_21 -0.079 0.193 -0.429 0.319 1.015      149       73
#>           mu_1.phi(1)_22 -0.130 0.225 -0.529 0.289 1.025      111      165
#>         mu_1.ln.sigma2_1  0.129 0.258 -0.450 0.555 1.020      116      161
#>         mu_1.ln.sigma2_2  0.216 0.185 -0.131 0.622 1.012      104      132
#>           mu_2.phi(1)_11 -0.128 0.286 -0.610 0.421 1.024       98      130
#>           mu_2.phi(1)_12  0.048 0.177 -0.306 0.362 1.023      117      229
#>           mu_2.phi(1)_21  0.116 0.195 -0.258 0.540 1.052      117       75
#>           mu_2.phi(1)_22 -0.433 0.194 -0.755 0.046 1.011       82       65
#>         mu_2.ln.sigma2_1 -0.080 0.256 -0.578 0.414 0.999      156      212
#>         mu_2.ln.sigma2_2 -0.085 0.206 -0.456 0.293 1.016      128      137
#>      phi(1)_11.phi(1)_12  0.037 0.326 -0.637 0.734 1.021       74       17
#>      phi(1)_11.phi(1)_21  0.131 0.282 -0.443 0.607 1.008       85      117
#>      phi(1)_11.phi(1)_22  0.219 0.294 -0.496 0.733 1.039       38       72
#>    phi(1)_11.ln.sigma2_1  0.135 0.286 -0.433 0.624 1.014       75      249
#>    phi(1)_11.ln.sigma2_2 -0.020 0.294 -0.642 0.506 1.022       66       31
#>      phi(1)_12.phi(1)_21 -0.274 0.204 -0.625 0.158 1.009      107       90
#>      phi(1)_12.phi(1)_22  0.151 0.225 -0.274 0.568 1.031       68      238
#>    phi(1)_12.ln.sigma2_1  0.308 0.262 -0.241 0.814 1.021       87       70
#>    phi(1)_12.ln.sigma2_2 -0.060 0.203 -0.440 0.336 1.014       74      275
#>      phi(1)_21.phi(1)_22  0.221 0.231 -0.282 0.647 1.018       82      170
#>    phi(1)_21.ln.sigma2_1 -0.090 0.300 -0.644 0.541 1.028       47       57
#>    phi(1)_21.ln.sigma2_2 -0.320 0.249 -0.776 0.176 1.124       18       72
#>    phi(1)_22.ln.sigma2_1  0.217 0.315 -0.497 0.760 1.070       55       96
#>    phi(1)_22.ln.sigma2_2 -0.081 0.282 -0.587 0.411 1.045       43      152
#>  ln.sigma2_1.ln.sigma2_2 -0.116 0.272 -0.654 0.390 1.071       26       31
#> 
#> Samples were drawn using NUTS on Thu Dec  3 07:53:31 2026.
#> For each parameter, Bulk_ESS and Tail_ESS are measures of effective
#> sample size, and Rhat is the potential scale reduction factor
#> on split chains (at convergence, Rhat = 1).
# }
```
