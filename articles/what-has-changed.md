# What has changed

`EpiSewer` is still under active development, and new versions sometimes
require changes to existing code. This vignette gives an overview of the
most important breaking changes and shows how to update your code,
starting with the most recent version. For a complete list of changes,
including new features and bug fixes, see the
[changelog](https://adrian-lison.github.io/EpiSewer/news/index.html).

## Version 0.1.0

### The noise distribution is specified in the noise component

The parametric distribution of the measurements was previously an
argument of
[`concentrations_observe()`](https://adrian-lison.github.io/EpiSewer/reference/concentrations_observe.md).
It is now specified in the noise component, because the available
distributions depend on the noise model.

Before:

``` r

model_measurements(
  concentrations = concentrations_observe(distribution = "log-normal"),
  noise = noise_estimate()
)
```

Now:

``` r

model_measurements(
  concentrations = concentrations_observe(),
  noise = noise_estimate(distribution = "log-normal")
)
```

The default is still `"gamma"`, so you don’t have to change anything if
you never specified a distribution. When using a noise model for digital
PCR (see below), `EpiSewer` selects a suitable distribution
automatically.

### There are two noise models for digital PCR

[`noise_estimate_dPCR()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate_dPCR.md)
previously estimated the parameters of the dPCR assay, i.e. the number
of partitions and the conversion factor, using priors. It now assumes
that these parameters are known, which makes model fitting faster. If
you only have a rough idea of the assay parameters, you can use the new
function
[`noise_estimate_dPCR_params()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate_dPCR_params.md),
which estimates them jointly with the rest of the model.

Before:

``` r

noise_estimate_dPCR(
  total_partitions_prior_mu = 20000,
  total_partitions_prior_sigma = 5000,
  volume_scaled_prior_mu = 1e-5,
  volume_scaled_prior_sigma = 4e-5
)
```

Now, if the assay parameters are known:

``` r

noise_estimate_dPCR(
  max_partitions = 25000,
  partition_loss_mean = 0.2,
  volume_scaled = 1e-5
)
```

Now, if the assay parameters are uncertain:

``` r

noise_estimate_dPCR_params(
  max_partitions_prior_lower = 20000,
  max_partitions_prior_upper = 30000,
  partition_loss_mean_prior_lower = 0.05,
  partition_loss_mean_prior_upper = 0.3,
  volume_scaled_prior_lower = 1e-6,
  volume_scaled_prior_upper = 1e-4
)
```

Note that the number of partitions is now described by the maximum
number of partitions, which is usually provided by the manufacturer of
the dPCR system, and by the proportion of partitions that are lost. In
the example with known parameters, a maximum of 25000 partitions and a
mean loss of 20% correspond to 20000 valid partitions on average.

**If you used
[`noise_estimate_dPCR()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate_dPCR.md)
without any arguments, your code will still run, but the assay
parameters are now fixed to default values.** We therefore recommend
checking whether these values are suitable for your assay, or switching
to
[`noise_estimate_dPCR_params()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate_dPCR_params.md).

### Outliers are modeled by default

`EpiSewer` now accounts for outliers in the measurements by default,
because unusually high concentrations can otherwise distort the
estimated transmission dynamics.

The new default is equivalent to:

``` r

model_sampling(outliers = outliers_estimate())
```

We recommend using the new default, so you don’t have to change your
code. Note that results can differ from earlier versions, however. If
close comparability with earlier results is important, you can still
turn off the outlier model via
[`outliers_none()`](https://adrian-lison.github.io/EpiSewer/reference/outliers_none.md).

## Version 0.0.4

### Gaussian processes are the default smoothing prior for Rt

The effective reproduction number is now smoothed using Gaussian
processes by default, which is faster and gives more robust estimates in
real time than the smoothing splines used previously.

The new default is equivalent to:

``` r

model_infections(R = R_estimate_gp())
```

We recommend using the new default here as well. Smoothing splines are
still available via
[`R_estimate_splines()`](https://adrian-lison.github.io/EpiSewer/reference/R_estimate_splines.md),
but they were also revised in this version (see below), so their results
will not be identical to those from earlier versions.

### Arguments of the Rt smoothing priors have new names

The arguments of
[`R_estimate_rw()`](https://adrian-lison.github.io/EpiSewer/reference/R_estimate_rw.md),
[`R_estimate_ets()`](https://adrian-lison.github.io/EpiSewer/reference/R_estimate_ets.md),
and
[`R_estimate_splines()`](https://adrian-lison.github.io/EpiSewer/reference/R_estimate_splines.md)
were renamed to make them more consistent. For example, the prior for Rt
at the start of the time series is now specified in the same way for all
three functions.

Before:

``` r

R_estimate_rw(intercept_prior_mu = 1, intercept_prior_sigma = 0.8)

R_estimate_ets(level_prior_mu = 1, level_prior_sigma = 0.8)

R_estimate_splines(
  knot_distance = 7,
  coef_intercept_prior_mu = 1, coef_intercept_prior_sigma = 0.8
)
```

Now:

``` r

R_estimate_rw(R_start_prior_mu = 1, R_start_prior_sigma = 0.8)

R_estimate_ets(R_start_prior_mu = 1, R_start_prior_sigma = 0.8)

R_estimate_splines(
  knot_distance_local = 7, knot_distance_global = 28,
  R_start_prior_mu = 1, R_start_prior_sigma = 0.8
)
```

The splines now have two knot distances, because short-term and
long-term changes in transmission are modeled by separate splines. The
priors for the variability of Rt over time were also revised and cannot
be translated directly. If you customized them, please see the
documentation of the respective function for the new arguments.
