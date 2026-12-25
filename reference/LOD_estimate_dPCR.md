# Estimate a limit of detection model for digital PCR data

Pathogen concentrations below a certain threshold may not be detectable
and thus erroneously measured as 0. This option adjusts for a limit of
detection based on the statistical properties of digital PCR (dPCR) and
includes zero measurements in the likelihood.

In effect, zero measurements provide a signal that the concentration in
the respective sample was likely below the limit of detection, but we
don't know what the exact concentration was.

## Usage

``` r
LOD_estimate_dPCR(drop_prob = 1e-10)
```

## Arguments

- drop_prob:

  Probability for non-detection below which likelihood contributions of
  observed concentrations are dropped from LOD model. This avoids
  numerical issues of the LOD model at high concentrations (very small
  non-detection probabilities) that can otherwise affect sampling speed.
  Since these likelihood contributions will be virtually zero for almost
  all samples anyway, parameter estimates are practically not affected.

## Value

A `model_component` object that describes this part of the model
specification. You can pass it to the corresponding module function
(e.g.
[`model_measurements()`](https://adrian-lison.github.io/EpiSewer/reference/model_measurements.md)
or
[`model_infections()`](https://adrian-lison.github.io/EpiSewer/reference/model_infections.md)),
which is in turn passed to
[`EpiSewer()`](https://adrian-lison.github.io/EpiSewer/reference/EpiSewer.md).

## Details

The limit of detection is modeled using a hurdle model. The model uses
the number of partitions in the dPCR reaction and the conversion factor
as defined and estimated by
[`noise_estimate_dPCR()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate_dPCR.md).
It can therefore only be used together with
`noise = noise_estimate_dPCR()` or
`noise = noise_estimate_dPCR_params()` in
[`model_measurements()`](https://adrian-lison.github.io/EpiSewer/reference/model_measurements.md).

## See also

Other LOD models:
[`LOD_assume()`](https://adrian-lison.github.io/EpiSewer/reference/LOD_assume.md),
[`LOD_none()`](https://adrian-lison.github.io/EpiSewer/reference/LOD_none.md)
