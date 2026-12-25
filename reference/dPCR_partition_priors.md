# Compute the dPCR partition priors from the arguments of a noise helper

This function computes the same priors as the dPCR noise component and
returns the numeric prior vectors as they appear in `job$data`. It is
used by
[`plot_prior_partitions()`](https://adrian-lison.github.io/EpiSewer/reference/plot_prior_partitions.md)
to plot the priors of a noise component before model fitting.

## Usage

``` r
dPCR_partition_priors(args)
```
