# Convert normalized opal posterior draws to a tmbfit

Convert normalized opal posterior draws to a tmbfit

## Usage

``` r
opal_as_tmbfit(x)
```

## Arguments

- x:

  An `opal_obj` or `opal_fit` with MCMC output, or an `opal_mcmc`
  object.

## Value

A list inheriting from `tmbfit`. Parameter-only imported draws have an
unknown (`NA`) lp\_\_ column so SparseNUTS retains every parameter. It
no longer says of which model the draws are, nor the bias adjustment
that they were sampled with, so keep the object that has them.
