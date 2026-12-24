# Check for identifiability of fixed effects

Calculates the matrix of second-derivatives of the marginal likelihood
with respect to fixed effects, to see if any linear combinations are not
estimable (i.e. cannot be uniquely estimated conditional upon model
structure and available data, e.g., resulting in a likelihood ridge and
singular, non-invertable Hessian matrix)

## Usage

``` r
check_estimability(obj, h)
```

## Arguments

- obj:

  The compiled object

- h:

  optional argument containing pre-computed Hessian matrix

## Value

A tagged list of the hessian and the message

## Details

Adapted from `check_estimability()` of the TMBhelper package by James
Thorson (<https://github.com/kaskr/TMB_contrib_R>, file
`TMBhelper/R/check_estimability.R`, version 1.4.0, commit `d275e52`;
GPL-3). opal checks the absolute gradient and reports its maximum, and
switches `tracemgc` off while it runs.
