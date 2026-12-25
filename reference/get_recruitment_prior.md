# Recruitment prior

Calculates the prior for the recruitment deviations.

## Usage

``` r
get_recruitment_prior(rdev, sigma_r, fixed = NULL)
```

## Arguments

- rdev:

  a `vector` of recruitment deviations.

- sigma_r:

  recruitment standard deviation: one value, or one per deviation.

- fixed:

  an optional `list` with the `index` and `value` of deviations that the
  parameter map fixes. It is used only when RTMB simulates `rdev` as a
  random effect: the fixed deviations keep these values and the others
  are drawn. It never changes the prior.

## Value

negative log-prior (scalar).
