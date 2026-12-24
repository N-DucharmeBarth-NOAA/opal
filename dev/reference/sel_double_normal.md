# Double-normal selectivity as a function of length (SS3 pattern 24, full form)

All parameters are on the real line, making this parameterization
suitable for unconstrained optimization and AD. The length-bin vector
`x` is used to define natural scales for position and width parameters.

## Usage

``` r
sel_double_normal(x, par)
```

## Arguments

- x:

  Numeric vector of length-bin midpoints, or of ages for an age-based
  fishery (`sel_basis_f = 2`); see
  [`get_selectivity()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_selectivity.md).
  The values must be equally spaced, because `x[2] - x[1]` is used as
  the bin width.

- par:

  Numeric vector of length 6 containing selectivity parameters.

  `par[1]` (a)

  :   Peak location (real line). Transformed via `mean(x) + a * sd(x)`,
      so `a = 0` places the peak at `mean(x)`.

  `par[2]` (b)

  :   Plateau width (real line). Controls the distance from peak to the
      start of the descending limb via logistic transform of the
      available range:
      `peak + bin_width + (0.99 * max(x) - peak - bin_width) / (1 + exp(-b))`.

  `par[3]` (c)

  :   Ascending width (real line, log-space). Actual denominator =
      `exp(c) * sd(x)^2`.

  `par[4]` (d)

  :   Descending width (real line, log-space). Actual denominator =
      `exp(d) * sd(x)^2`.

  `par[5]` (e)

  :   Initial selectivity (real line, logit-space). Transformed via
      `1 / (1 + exp(-e))`, so `e = 0` gives initial selectivity of 0.5,
      large negative values give ~0, large positive values give ~1.

  `par[6]` (f)

  :   Final selectivity (real line, logit-space). Same transform as `e`.

## Value

Numeric vector of selectivity values in \[0, 1\].

## Details

Only the full form is implemented (e and f both active). The simplified
forms where e \<= -999 or f \<= -999 are not supported.

The code closely follows size-selectivity pattern 24 of Stock Synthesis
(Methot and Wetzel 2013): `SS_selex.tpl`, `case 24`,
<https://github.com/nmfs-ost/ss3-source-code> at commit `b2b0b03`
(public domain, CC0 1.0). opal's parameters are scaled by the mean and
SD of `x`, the initial and final selectivity are always used and the
apical selectivity is 1.

## References

Methot, R.D. Jr. and Wetzel, C.R. 2013. Stock synthesis: A biological
and statistical framework for fish stock assessment and fishery
management. Fish. Res. 142: 86-99.
[doi:10.1016/j.fishres.2012.10.012](https://doi.org/10.1016/j.fishres.2012.10.012)
