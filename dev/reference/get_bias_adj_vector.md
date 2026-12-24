# Calculate Recruitment Bias Adjustment Ramp

Calculate Recruitment Bias Adjustment Ramp

## Usage

``` r
get_bias_adj_vector(years, do_rec_bias_ramp, bias_years, max_bias_adj)
```

## Arguments

- years:

  Numeric vector of model years.

- do_rec_bias_ramp:

  Logical: `TRUE` applies the ramp, `FALSE` or `NULL` returns all 1. The
  integer flag 0 / 1 of earlier versions still works and warns
  (`opal_fn_integer_code_deprecated`).

- bias_years:

  Numeric vector of length 4 defining the ramp (ascend start, plateau
  start, plateau end, descend end).

- max_bias_adj:

  Numeric scalar for the maximum bias adjustment fraction.

## Value

A numeric vector of length `length(years)` containing the bias
adjustment scalars.

## Details

The four-point ramp is that of Stock Synthesis, after Methot and Taylor
(2011).

## References

Methot, R.D. and Taylor, I.G. 2011. Adjusting for bias due to
variability of estimated recruitments in fishery assessment models. Can.
J. Fish. Aquat. Sci. 68: 1744-1760.
[doi:10.1139/f2011-092](https://doi.org/10.1139/f2011-092)
