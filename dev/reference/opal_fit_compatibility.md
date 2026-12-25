# Check compatibility of a saved opal fit

Check compatibility of a saved opal fit

## Usage

``` r
opal_fit_compatibility(x)
```

## Arguments

- x:

  An `opal_fit` object.

## Value

A list containing `compatible`, `errors`, and `warnings`.

## Details

A warning says that the model code of the saved fit is not that of this
version, and which versions they are. A fit saved by another version
with the same model gives no warning; `saved` and `current` in the
result hold both versions.
