# Generics of R that opal has no method for yet

[`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
[`residuals()`](https://rdrr.io/r/stats/residuals.html) of an `opal_obj`
stop with an error that names what there is. Without these methods
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) would give an
error of base R, and the other two `NULL`.

## Usage

``` r
# S3 method for class 'opal_obj'
plot(x, ...)

# S3 method for class 'opal_obj'
fitted(object, ...)

# S3 method for class 'opal_obj'
residuals(object, ...)
```

## Arguments

- x, object:

  An `opal_obj`.

- ...:

  Not used.

## Value

Nothing: an error of class `opal_engine_unsupported` for an object of
the new engine (`opal_setup(engine = "event_walk")`), and of class
`opal_no_method` for one of the engine of opal 0.2.0.
