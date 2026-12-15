# Clear opal's runtime cache

opal keeps the RTMB runtimes it builds
([`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md),
[`opal_rtmb()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md),
fits) so that later calls on the same object do not rebuild them. A
runtime holds its automatic-differentiation tapes, which for a model
with random effects can take hundreds of megabytes. `opal_clear_cache()`
drops every cached runtime and runs the garbage collector; runtimes are
rebuilt when next needed.

The cache keeps at most `getOption("opal.runtime_cache_size", 4)`
runtimes and drops the least recently used first, at the next cache
access. Set the option to a larger number (or `Inf`) to keep more, or to
`0` to keep none. Using an object whose runtime was dropped costs one
rebuild (about the time of
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md))
when its runtime is needed, e.g. by
[`opal_rtmb()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md).
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)
does not check an object again in the same session, even after its
runtime was dropped: neither an unfitted object's start nor a fit
attached or verified in the session.
[`opal_rtmb()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)
does not check a random-effect object's start again either; for a
fixed-effect object it evaluates the start once more (one evaluation),
and a stored fit's runtime is rebuilt and checked against the fit.
`opal_clear_cache()` also forgets which objects were checked.

## Usage

``` r
opal_clear_cache()
```

## Value

The number of cached runtimes dropped, invisibly.

## See also

[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md),
[`opal_rtmb()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)

## Examples

``` r
old <- options(opal.runtime_cache_size = 8)
getOption("opal.runtime_cache_size")
#> [1] 8
options(old)
opal_clear_cache()
```
