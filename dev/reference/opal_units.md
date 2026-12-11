# Units accepted in the observation tables

`opal_units()` lists the unit names that
[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md)
accepts in `fleets$units`, `catch$units`, `indices$units` and
`compositions$bin_units`:

## Usage

``` r
opal_units(dimension = NULL)
```

## Arguments

- dimension:

  `NULL` for every unit, or one or more of `"mass"`, `"count"` and
  `"length"`; anything else is an error with class `opal_units_argument`
  (and `opal_condition`). `opal_units("mass")` includes `"weight"` and
  `opal_units("count")` includes `"numbers"`: they are valid catch,
  fleet and index units, but not bin units and not the model's unit
  settings, which take the named units only.

## Value

A data frame with one row per unit: `unit` (the name used in the
tables), `dimension`, `factor` (multiply by it to convert to `base`),
`base` (`"kg"`, `"n"` or `"cm"`) and `description`. `factor` and `base`
are `NA` for `"weight"` and `"numbers"`.

## Details

- mass: `"t"` (tonnes), `"kg"` (kilograms), `"lb"` (pounds);

- count: `"n"` (individuals), `"1000s"` (thousands of individuals);

- length: `"cm"` (centimetres), `"mm"` (millimetres), `"in"` (inches).

Catch, fleet and index units are a mass or a count. Bin units are a
length for length compositions and a mass for weight compositions.
`"weight"` and `"numbers"` (catch, fleet and index units) mean the data
are already in the model's units: weight in the units of the
length-weight relationship times the units of recruitment, numbers in
the units of recruitment. They are never converted, as in opal 0.2.0.

## See also

[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md)

## Examples

``` r
opal_units()
#>       unit dimension       factor base
#> 1   weight      mass           NA <NA>
#> 2  numbers     count           NA <NA>
#> 3        t      mass 1000.0000000   kg
#> 4       kg      mass    1.0000000   kg
#> 5       lb      mass    0.4535924   kg
#> 6        n     count    1.0000000    n
#> 7    1000s     count 1000.0000000    n
#> 8       cm    length    1.0000000   cm
#> 9       mm    length    0.1000000   cm
#> 10      in    length    2.5400000   cm
#>                                  description
#> 1   the model's weight units (no conversion)
#> 2  the model's numbers units (no conversion)
#> 3                                     tonnes
#> 4                                  kilograms
#> 5                                     pounds
#> 6                                individuals
#> 7                   thousands of individuals
#> 8                                centimetres
#> 9                                millimetres
#> 10                                    inches
opal_units("length")
#>   unit dimension factor base description
#> 1   cm    length   1.00   cm centimetres
#> 2   mm    length   0.10   cm millimetres
#> 3   in    length   2.54   cm      inches
```
