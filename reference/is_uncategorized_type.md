# Which class strings mark a variant that could not be categorized

Which class strings mark a variant that could not be categorized

## Usage

``` r
is_uncategorized_type(x)
```

## Arguments

- x:

  Character vector of class strings, such as a `Koh_476`, `Koh_89` or
  `COSMIC_83` column.

## Value

Logical vector, `TRUE` where the string is a sentinel for an
uncategorized variant rather than a real mutation class.
