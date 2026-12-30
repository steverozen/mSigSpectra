# Stop if class strings are not rows of the spectrum row order

Stop if class strings are not rows of the spectrum row order

## Usage

``` r
check_type_strings(
  type_strings,
  row_order,
  column_name,
  row_order_name,
  to_open_intervals = NULL,
  converter_name = NULL,
  sample_id = "this sample"
)
```

## Arguments

- type_strings:

  Character vector of class strings from the input, such as a `Koh_476`,
  `Koh_89` or `COSMIC_83` column.

- row_order:

  Character vector of the spectrum's canonical class strings, from
  [`catalog_row_order`](https://steverozen.github.io/mSigSpectra/reference/catalog_row_order.md).

- column_name:

  Name of the column holding `type_strings`, used in the error message.

- row_order_name:

  Name of the
  [`catalog_row_order()`](https://steverozen.github.io/mSigSpectra/reference/catalog_row_order.md)
  element, used in the error message.

- to_open_intervals:

  Function converting closed-interval class strings to the open-interval
  convention, or `NULL` for a classification that has no such
  convention, such as COSMIC 83.

- converter_name:

  Name of `to_open_intervals`, used in the error message.

- sample_id:

  Sample identifier, used in the error message.

## Value

Invisibly `TRUE`. Called for the error it raises.
