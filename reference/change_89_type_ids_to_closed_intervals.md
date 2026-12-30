# Rewrite 89-category class strings in the closed-interval convention

The inverse of
[`change_89_type_ids_to_open_intervals`](https://steverozen.github.io/mSigSpectra/reference/change_89_type_ids_to_open_intervals.md).
Rewrites every open-ended repeat-count suffix, such as `":R(5,)"`, as
the bounded form `":R(5,9)"`. It changes 23 of the 89 class strings.

The result is not the set of row names of a spectrum built before
mSigSpectra 0.1.4. Before 0.1.4 only one of the 89 classes,
`"Del(C):R(6,9)"`, was written in the bounded form. To compare a current
spectrum with such a spectrum, convert the row names of the older
spectrum with
[`change_89_type_ids_to_open_intervals`](https://steverozen.github.io/mSigSpectra/reference/change_89_type_ids_to_open_intervals.md),
which accepts both spellings.

The open form is canonical: it is what
[`catalog_row_order`](https://steverozen.github.io/mSigSpectra/reference/catalog_row_order.md)
holds, and what the functions that build spectra require. A spectrum
built with `clip_le_9 = TRUE` keeps the open form too (see
[`vcf_to_id_catalog`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md)).

## Usage

``` r
change_89_type_ids_to_closed_intervals(type_89_indel_type_identifiers)
```

## Arguments

- type_89_indel_type_identifiers:

  Character vector of 89-category class strings.

## Value

Character vector the same length as the input.

## Examples

``` r
change_89_type_ids_to_closed_intervals(c("Del(C):R(6,)", "Ins(C):R(7,)"))
#> [1] "Del(C):R(6,9)" "Ins(C):R(7,9)"
```
