# Rewrite 89-category class strings in the closed-interval convention

The inverse of
[`change_89_type_ids_to_open_intervals`](https://steverozen.github.io/mSigSpectra/reference/change_89_type_ids_to_open_intervals.md).
Rewrites open-ended repeat-count suffixes such as `":R(5,)"` as the
bounded form `":R(5,9)"` that Koh et al. use, and that catalogs built
before mSigSpectra 0.1.4 carry. Use it to compare a current catalog with
stored or published numbers. The open form is canonical: it is what
[`catalog_row_order`](https://steverozen.github.io/mSigSpectra/reference/catalog_row_order.md)
holds, and what the catalog builders require.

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
