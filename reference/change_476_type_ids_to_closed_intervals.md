# Rewrite 476-category class strings in the closed-interval convention

The inverse of
[`change_476_type_ids_to_open_intervals`](https://steverozen.github.io/mSigSpectra/reference/change_476_type_ids_to_open_intervals.md).
Rewrites open-ended repeat-count suffixes such as `":R(5,)"` as the
bounded form `":R(5,9)"` that spectra built before mSigSpectra 0.1.4
carry, and that `liu_et_al_476_spectra.tsv` uses. Use it to compare a
current spectrum with stored or published numbers. The open form is
canonical.

## Usage

``` r
change_476_type_ids_to_closed_intervals(type_476_indel_type_identifiers)
```

## Arguments

- type_476_indel_type_identifiers:

  Character vector of 476-category class strings.

## Value

Character vector the same length as the input.

## Examples

``` r
change_476_type_ids_to_closed_intervals(c("Del2:U1:R(5,)", "Del(6,):U1:R(7,)"))
#> [1] "Del2:U1:R(5,9)"    "Del(6,):U1:R(7,9)"
```
