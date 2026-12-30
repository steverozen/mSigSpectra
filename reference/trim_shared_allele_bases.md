# Remove the bases that REF and ALT share at the end and at the start

Shared bases at the end are removed first, then shared bases at the
start. At least one base is kept in each allele. Upper and lower case
are treated as the same base.

## Usage

``` r
trim_shared_allele_bases(ref, alt)
```

## Arguments

- ref, alt:

  Character vectors of the same length, without `NA`.

## Value

A list with character vectors `ref` and `alt`, and integer vector
`shift`, the number of bases removed at the start of each allele pair.
