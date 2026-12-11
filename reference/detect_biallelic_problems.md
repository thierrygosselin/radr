# Diagnose biallelic and multiallelic variants

Inspect active GDS variants and report the number of alleles declared by
each record and observed among active samples. The function is
diagnostic and does not modify GDS filters.

## Usage

``` r
detect_biallelic_problems(
  data,
  chunk.size = 2000L,
  write.files = TRUE,
  verbose = TRUE,
  ...
)
```

## Arguments

- data:

  A GDS filepath or open `SeqVarGDSClass` object.

- chunk.size:

  Number of active variants read at a time.

- write.files:

  Write diagnostic tables.

- verbose:

  Display progress and summary messages.

- ...:

  Common arguments: `path.folder` and `internal`.

## Value

A `detect_biallelic_problems` object containing `statistics`,
`multiallelic`, `biallelic`, `summary`, and output information.

## Details

`N_DECLARED_ALLELES` comes from the GDS `allele` node.
`N_OBSERVED_ALLELES` is calculated from called genotypes. A declared
multiallelic record can therefore have only one or two alleles
represented in the active sample.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
variants <- radr::detect_biallelic_problems("study.gds")
variants$multiallelic
} # }
```
