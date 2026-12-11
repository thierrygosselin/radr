# Summarise genomic data

Calculate allele-frequency, missingness, and heterozygosity statistics
from active biallelic markers and samples in a GDS. Genotypes are read
in chunks.

## Usage

``` r
summarise_genomic_data(
  data,
  strata = NULL,
  group.column = "STRATA",
  by.strata = TRUE,
  chunk.size = 2000L,
  digits = 6L,
  write.files = TRUE,
  verbose = TRUE,
  ...
)
```

## Arguments

- data:

  A GDS filepath or an open `SeqVarGDSClass` object.

- strata:

  Optional data frame or TSV containing `INDIVIDUALS` and
  `group.column`. If `NULL`, metadata are read from the GDS.

- group.column:

  Metadata column used for stratified summaries.

- by.strata:

  Calculate group summaries in addition to pooled summaries.

- chunk.size:

  Number of active variants read at a time.

- digits:

  Decimal places used in returned and written tables.

- write.files:

  Write summary tables to disk.

- verbose:

  Display progress and summary messages.

- ...:

  Common arguments: `path.folder` and `internal`.

## Value

A `summarise_genomic_data` object containing `marker.statistics`,
`stratum.statistics`, `group.summary`, `path.folder`, `output.files`,
and `active.selection.restored`. The function does not alter persistent
filters.

## Details

`ALT_FREQUENCY` is the VCF ALT-allele frequency. In contrast,
`MINOR_ALLELE_FREQUENCY` is the smaller REF or ALT frequency and is
always between zero and 0.5. In stratified results,
`POOLED_MINOR_ALLELE_FREQUENCY` tracks the allele that is minor in the
pooled sample even where that allele is locally common or fixed.

## FIS

`FIS` is `1 - Ho / He`. It is `NA` for monomorphic markers because
expected heterozygosity is zero and the coefficient is undefined.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
x <- radr::summarise_genomic_data(
  "study.gds", strata = "sample_metadata.tsv"
)
x$marker.statistics
} # }
```
