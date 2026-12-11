# Filter markers using FIS

Calculate within-stratum FIS from active biallelic GDS genotypes and
remove variants, or all variants in their RAD/read locus, when
departures exceed the requested limits in enough strata.

## Usage

``` r
filter_fis(
  data,
  strata = NULL,
  group.column = "STRATA",
  unit = c("variant", "locus"),
  fis.min.threshold = -Inf,
  fis.max.threshold = Inf,
  strata.threshold = 1L,
  min.call.rate = 0.8,
  chunk.size = 2000L,
  verbose = TRUE,
  ...
)
```

## Arguments

- data:

  A GDS filepath or open `SeqVarGDSClass` object.

- strata:

  Optional metadata containing `INDIVIDUALS` and `group.column`.

- group.column:

  Metadata column defining strata.

- unit:

  Filter individual `"variant"` records or complete `"locus"` groups
  defined by marker `LOCUS`.

- fis.min.threshold:

  Minimum permitted FIS.

- fis.max.threshold:

  Maximum permitted FIS.

- strata.threshold:

  Number or proportion of eligible strata that must violate a limit
  before removal. Values below one are proportions.

- min.call.rate:

  Minimum marker call rate within a stratum.

- chunk.size:

  Number of variants read at a time.

- verbose:

  Display progress and summary messages.

- ...:

  Common argument `path.folder`.

## Value

The filtered open GDS connection. The GDS, filter history, and full
kept/removed audits are updated on disk.

## Details

FIS is `1 - Ho / He` and is undefined for monomorphic marker-stratum
combinations. Undefined or low-call-rate combinations are excluded from
the evidence count rather than treated as passing or failing.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
genome <- radr::filter_fis(
  genome, strata = "sample_metadata.tsv",
  fis.min.threshold = -0.5, fis.max.threshold = 0.5
)
} # }
```
