# Filter heterozygosity outliers

Filter active GDS individuals and markers using observed heterozygosity.
Individual statistics are calculated first. When individuals are
removed, marker statistics are recalculated from the remaining active
samples before marker filtering. This avoids applying stale marker
heterozygosity estimates.

## Usage

``` r
filter_het(
  data,
  strata = NULL,
  group.column = "STRATA",
  individual.range = NULL,
  marker.range = NULL,
  strata.threshold = 1L,
  min.individual.call.rate = 0,
  min.marker.call.rate = 0.8,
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

- individual.range:

  Permitted individual observed-heterozygosity range. Use `NULL` to
  retain all individuals.

- marker.range:

  Permitted marker observed-heterozygosity range within strata. Use
  `NULL` to retain all markers.

- strata.threshold:

  Number or proportion of eligible strata that must violate
  `marker.range` before marker removal.

- min.individual.call.rate:

  Minimum individual call rate.

- min.marker.call.rate:

  Minimum marker call rate within a stratum.

- chunk.size:

  Number of variants read at a time.

- verbose:

  Display progress and summary messages.

- ...:

  Common argument `path.folder`.

## Value

The filtered open GDS connection with complete filter audit files.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
genome <- radr::filter_het(
  genome, strata = "sample_metadata.tsv",
  individual.range = c(0.05, 0.35), marker.range = c(0, 0.8)
)
} # }
```
