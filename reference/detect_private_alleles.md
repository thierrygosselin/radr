# Detect private alleles

Identify REF or ALT alleles observed in exactly one sampled stratum
among the active, whitelisted samples and biallelic markers in a GDS.
Counts use complete diploid genotypes. Partially called genotypes are
treated as missing.

## Usage

``` r
detect_private_alleles(
  data,
  strata = NULL,
  group.column = "STRATA",
  min.allele.count = 1L,
  min.call.rate = 0,
  chunk.size = 2000L,
  write.files = TRUE,
  verbose = TRUE,
  ...
)
```

## Arguments

- data:

  A GDS filepath or open `SeqVarGDSClass` object.

- strata:

  Optional sample metadata containing `INDIVIDUALS` and `group.column`.
  If `NULL`, metadata are read from the GDS. Supply a group for every
  active, whitelisted sample. To analyse a subset, first select those
  samples in the GDS.

- group.column:

  Metadata column defining the strata.

- min.allele.count:

  Minimum allele count in its only observed stratum.

- min.call.rate:

  Minimum fraction of samples called at the marker in every stratum. The
  default of zero still requires at least one call.

- chunk.size:

  Number of variants read at a time.

- write.files:

  Write result tables.

- verbose:

  Display progress and summary messages.

- ...:

  Common arguments: `path.folder` and `internal`.

## Value

A `private_alleles` object with `private.alleles`, `stratum.summary`,
`marker.statistics`, and output information.

## Details

Each stratum must have at least one called genotype at the marker. Any
observed copy in another stratum prevents a private-allele call. Set
`min.allele.count` for support in the stratum with the allele and
`min.call.rate` for call coverage in every stratum.

Results describe the sampled strata. Use `marker.statistics` to check
the number of calls and called allele copies in each comparison stratum.

## Note

In DArTseq data, sparse sampling, restriction-site dropout, and batch
effects can make an allele appear private even when every stratum meets
the call-rate threshold. See the [DArTseq private-allele review
table](https://thierrygosselin.github.io/radr/articles/using_radr.html#reviewing-private-alleles-in-dartseq-data)
for checks to make before interpreting candidates or using them for
population assignment.

## See also

[`detect_rare_alleles()`](https://thierrygosselin.github.io/radr/reference/detect_rare_alleles.md)
for minor-allele counts and read-support diagnostics.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
private <- radr::detect_private_alleles(
  "study.gds", strata = "sample_metadata.tsv"
)
} # }
```
