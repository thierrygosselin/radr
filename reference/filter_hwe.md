# Filter Hardy-Weinberg disequilibrium

Apply two-sided exact mid-p Hardy-Weinberg tests to diploid biallelic
genotypes within strata. Blacklist the whole marker when departures meet
the specified stratum threshold. Tests are recalculated from the current
GDS whitelists on each run.

## Usage

``` r
filter_hwe(
  data,
  strata = NULL,
  group.column = "STRATA",
  p.threshold = 1e-04,
  strata.threshold = 1L,
  adjustment = c("BH", "none"),
  min.samples = 10L,
  min.call.rate = 0.8,
  chunk.size = 2000L,
  interactive.filter = FALSE,
  verbose = TRUE,
  internal = FALSE,
  ...
)
```

## Arguments

- data:

  A GDS filepath or open `SeqVarGDSClass` object.

- strata:

  Optional data frame or TSV containing unique `INDIVIDUALS` and the
  grouping column. By default, use GDS sample metadata. Tests use
  samples present in both the metadata and the active GDS sample set.

- group.column:

  Metadata column defining the strata, `"STRATA"` by default. An absent
  grouping column triggers a warning and uses one `"POOLED"` group.
  Check the groups in the output before interpreting pooled or
  within-stratum results.

- p.threshold:

  A test counts as a departure when its adjusted p-value (or raw mid-p
  if `adjustment = "none"`) is at or below this cutoff. Default: `1e-4`.

- strata.threshold:

  A count of departing strata when the value is at least 1, or a
  fraction of the marker's eligible strata when it is strictly between 0
  and 1. The default `1L` removes markers with a departure in any
  eligible stratum. A value of `0.75` requires departures in at least
  75% of eligible strata at that marker. Set an integer equal to the
  number of intended strata to require a departure in every one of them.

- adjustment:

  Multiple-testing method, `"BH"` (Benjamini-Hochberg) or `"none"`. The
  default adjusts valid marker tests separately within each stratum.
  This defines the error-rate interpretation at the stratum level. The
  stratum threshold combines the resulting departures at the marker
  level.

- min.samples:

  Minimum number of active, matched samples assigned to a stratum
  (default `10L`). The locus-specific number of called genotypes can be
  smaller.

- min.call.rate:

  Minimum proportion of called genotypes at a marker within a stratum
  (default `0.8`).

- chunk.size:

  Number of variants read at a time.

- interactive.filter:

  If `TRUE`, write diagnostic files before asking for the p-value and
  stratum thresholds. The final evidence and marker decisions use the
  selected thresholds.

- verbose:

  Display progress and summary messages.

- internal:

  Logical. Suppress startup messages when called from another radr
  function.

- ...:

  Common argument `path.folder`.

## Value

An open GDS connection. Filtering updates marker metadata in place. Use
separate writable GDS copies for comparisons from the same starting
panel.

## Details

Interpret departures alongside depth, allele balance, missingness, and
the sampling design. Population mixture, relatives, inbreeding,
selection, sex linkage, null alleles, paralogy, and genotyping errors
can all affect HWE.

## Which tests contribute to removal?

A marker-stratum pair must meet the stratum size and call-rate
requirements and have both alleles represented in called genotypes.
Monomorphic and entirely missing pairs are ineligible. A marker with
zero eligible strata is retained. A globally common SNP can be
monomorphic or rare within a stratum. Exact tests handle sparse genotype
counts, but a non-significant result can reflect limited power at low
counts.

## Choosing the grouping and removal rule

Pooling strata with different allele frequencies can produce a
heterozygote deficit even when each stratum is at equilibrium (the
Wahlund effect). Pearman et al. (2022) found that different HWE rules
could change estimates of population structure and differentiation.
Compare a panel without HWE exclusions to panels with plausible
within-stratum criteria, especially when the grouping itself is being
investigated. Assigning samples to a single stratum is a pooled test.
Masking genotypes in specific strata is a separate scheme that changes
subsequent allele counts and call rates.

## Evidence files

`hwe_stratum_tests.tsv` records genotype counts, eligibility, mid-p,
adjusted p-value, and departure for each marker and stratum.
`hwe_filter_evidence.tsv` summarises eligible and departing strata per
marker, the minimum p-value on the scale used for filtering, and whether
the marker is removed. `hwe_sensitivity.tsv` and `hwe_sensitivity.png`
show how many markers meet a grid of p-value and stratum-count cutoffs.

## References

Wigginton JE, Cutler DJ, Abecasis GR (2005). A note on exact tests of
Hardy-Weinberg equilibrium. *AJHG*, 76, 887-893.

Graffelman J, Moreno V (2013). The mid p-value in exact tests for
Hardy-Weinberg equilibrium. *SAGMB*, 12, 433-448.

Pearman WS, Urban L, Alexander A (2022). Commonly used Hardy-Weinberg
equilibrium filtering schemes impact population structure inferences
using RADseq data. *Molecular Ecology Resources*, 22, 2599-2613.
[doi:10.1111/1755-0998.13646](https://doi.org/10.1111/1755-0998.13646)

## See also

[`filter_ma()`](https://thierrygosselin.github.io/radr/reference/filter_ma.md),
[`filter_genotyping()`](https://thierrygosselin.github.io/radr/reference/filter_genotyping.md),
[`summarise_genomic_data()`](https://thierrygosselin.github.io/radr/reference/summarise_genomic_data.md)

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
# Compare with a copy of the panel without HWE exclusions.
genome <- radr::filter_hwe(
  data = "genome_for_hwe.gds",
  strata = "sample_metadata.tsv",
  p.threshold = 1e-4,
  strata.threshold = 2L,
  adjustment = "BH",
  interactive.filter = FALSE
)
SeqArray::seqClose(genome)
} # }
```
