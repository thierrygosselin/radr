# Evaluate read support for rare alleles

`detect_rare_alleles()` identifies rare alleles and evaluates their
allele-specific read support. It does not diagnose null alleles or
allele dropout directly, and it does not remove markers. The observed
minor allele is recalculated from the active samples, so results do not
depend on whether that allele is encoded as REF or ALT.

## Usage

``` r
detect_rare_alleles(
  data,
  strata = NULL,
  group.column = "STRATA",
  by.strata = TRUE,
  max.minor.allele.count = 3L,
  min.call.rate = 0.8,
  min.samples.per.group = 10L,
  min.depth.completeness = 0.8,
  min.minor.read.depth = 3,
  min.total.minor.depth = 6,
  max.low.support.fraction = 0.5,
  min.heterozygote.balance = 0.2,
  min.heterozygotes.balance = 1L,
  chunk.size = 2000L,
  save.plots = TRUE,
  plot.formats = c("png", "pdf"),
  verbose = TRUE,
  ...
)
```

## Arguments

- data:

  A GDS filepath or open `SeqVarGDSClass` object.

- strata:

  Optional sample metadata data frame or tab-delimited file.

- group.column:

  Metadata column used for stratified diagnostics.

- by.strata:

  Calculate pooled and group-specific statistics.

- max.minor.allele.count:

  Largest minor-allele count classified as rare.

- min.call.rate:

  Minimum called-genotype proportion.

- min.samples.per.group:

  Minimum samples in a diagnostic group.

- min.depth.completeness:

  Minimum proportion of carriers with REF and ALT depth.

- min.minor.read.depth:

  Minimum minor-allele depth in one carrier.

- min.total.minor.depth:

  Minimum summed minor depth across carriers.

- max.low.support.fraction:

  Maximum proportion of weakly supported carriers.

- min.heterozygote.balance:

  Lower acceptable minor-read fraction in heterozygotes; the upper bound
  is one minus this value.

- min.heterozygotes.balance:

  Minimum heterozygotes with depth required for the balance check.

- chunk.size:

  Number of active variants processed per GDS chunk.

- save.plots:

  Save diagnostic plots.

- plot.formats:

  One or both of `"png"` and `"pdf"`.

- verbose:

  Display concise progress messages.

- ...:

  Common arguments: `path.folder` and `internal`.

## Value

A `detect_rare_alleles` object with marker and stratum statistics,
review candidates, thresholds, plots, output paths, depth provenance,
and confirmation that the incoming GDS filter was restored.

## Evidence categories

- `MONOMORPHIC`: no minor allele is present;

- `NOT_RARE`: minor-allele count exceeds the requested maximum;

- `INSUFFICIENT_DATA`: sample size or call rate is inadequate;

- `SUPPORTED_RARE`: the rare allele passes the requested checks;

- `LOW_READ_SUPPORT`: carrier depth is incomplete or weak;

- `ALLELE_BALANCE_WARNING`: heterozygote balance is outside bounds;

- `DEPTH_AND_BALANCE_WARNING`: both warnings are present.

These are review categories, not universal biological boundaries.
Sequencing error, mapping bias, dropout, contamination, paralogy, batch
effects, and genuine rare variation can produce overlapping patterns.

## Stratified diagnostics

With `by.strata = TRUE`, statistics are calculated in the pooled samples
and independently within each value of `group.column`. Minor-allele
identity is inferred within each group and can switch between REF and
ALT.

## See also

[`detect_paralogs`](https://thierrygosselin.github.io/radr/reference/detect_paralogs.md),
[`detect_biallelic_problems`](https://thierrygosselin.github.io/radr/reference/detect_biallelic_problems.md),
[`filter_ma`](https://thierrygosselin.github.io/radr/reference/filter_ma.md)

[`detect_private_alleles()`](https://thierrygosselin.github.io/radr/reference/detect_private_alleles.md)
for alleles observed in a single sampled stratum.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
support <- radr::detect_rare_alleles(
  data = "study.gds", strata = "sample_metadata.tsv"
)
support$candidates
} # }
```
