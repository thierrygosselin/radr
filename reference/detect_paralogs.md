# Detect candidate paralogous markers

`detect_paralogs()` implements a conservative, GDS-based version of the
HDplot diagnostic described by McKinney et al. (2017). It combines the
proportion of called samples that are heterozygous (`H_CALLED`) with the
deviation of pooled REF and ALT reads from a 1:1 ratio among
heterozygous genotypes (`D`). Candidate labels prioritize review; they
are not proof of paralogy.

## Usage

``` r
detect_paralogs(
  data,
  strata = NULL,
  group.column = "STRATA",
  by.strata = TRUE,
  min.call.rate = 0.8,
  min.samples.per.group = 10L,
  min.heterozygotes = 5L,
  min.heterozygote.depth = 50,
  heterozygosity.threshold = 0.5,
  deviation.threshold = 4,
  chunk.size = 2000L,
  save.plots = TRUE,
  plot.formats = c("png", "pdf"),
  verbose = TRUE,
  ...
)
```

## Arguments

- data:

  A GDS filepath or an open `SeqVarGDSClass` object.

- strata:

  Optional data frame or tab-delimited metadata file containing
  `INDIVIDUALS` and `group.column`. If `NULL`, metadata are read from
  the GDS.

- group.column:

  Metadata column used for stratified diagnostics.

- by.strata:

  Calculate diagnostics independently within each group in addition to
  the pooled analysis.

- min.call.rate:

  Minimum called-genotype proportion required.

- min.samples.per.group:

  Minimum active samples required in a diagnostic group.

- min.heterozygotes:

  Minimum heterozygous genotypes with usable allele-depth values
  required for read-ratio inference.

- min.heterozygote.depth:

  Minimum pooled REF plus ALT depth across heterozygotes.

- heterozygosity.threshold:

  Minimum `H_CALLED` for excess heterozygosity evidence.

- deviation.threshold:

  Minimum `ABS_D` for read-imbalance evidence.

- chunk.size:

  Number of active variants read from the GDS at a time.

- save.plots:

  Save HD diagnostic plots.

- plot.formats:

  One or both of `"png"` and `"pdf"`.

- verbose:

  Display progress and summary messages.

- ...:

  Common arguments: `path.folder` and `internal`.

## Value

A `detect_paralogs` object containing:

- `statistics`: pooled marker statistics and cross-stratum evidence;

- `strata.statistics`: pooled and group-specific HD statistics;

- `candidates`: markers flagged in the pooled data or any stratum;

- `thresholds`: screening and minimum-evidence settings;

- `plots`: generated ggplot objects;

- `path.folder` and `output.files`;

- `active.selection.restored`: filter-restoration check.

The function is read-only and does not change the persistent GDS
filters.

## Details

Excess heterozygosity or allele imbalance can also be caused by
population mixture, sex linkage, copy-number variation, contamination,
allele dropout, mapping bias, collapsed repeats, or genotype-calling
errors. Confirm candidates with population consistency, sequence or
reference placement, segregation, copy-number, and assembly evidence
whenever possible.

## HD statistics

The function reports both heterozygosity definitions from the published
implementation. `H_ALL` divides the number of heterozygotes by all
samples and is sensitive to missingness. `H_CALLED` divides by called
samples and is the default HDplot x-axis. `D` is the signed binomial
z-score for departure from equal REF and ALT read counts among
heterozygotes; `ABS_D` is used for symmetric candidate screening. MAF is
calculated from called diploid dosages in the active sample set.

## Candidate categories

Each pooled or stratum-specific marker receives one status:

- `INSUFFICIENT_DATA`: one or more evidence requirements failed;

- `SINGLETON_LIKE`: neither screening threshold was crossed;

- `EXCESS_HET_ONLY`: only the heterozygosity threshold was crossed;

- `READ_IMBALANCE_ONLY`: only the read-deviation threshold was crossed;

- `PARALOG_CANDIDATE`: both thresholds were crossed.

These empirical thresholds are screening controls, not universal paralog
boundaries. Inspect the full distribution, MAF, missingness, depth,
strata, and technical metadata before removing markers.

## Strata

With `by.strata = TRUE`, diagnostics are calculated for the pooled
active samples and independently for each value of `group.column`. A
signal that occurs in only one population or technical group deserves
additional review: it can reflect real lineage-specific duplication, but
also population structure, batch effects, or small group size. Pooled
and stratified results are therefore both retained.

## References

McKinney GJ, Waples RK, Seeb LW, Seeb JE (2017). Paralogs are revealed
by proportion of heterozygotes and deviations in read ratios in
genotyping-by-sequencing data from natural populations. *Molecular
Ecology Resources*, 17, 656-669. https://doi.org/10.1111/1755-0998.12613

## See also

[`detect_het_outliers`](https://thierrygosselin.github.io/radr/reference/detect_het_outliers.md),
[`detect_mixed_genomes`](https://thierrygosselin.github.io/radr/reference/detect_mixed_genomes.md),
[`sexy_markers`](https://thierrygosselin.github.io/radr/reference/sexy_markers.md)

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
paralogs <- radr::detect_paralogs(
  data = "study.gds",
  strata = "sample_metadata.tsv",
  group.column = "STRATA"
)
paralogs$candidates
} # }
```
