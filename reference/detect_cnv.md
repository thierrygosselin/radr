# Diagnose candidate copy-number variation

Screen active GDS loci for relative depth variation. This exploratory
diagnostic does not call absolute copy numbers or structural
breakpoints.

## Usage

``` r
detect_cnv(
  data,
  strata = NULL,
  group.column = "STRATA",
  batch.columns = character(),
  risk.annotations = NULL,
  locus.columns = c("CHROM", "LOCUS"),
  min.samples = 10L,
  min.loci = 100L,
  min.ratio = 1.5,
  min.carriers = 3L,
  metadata.threshold = 0.5,
  chunk.size = 2000L,
  write.files = TRUE,
  verbose = TRUE,
  ...
)
```

## Arguments

- data:

  GDS filepath or open `SeqVarGDSClass` object.

- strata:

  Optional sample metadata data frame or TSV with `INDIVIDUALS`.

- group.column:

  Population column, default `STRATA`.

- batch.columns:

  Optional categorical technical metadata columns.

- risk.annotations:

  Optional locus-level data frame containing `locus.columns` and logical
  `PARALOG_FLAG`, `LOW_MAPPABILITY`, `REPEAT_OVERLAP`, or
  `INDEPENDENT_SUPPORT` columns. Use `NA` for unknown. Missing rows or
  checks are not treated as negative findings. Flags can be prepared
  from external tools or reviewed
  [`detect_paralogs()`](https://thierrygosselin.github.io/radr/reference/detect_paralogs.md)
  results, but must refer to the same assembly and locus definitions as
  the GDS.

- locus.columns:

  Marker metadata columns jointly identifying a locus. Defaults to
  `c("CHROM", "LOCUS")`; valid locus identifiers are required.

- min.samples:

  Minimum samples with usable depth per locus (default 10).

- min.loci:

  Minimum positive-depth loci for normalization (default 100).

- min.ratio:

  Relative depth ratio flagging a gain; its reciprocal flags a loss
  (default 1.5). Thresholds are exploratory, not significance tests.

- min.carriers:

  Minimum samples exceeding either threshold (default 3).

- metadata.threshold:

  Minimum descriptive eta-squared to flag a metadata association
  (default 0.5). This is not a p-value or a causal conclusion.

- chunk.size:

  Number of representative markers read per chunk.

- write.files:

  Write tables and a diagnostic plot.

- verbose:

  Display progress.

- ...:

  Common arguments `path.folder` and `internal`.

## Value

A list with locus statistics, sample normalization factors,
relative-depth observations, representative markers, metadata
associations, group-by-batch counts, parameters, plot and
filter-restoration status.

## Details

- **Locus-level evidence:** One representative variant (smallest
  VARIANT_ID) is used per locus; depths from SNPs sharing reads are not
  summed.

- **Depth input:** FORMAT/DP is used, or retained embedded coverage if
  DP is absent. Missing depth is never changed to zero, and missing
  genotype calls do not erase available depth.

- **Normalization:** Positive depths are divided by the locus geometric
  mean. Each sample's median ratio estimates its library factor; scaled
  depths are then divided by their locus-specific cohort median.

- **Baseline assumptions:** Most baseline loci must have stable copy
  number. The cohort median is not a known diploid reference. Widespread
  CNV, global ploidy changes, capture bias and restriction-site dropout
  can defeat normalization.

- **Allele-balance evidence:** Median absolute deviation from 0.5 is
  calculated among called heterozygotes with positive allele depth at
  the representative SNP, separately within each stratum. Called counts,
  heterozygosity and expected heterozygosity accompany this evidence.
  The pooled summary is descriptive only, not a copy-number call.

- **Safeguards:** Separate evidence and risk tables retain supplied
  paralogy, mappability, repeat and independent-validation annotations.
  Missing assessments are labelled NOT_ASSESSED, not passed. These
  annotations do not automatically remove candidates. No ngsParalog
  likelihood test, read-mapping audit or normalization-sensitivity
  benchmark is run by this function.

- **Metadata audit:** Associations use log2(1 + relative depth) and
  categorical eta-squared. Group-by-batch counts are returned. Small
  categories and confounded designs require scrutiny; no automatic batch
  correction is performed.

- **Non-destructive workflow:** No loci or individuals are removed from
  the GDS, and active filters are restored. Run before permanently
  discarding paralogous loci.

- **Scope and memory:** Memory scales with samples times loci, not all
  SNPs. A SNP-only GDS cannot provide a genome-wide WGS CNV scan.

- **Methodological attribution:** McKinney et al. (2017) provide the
  conceptual basis for using heterozygosity and allelic read ratios to
  investigate paralogy. This function uses a simpler supporting
  imbalance summary, not their full HDplot statistic or classification.
  Its primary candidate flag is based on relative depth. It does not
  implement the allele-dosage likelihood model of McKinney et al.
  (2018), Dorant's TMM workflow, or CODEX2.

- **Alternative methods and scientific context:** Comparing alternative
  approaches is important for testing assumptions and robustness. Dorant
  et al. demonstrate normalized-depth analysis in marine Rapture data;
  CODEX2 addresses coverage bias; CNVpytor and Genome STRiP address WGS
  CNV discovery/genotyping; Dallaire et al. motivate deviant-SNP
  safeguards. Schrider and Hahn review the evolutionary context. These
  references identify useful comparisons, not methods implemented or
  benchmarks completed here.

## References

McKinney, G. J., Waples, R. K., Seeb, L. W., and Seeb, J. E. (2017).
Paralogs are revealed by proportion of heterozygotes and deviations in
read ratios in genotyping-by-sequencing data from natural populations.
Molecular Ecology Resources, 17, 656-669.
[doi:10.1111/1755-0998.12613](https://doi.org/10.1111/1755-0998.12613) .

McKinney, G. J., Waples, R. K., Pascal, C. E., Seeb, L. W., and Seeb, J.
E. (2018). Resolving allele dosage in duplicated loci using
genotyping-by-sequencing data: A path forward for population genetic
analysis. Molecular Ecology Resources, 18, 570-579.
[doi:10.1111/1755-0998.12763](https://doi.org/10.1111/1755-0998.12763) .

Dorant et al. (2020). Copy number variants outperform SNPs to reveal
genotype-temperature association in a marine species. Molecular Ecology.
[doi:10.1111/mec.15565](https://doi.org/10.1111/mec.15565) .

Jiang et al. (2018). CODEX2: full-spectrum copy number variation
detection by high-throughput DNA sequencing. Genome Biology, 19, 202.
[doi:10.1186/s13059-018-1578-y](https://doi.org/10.1186/s13059-018-1578-y)
.

Suvakov et al. (2021). CNVpytor: a tool for copy number variation
detection and analysis from read depth and allele imbalance in
whole-genome sequencing. GigaScience, 10, giab074.
[doi:10.1093/gigascience/giab074](https://doi.org/10.1093/gigascience/giab074)
.

Handsaker et al. (2015). Large multiallelic copy number variations in
humans. Nature Genetics, 47, 296-303.
[doi:10.1038/ng.3200](https://doi.org/10.1038/ng.3200) .

Dallaire et al. (2023). Widespread Deviant Patterns of Heterozygosity in
Whole-Genome Sequencing Due to Autopolyploidy, Repeated Elements, and
Duplication. Genome Biology and Evolution, 15, evad229.
[doi:10.1093/gbe/evad229](https://doi.org/10.1093/gbe/evad229) .

Schrider, D. R., and Hahn, M. W. (2010). Gene copy-number polymorphism
in nature. Proceedings of the Royal Society B, 277, 3213-3221.
[doi:10.1098/rspb.2010.1180](https://doi.org/10.1098/rspb.2010.1180) .

## See also

[`detect_paralogs()`](https://thierrygosselin.github.io/radr/reference/detect_paralogs.md)

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
cnv <- detect_cnv("study.gds", strata = "samples.tsv",
                  batch.columns = c("PLATE", "PROJECT"))
} # }
```
