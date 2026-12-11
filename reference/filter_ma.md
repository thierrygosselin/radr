# Filter markers by minor allele count, frequency or depth

Remove or blacklist markers using the global minor allele count (MAC),
minor allele frequency (MAF), or minor allele depth (MAD). In MAC mode,
the cutoff is applied directly to the number of observed minor allele
copies at each marker in the active genotype panel.

Filtering rare alleles also changes the allele-frequency spectrum. This
can bias analyses that depend on that spectrum, including population
structure, demographic inference, differentiation, and assignment.
Select a threshold that matches the intended analysis, and report it
explicitly.

**Filter target:** Markers.

**Statistics**: Minor allele count, frequency, or read depth per marker.
The statistic is computed globally across the active individuals. Strata
or population labels are not used.

## Usage

``` r
filter_ma(
  data,
  interactive.filter = TRUE,
  ma.stats = "mac",
  filter.ma = NULL,
  calibrate.alleles = "depth",
  keep.biallelic = TRUE,
  filename = NULL,
  parallel.core = parallel::detectCores() - 1,
  verbose = TRUE,
  ...
)
```

## Arguments

- data:

  A tidy genomic data frame or another genomic object supported by the
  calling function.

- interactive.filter:

  Logical indicating whether an interactive filtering session may
  display diagnostics and ask for thresholds. Default:
  `interactive.filter = TRUE`.

- ma.stats:

  (optional, character) The minor-allele statistic used to keep a SNP.
  Options are: `"mac", "maf", "mad"`. Default: `ma.stats = "mac"`.

- filter.ma:

  (optional, integer or double) The threshold to blacklist a marker (see
  Details). For example, `ma.stats = "mac"` and `filter.ma = 3`
  blacklist markers with a minor allele count strictly below 3. The
  threshold is applied globally and independently to every SNP. Default:
  `filter.ma = NULL`.

- calibrate.alleles:

  (character) Use `"count"` for genotype-based MAF or `"depth"` for the
  allele-read fraction when depths are available. The current GDS filter
  expects calibrated minor-allele statistics, so use one of these two
  settings for filtering. Default: `calibrate.alleles = "depth"`.

- keep.biallelic:

  (logical) Keep only biallelic variants (REF + 1 ALT) when computing
  allele counts from GDS. Default: `keep.biallelic = TRUE`.

- filename:

  (optional, character) Output filename prefix when a tidy tibble is
  supplied. The filtered table is written as an Arrow Parquet file. GDS
  input is updated through its marker metadata and is not duplicated by
  this argument. Default: `filename = NULL`.

- parallel.core:

  Number of workers available for parallel operations. Default:
  `parallel.core = parallel::detectCores() - 1`.

- verbose:

  Logical indicating whether progress messages are emitted. Default:
  `verbose = TRUE`.

- ...:

  Additional arguments passed to lower-level screening or filtering
  functions.

## Value

The filtered data in the same representation as the input. For GDS
input, the function updates the `FILTERS` field in the marker metadata,
removes the newly blacklisted markers from the active selection, and
returns the GDS connection. The GDS file on disk is therefore modified.
For tidy input, it returns a filtered tibble. Diagnostic tables,
figures, blacklists, whitelists, and filtering parameters are written to
the function output folder when applicable.

## How MAC, MAF and MAD are calculated

For a biallelic GDS marker, let \\n\_\mathrm{REF}\\ and
\\n\_\mathrm{ALT}\\ be the allele counts from the active genotype calls.
Their sum is the observed allele number \\AN\\. A diploid heterozygote
contributes one copy of each allele, and a homozygote contributes two
copies of one allele. Missing alleles contribute zero copies. With
complete diploid calls or fully missing genotypes, \\AN =
2n\_\mathrm{called}\\ for that marker.

- **MAC** is \\\min(n\_\mathrm{REF}, n\_\mathrm{ALT})\\. With
  `ma.stats = "mac", filter.ma = 3`, a marker must have at least three
  observed copies of its minor allele. This calculation uses genotype
  counts under both count and depth calibration.

- **Genotype MAF** is \\MAC / AN\\ when \\AN \> 0\\. Use
  `ma.stats = "maf", calibrate.alleles = "count"` to filter on this
  frequency. The denominator is recalculated for each marker.

- **MAD** is \\\min(D\_\mathrm{REF}, D\_\mathrm{ALT})\\, where
  \\D\_\mathrm{REF}\\ and \\D\_\mathrm{ALT}\\ are the REF and ALT read
  depths summed across active samples. MAD filtering requires
  `calibrate.alleles = "depth"` and allele depths. With
  `ma.stats = "maf"` and the default `calibrate.alleles = "depth"`, the
  filter uses \\MAD / (D\_\mathrm{REF} + D\_\mathrm{ALT})\\ when allele
  depths are available. Otherwise, it uses genotype MAF.

Markers at the cutoff pass the minor-allele criterion. Use
[`filter_genotyping`](https://thierrygosselin.github.io/radr/reference/filter_genotyping.md)
to set a separate missingness limit. Recalculate these statistics after
sample removal or genotype masking.

## Why is the statistic computed globally?

Applying a separate threshold within each stratum makes marker retention
depend on stratum sample size, missingness, and allele-frequency
differences. It can preferentially remove variants that are rare in one
population but common in another, erase locally informative alleles, or
enrich the retained data for particular patterns of differentiation.
These effects can bias downstream comparisons among populations.

For this reason, `filter_ma()` applies one criterion to each marker
using all active individuals. Global filtering changes the
allele-frequency spectrum, and a globally retained allele may occur
mostly in one stratum. The appropriate threshold therefore depends on
the data and the intended analysis.

## How missing calls affect the cutoff

A fixed MAC cutoff sets the same minimum observed count for every
marker. A fixed genotype MAF cutoff sets a proportion of the allele
copies observed at each marker. In RADseq data, allele dropout, read
depth, library effects and genotype calling can change the denominator
from marker to marker.

Consider a panel of 36 diploid individuals in which each of these SNPs
has three observed copies of the minor allele.

- SNP1 has 36 called individuals and MAF = 3/72 = 0.0417.

- SNP2 has 30 called individuals and MAF = 3/60 = 0.0500.

- SNP3 has 24 called individuals and MAF = 3/48 = 0.0625.

All three markers pass MAC of at least 3. At a genotype MAF cutoff of
0.05, SNP1 is excluded and SNP2 and SNP3 pass.

## Choosing and auditing a cutoff

In stickleback RADseq data, Roesti et al. (2012) found that abundant
rare variants could lower estimated background differentiation and
change the prominence of peaks in genome scans. Their example used a
minimum of four minor allele copies pooled across samples. Choose
cutoffs for the analysis at hand. Rare variants can carry information
about demography or private alleles, and both MAC and MAF filters alter
the retained frequency spectrum. Linck and Battey (2019) show that MAF
thresholds can also change inferred population structure.

Inspect `ma.global.tsv` for `MAC_GLOBAL_CORR` and
`MAF_GLOBAL_COUNT_CORR`, and for `MAD_GLOBAL_CORR` and
`MAF_GLOBAL_DEPTH_CORR` when available. The MAF column in
`mac.helper.table.tsv` gives a complete-call equivalent using the active
sample size. GDS filtering uses the intersection of the current
selection and saved whitelists. Statistics and identifier audit files
describe that selection, and variants outside it keep their existing
blacklist status. Filter history counts describe the saved panel and
record the evaluated sample and marker counts separately. Resolve
technical replicates first if each biological individual should
contribute only one sample record.

## Advanced mode

*dots-dots-dots ...* allows to pass several arguments for fine-tuning
the function:

1.  `filter.common.markers` (optional, logical). Default:
    `filter.common.markers = FALSE`, Documented in
    [`filter_common_markers`](https://thierrygosselin.github.io/radr/reference/filter_common_markers.md).

2.  `filter.monomorphic` (logical, optional) Should the monomorphic
    markers present in the dataset be filtered out ? Default:
    `filter.monomorphic = TRUE`. Documented in
    [`filter_monomorphic`](https://thierrygosselin.github.io/radr/reference/filter_monomorphic.md).

3.  `path.folder`: to write ouput in a specific path (used internally in
    radr). Default: `path.folder = getwd()`. If the supplied directory
    doesn't exist, it's created.

## Interactive version

The interactive mode exposes the decisions made by the filter before it
modifies marker status. It has three steps:

1.  Calculate the available global minor-allele statistics, write the
    helper tables and figures, and display the distributions and
    consequences of candidate thresholds.

2.  Ask `"Choose the statistic:"`. The available answers are drawn from
    `"mac"`, `"maf"`, and `"mad"`; MAD is offered only when allele-depth
    information is available.

3.  Ask `"Choose the <statistic> threshold:"`, where `<statistic>` is
    the choice made in step 2. Markers with a value strictly below the
    selected threshold are blacklisted.

Use `interactive.filter = FALSE` for a reproducible scripted analysis,
and supply both `ma.stats` and `filter.ma` explicitly.

## References

Linck, E., & Battey, C. J. (2019). Minor allele frequency thresholds
strongly affect population structure inference with genomic data sets.
*Molecular Ecology Resources*, 19(3), 639-647.
[doi:10.1111/1755-0998.12995](https://doi.org/10.1111/1755-0998.12995)

Roesti, M., Salzburger, W., & Berner, D. (2012). Uninformative
polymorphisms bias genome scans for signatures of selection. *BMC
Evolutionary Biology*, 12, 94.
[doi:10.1186/1471-2148-12-94](https://doi.org/10.1186/1471-2148-12-94)

## See also

[`filter_genotyping`](https://thierrygosselin.github.io/radr/reference/filter_genotyping.md),
[`summarise_genomic_data`](https://thierrygosselin.github.io/radr/reference/summarise_genomic_data.md),
[`filter_hwe`](https://thierrygosselin.github.io/radr/reference/filter_hwe.md),
[`filter_mac_vcf`](https://thierrygosselin.github.io/radr/reference/filter_mac_vcf.md)

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
# Open a GDS created by genometranslator.
genome <- genometranslator::read_genome("my_genome.gds")

# Explore the distributions and choose the statistic and threshold
# interactively. The questions and available diagnostics are described in
# the Interactive version section.
genome <- radr::filter_ma(data = genome)

# Reproducible non-interactive MAC filtering. A threshold of 4 retains a
# marker only when at least four copies of its minor allele are observed.
# Four copies could be carried by four heterozygous individuals, two
# minor-allele homozygotes, or one minor-allele homozygote plus two
# heterozygotes. Consequently, at least two diploid individuals must carry
# the minor allele.

genome <- radr::filter_ma(
  data = genome,
  interactive.filter = FALSE,
  ma.stats = "mac",
  filter.ma = 4
)

# Alternative starting from a separate, unfiltered copy of the source GDS:
# use MAF when a proportional threshold is appropriate for the analysis.
# Here, markers with global MAF below 0.01 are blacklisted.
maf_genome <- genometranslator::read_genome("my_genome_for_maf.gds")
maf_genome <- radr::filter_ma(
  data = maf_genome,
  interactive.filter = FALSE,
  ma.stats = "maf",
  filter.ma = 0.01,
  calibrate.alleles = "count"
)

# MAD requires allele-depth information. This example retains markers whose
# minor allele is supported by at least five reads across active samples.
mad_genome <- genometranslator::read_genome("my_genome_for_mad.gds")
mad_genome <- radr::filter_ma(
  data = mad_genome,
  interactive.filter = FALSE,
  ma.stats = "mad",
  filter.ma = 5
)
} # }
```
