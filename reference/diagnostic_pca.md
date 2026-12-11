# Inspect genomic principal components before filtering

Compute principal component analysis (PCA) of active diploid, biallelic
genotype calls and inspect sample scores and genome-wide marker
loadings. This read-only diagnostic never blacklists samples or markers.

## Usage

``` r
diagnostic_pca(
  data,
  strata = NULL,
  metadata.columns = NULL,
  n.components = 4L,
  chunk.size = 1000L,
  max.cells = 2.5e+07,
  reference.genome = NULL,
  write.files = TRUE,
  verbose = TRUE,
  sensitivity = NULL,
  ...
)
```

## Arguments

- data:

  A Genomic Data Structure (GDS) path or open SeqVarGDSClass object.

- strata:

  Optional metadata data frame or tab-delimited path containing unique
  INDIVIDUALS. All active samples must be covered. Extra rows are
  ignored; missing metadata values are allowed and shown in grey. With
  NULL, use genometranslator metadata if available, otherwise sample
  identifiers.

- metadata.columns:

  Metadata columns to colour scores by. NULL selects all atomic metadata
  columns except identifiers and FILTERS. Computed missingness,
  heterozygosity and available depth are always plotted.

- n.components:

  Maximum number of components (default four).

- chunk.size:

  Maximum variants per read block.

- max.cells:

  Maximum cells in the sample covariance matrix or a genotype read
  block. This is a guard, not a total memory limit; eigendecomposition
  and temporary arrays require additional memory.

- reference.genome:

  Logical, or NULL to read the stored reference flag. Only TRUE enables
  physical-position loading plots. Otherwise active marker order is
  shown, explicitly not genomic distance. Loading plots are paginated at
  six sequences per page. Missing physical positions are reported in the
  marker table and omitted from physical-position plots. Without a
  reference, chromosome labels are ignored only in the loading figure
  and all markers share an unmapped panel. Original labels remain in the
  marker table. Adjacent plotted markers need not be physically linked.

- write.files:

  Save tables, settings and PNG figures in a standard folder.

- verbose:

  Display progress messages.

- sensitivity:

  Optional named list of explicit subset scenarios. Each scenario is a
  list containing sample.id and/or variant.id to retain, using active
  GDS identifiers (not row numbers). Omitted dimensions retain the
  baseline selection. Unknown, duplicated or inactive identifiers are
  errors. No subsets are chosen automatically.

- ...:

  Common output settings: path.folder and internal.

## Value

List with samples, markers (including loadings and omission reasons),
components, plots, settings, depth.status, path.folder and
active.selection.restored. Scores use PC1, PC2, etc.; computed sample
diagnostics use the PCA\_ prefix. Metadata names that collide are
rejected. When requested, sensitivity contains summary metrics,
per-sample aligned displacements, and exact scenario selections;
otherwise it is NULL. Sensitivity tables and selections are also saved
when write.files is TRUE.

## Details

Allele frequencies are estimated from called active genotypes. Calls are
centred at twice allele frequency and scaled by the square root of twice
frequency times one minus frequency. Missing calls are temporarily
assigned the marker mean (zero after centring). Partial calls are
missing. Markers without calls or without observed variation are omitted
from the numerical decomposition, but retained in the marker-status
table. A sample with no calls among usable markers causes an explicit
error, not an invented position. Genotypes and persistent filters are
never changed.

This implementation uses two blockwise passes and a dense sample
covariance matrix. It is not a genotype-likelihood method or a
projection method. Mean completion can generate misleading structure
when missingness is substantial or structured. Compare coordinates
against biological strata, missingness, depth, heterozygosity, plate,
library, lane and project. Metadata colourings are descriptive, not
batch correction or causal tests. Perfect population/batch confounding
cannot be resolved from these plots.

No linkage disequilibrium (LD) pruning, iterative region exclusion,
outlier deletion or automatic choice of population number is performed.
Inspect loadings along chromosomes: a regional peak may represent an
inversion or other linked region, not genome-wide population structure.
Keep such regions for separate
[`detect_inversions()`](https://thierrygosselin.github.io/radr/reference/detect_inversions.md)
analysis. Compare explicit selections in separate runs; do not silently
discard rare populations or relatives. Sampling-site balance does not
establish balance of true genetic groups.

Sensitivity scenarios refit allele frequencies and PCA on each subset.
Shared samples are matched by identifier, centred, and each score matrix
is divided by its Frobenius norm. Orthogonal Procrustes alignment
permits axis flips and rotations. Similarity is the sum of singular
values of the cross product of the normalized score matrices (one means
identical geometry). Per-sample displacement is measured after alignment
in these normalized coordinates. Scale changes are removed deliberately.
Comparisons use the smaller returned component count and require more
shared samples than axes and full column rank on shared samples;
otherwise metrics are unavailable. These are descriptive, in-sample
comparisons, not independent validation, tests of population number, or
evidence that an exclusion is appropriate.

Sample summaries describe all active markers, before numerical
omissions. Depth is mean finite nonnegative FORMAT/DP, including depth
at missing calls; unavailable depth is NA, never zero. Depth
availability is reported separately. Component variance proportions use
total standardized variance, not only the displayed components. Axis
signs are arbitrary, and tied eigenspaces may rotate.

## References

Prive F, Luu K, Blum MGB, McGrath JJ, Vilhjalmsson BJ (2020). Efficient
toolkit implementing best practices for principal component analysis of
population genetic data. Bioinformatics 36:4449-4457.
doi:10.1093/bioinformatics/btaa520

## Examples

``` r
if (FALSE) { # \dontrun{
diagnostics <- diagnostic_pca("study.gds",
  metadata.columns = c("STRATA", "PLATE", "LIBRARY"))
diagnostics$plots$loadings
diagnostics$plots$scores_1_PCA_MISSING
# Use an open GDS object imported with genometranslator.
individuals <- genometranslator::extract_individuals_metadata(
  gds = your.gds, whitelist = TRUE)
markers <- genometranslator::extract_markers_metadata(
  gds = your.gds, whitelist = TRUE)

# Restrict metadata to the baseline's active identifiers.
# A metadata whitelist can be broader than a temporary GDS selection.
diagnostics <- diagnostic_pca(your.gds)
individuals <- dplyr::filter(
  individuals, INDIVIDUALS %in% diagnostics$samples$INDIVIDUALS)
markers <- dplyr::filter(
  markers, VARIANT_ID %in% diagnostics$markers$VARIANT_ID)

# After reviewing the figures, subset these tables explicitly as appropriate.
# Leaving them unchanged is a same-selection control, not a sensitivity test.
reviewed_individuals <- individuals
reviewed_markers <- markers
sensitivity <- diagnostic_pca(your.gds, sensitivity = list(
  reviewed_samples = list(sample.id = reviewed_individuals$INDIVIDUALS),
  reviewed_markers = list(variant.id = reviewed_markers$VARIANT_ID)))
sensitivity$sensitivity$summary
} # }
```
