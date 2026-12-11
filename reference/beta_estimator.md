# Estimate population-specific genetic differentiation

Estimate the population-specific fixation index (\\F\_{ST}\\) of Weir
and Goudet (2017). Each estimate compares allele matching within one
population with a reference derived from all pairs of populations in the
analysis.

Use a quality-controlled genomic data structure (GDS) file. The
estimator requires diploid, biallelic alternate-allele dosages of 0, 1,
2, or `NA`. The function checks biallelic status before reading genotype
chunks.

The estimator uses only markers with at least one observed genotype in
every included population. Within this common set of eligible markers,
joint genotype calls can vary across individual pairs.

## Usage

``` r
beta_estimator(
  data,
  strata = NULL,
  populations = NULL,
  random.mating = FALSE,
  filename = NULL,
  chunk.size = 10000L,
  verbose = TRUE
)
```

## Arguments

- data:

  A `.gds` filepath or an open `SeqVarGDSClass` object. Import other
  formats first with
  [`genometranslator::read_genome()`](https://thierrygosselin.github.io/genometranslator/reference/read_genome.html).
  Active sample and marker filters are respected and restored. Files
  opened here are closed on exit; supplied open GDS objects remain open.

- strata:

  Optional strata filepath or data frame used to add or replace
  population assignments. It must contain `INDIVIDUALS` and `STRATA`.
  Default: `strata = NULL`.

- populations:

  Optional character vector of populations to include. Use exactly two
  names for a separate two-population analysis. Its estimates have a
  pair-specific reference and should not be compared directly with
  estimates from another pair or from the full population set. Default:
  `populations = NULL`.

- random.mating:

  Logical. Random mating means that, within each `STRATA`, gametes unite
  independently of the genotypes carried by individuals. Under this
  assumption, genotype frequencies are expected to follow Hardy-Weinberg
  proportions given the observed allele frequencies. If `FALSE`, use
  dosage-based allelic matching among distinct individuals without
  making this assumption. If `TRUE`, use the allele-frequency and
  gene-diversity formulation implemented by `hierfstat::betas()`.
  Default: `random.mating = FALSE`.

- filename:

  Optional output prefix. When supplied, three tab-delimited files are
  written with suffixes `_beta.tsv`, `_within_population.tsv`, and
  `_between_populations.tsv`. Default: `filename = NULL`.

- chunk.size:

  Number of markers processed at once from the GDS. Smaller chunks
  reduce peak memory use but may increase computation time. Default:
  `chunk.size = 10000L`.

- verbose:

  Logical. Display progress and a summary of the population-specific
  estimates. Default: `verbose = TRUE`.

## Value

A named list containing:

- beta:

  One row per population with `BETA`, the shared number of contributing
  markers, estimator name, and estimator-specific statistics.

- within_population:

  Within-population matching summaries when `random.mating = FALSE`, or
  summed within-population gene diversity when `random.mating = TRUE`.

- between_populations:

  Between-population matching summaries when `random.mating = FALSE`, or
  summed between-population gene diversity when `random.mating = TRUE`.

## Details

**Allelic matching (`random.mating = FALSE`)**

Let \\g\_{\ell j}\\ be the alternate-allele dosage of individual \\j\\
at locus \\\ell\\. For distinct individuals \\j\\ and \\k\\ with calls
at that locus, the proportion of matching allele pairs is
\$\$m\_{\ell,jk} = \frac{g\_{\ell j}g\_{\ell k} + (2-g\_{\ell
j})(2-g\_{\ell k})}{4}.\$\$ Matching is 1 for the same homozygote, 0 for
opposite homozygotes, and 0.5 when at least one individual is
heterozygous (Goudet et al., 2018).

First average over jointly observed loci for each individual pair. Then
average the informative individual pairs with equal weight inside each
population and each pair of populations. Let \\M_S^i\\ be the
within-population mean for population \\i\\, and \\M_B\\ the equally
weighted mean of the between-population pair means. The estimate from
genotypic data is \$\$\hat{\beta}^{i}\_{ST} = \frac{M_S^i - M_B}{1 -
M_B}.\$\$ This is the genotypic estimator in Weir and Goudet (2017,
Table 3), as implemented in `hierfstat::fs.dosage()`.

**Allele-frequency estimator (`random.mating = TRUE`)**

Let \\p\_{\ell i}\\ be the alternate-allele frequency among \\n\_{\ell
i}\\ called chromosome copies (two per called individual) at locus
\\\ell\\ in population \\i\\. The within-population gene diversity
includes a correction for finite sample size. \$\$H\_{W,\ell i} =
\frac{n\_{\ell i}}{n\_{\ell i}-1} 2p\_{\ell i}(1-p\_{\ell i}).\$\$ For
\\K\\ included populations, the between-population gene diversity at a
locus is the mean probability of drawing different alleles from two
populations, with equal weight for each unordered population pair.
\$\$H\_{B,\ell} = \frac{2}{K(K-1)} \sum\_{i\<j} \[p\_{\ell i}(1-p\_{\ell
j}) + (1-p\_{\ell i})p\_{\ell j}\].\$\$ The function forms a single
ratio from the sums over eligible loci. \$\$\hat{\beta}^{i}\_{WT} = 1 -
\frac{\sum\_\ell H\_{W,\ell i}}{\sum\_\ell H\_{B,\ell}}.\$\$ This is the
allelic estimator in Weir and Goudet (2017, Table 3), as implemented in
`hierfstat::betas()` on the eligible markers. Use this mode when random
mating within groups is a reasonable assumption. This formulation can
count two distinct allele copies from the same individual. The two
estimators can therefore differ even with complete genotype calls.

The included populations define the reference. Changing that set changes
the reference, even for populations present in both analyses. A negative
estimate indicates less allele matching within the focal population than
in the between-population reference. A finite estimate requires positive
between-population diversity. The default also requires at least one
pair of distinct individuals with jointly observed loci in each
population.

Filtering should address genotyping quality, problematic samples, batch
effects, duplicated or structurally unsuitable markers, and the intended
dependence among loci. Rare and private alleles can contribute to
population-specific differentiation. Filtering by allele frequency
changes the set of loci contributing to the estimate.

GDS genotypes are processed by marker chunks and are not expanded into
one complete individual-by-marker tidy table. With
`random.mating = FALSE`, exact pairwise matching requires two square
sample-by-sample accumulator matrices, so memory use grows with the
square of the number of individuals. The allele-frequency formulation is
lighter because it accumulates population summaries instead.

## References

Weir, B. S. and Goudet, J. (2017). A unified characterization of
population structure and relatedness. *Genetics*, 206, 2085-2103.
[doi:10.1534/genetics.116.198424](https://doi.org/10.1534/genetics.116.198424)

Goudet, J., Kay, T. and Weir, B. S. (2018). How to estimate kinship.
*Molecular Ecology*, 27, 4121-4135.
[doi:10.1111/mec.14833](https://doi.org/10.1111/mec.14833)

Goudet, J. (2005). hierfstat, a package for R to compute and test
hierarchical F-statistics. *Molecular Ecology Notes*, 5, 184-186.
[doi:10.1111/j.1471-8286.2004.00828.x](https://doi.org/10.1111/j.1471-8286.2004.00828.x)

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
genome <- genometranslator::read_genome(
  data = "individuals.vcf.gz",
  strata = "strata.tsv"
)

beta <- beta_estimator(genome)
beta$beta

beta_random_mating <- beta_estimator(
  genome,
  random.mating = TRUE
)

# A separate analysis whose reference contains only NORTH and SOUTH.
north_south <- beta_estimator(
  genome,
  populations = c("NORTH", "SOUTH")
)
} # }
```
