# Detect candidate inversion-associated genomic intervals

Scan diploid, biallelic single-nucleotide polymorphisms (SNPs) in a
genomic data structure (GDS) for regions with unusual local population
structure. Contiguous outlier windows form candidate intervals. Regional
principal component analysis (PCA), heterozygosity, and linkage
disequilibrium (LD) help evaluate each interval. Report marker-supported
candidates as putative until independent evidence establishes chromosome
orientation or breakpoints.

## Usage

``` r
detect_inversions(
  data,
  strata = NULL,
  chromosome = NULL,
  chromosome.lengths = NULL,
  reference.genome = NULL,
  reference.id = NULL,
  window.snps = 100L,
  step.snps = window.snps,
  window.bp = NULL,
  step.bp = window.bp,
  window.method = c("snps", "bp", "ld"),
  ld.window.threshold = 0.1,
  ld.window.min.snps = 50L,
  ld.window.max.snps = 500L,
  sensitivity.window.snps = NULL,
  n.pcs = 2L,
  mds.axes = 2L,
  outlier.quantile = 0.99,
  min.window.snps = max(10L, n.pcs + 2L),
  min.call.rate = 0.8,
  min.candidate.windows = 1L,
  cluster.k = 3L,
  cluster.model.max.k = 5L,
  stability.replicates = 0L,
  stability.fraction = 0.8,
  parallel.core = 1L,
  chromosome.pca = TRUE,
  chromosome.pca.max.snps = 2000L,
  arrangement.labels = c("AA", "AB", "BB"),
  known.regions = NULL,
  ld.max.snps = 500L,
  return.ld = FALSE,
  save.plots = TRUE,
  plot.formats = c("png", "pdf"),
  random.seed = 42L,
  verbose = TRUE,
  ...
)
```

## Arguments

- data:

  A GDS filepath or an open `SeqVarGDSClass` object.

- strata:

  Optional sample metadata supplied as a data frame or a tabular file.
  Supply one row per sample with a unique `INDIVIDUALS` identifier.
  Matched IDs subset the active GDS sample selection. Extra columns are
  used for the candidate metadata audit. Supply continuous covariates as
  numeric columns in a data frame. Tabular files are read as character.

- chromosome:

  Optional chromosome, linkage group, or scaffold names matching the
  active GDS labels exactly. `NULL` scans all eligible groups.

- chromosome.lengths:

  Optional chromosome-length information supplied as a named numeric
  vector, a data frame with `CHROM` and `LENGTH` columns, or a tabular
  filepath containing those columns. Explicit values override lengths
  stored in the GDS.

- reference.genome:

  Optional reference FASTA or FASTA-index (`.fai`) filepath used to
  recover chromosome lengths. When a FASTA is supplied, its accompanying
  `FASTA.fai` file must already exist. This is unnecessary when the GDS
  retains a VCF contig dictionary with declared sequence lengths.

- reference.id:

  Optional human-readable reference assembly identifier, version, or
  accession (for example, `"GCA_012345678.2"`). It is recorded in the
  returned settings and the reference-provenance table. It does not
  alter marker coordinates or sequence lengths.

- window.snps:

  Number of SNPs per fixed-count window. Default: `100L`.

- step.snps:

  Number of SNPs between consecutive window starts. Defaults to
  `window.snps` (non-overlapping windows).

- window.bp:

  Optional fixed physical window size in base pairs. When supplied,
  physical windows are used instead of fixed-SNP windows.

- step.bp:

  Distance in base pairs between physical window starts. Defaults to
  `window.bp`.

- window.method:

  Window construction method: `"snps"` for a fixed number of SNPs,
  `"bp"` for fixed physical windows, or `"ld"` for experimental
  LD-scaled windows. Supplying `window.bp` selects `"bp"`. Default:
  `window.method = "snps"`.

- ld.window.threshold:

  Adjacent-marker r-squared threshold used to end an experimental
  LD-scaled window after the minimum number of markers. Default:
  `ld.window.threshold = 0.1`.

- ld.window.min.snps:

  Minimum markers in an LD-scaled window. Default:
  `ld.window.min.snps = 50`.

- ld.window.max.snps:

  Maximum markers examined in an LD-scaled window. This bounds memory
  and computation. Default: `ld.window.max.snps = 500`.

- sensitivity.window.snps:

  Additional fixed-SNP widths for descriptive summaries of PC1 variance
  and LD. Default: `NULL`. For example, use `c(50L, 100L, 250L)` on a
  candidate chromosome.

- n.pcs:

  Number of local covariance axes retained per window.

- mds.axes:

  Number of MDS axes used to score unusual windows.

- outlier.quantile:

  Quantile of the robust window score used as the candidate threshold.

- min.window.snps:

  Minimum number of usable polymorphic SNPs required in a window after
  missing-data and variance checks.

- min.call.rate:

  Minimum genotype call rate required for a SNP within a window.

- min.candidate.windows:

  Minimum number of consecutive candidate windows required to form a
  candidate region.

- cluster.k:

  Number of clusters requested in the regional PC1 k-means fit. Default:
  `3L`.

- cluster.model.max.k:

  Largest number of regional-PC1 clusters compared by the approximate
  Gaussian BIC diagnostic. Default: `5L`.

- stability.replicates:

  Number of SNP-resampling replicates used to test assignment stability
  within each candidate. Default: `0L` (skip).

- stability.fraction:

  Number of SNP draws per replicate as a fraction of the usable regional
  SNP count, rounded with a minimum of two. Draws are made with
  replacement. Default: `0.8`.

- parallel.core:

  Number of independent R workers used for the local-PCA window scan.
  The default `1` is memory-conscious. Values greater than one open a
  separate read-only GDS connection in each worker, avoiding concurrent
  use of one connection. Each worker holds its own sample covariance
  matrix, so increase this value gradually on large datasets.

- chromosome.pca:

  Logical indicating whether an independent PCA is calculated for every
  chromosome or linkage group and coloured afterward with each candidate
  region's arrangement assignments. This diagnoses whether the same
  groups separate locally or throughout the genome.

- chromosome.pca.max.snps:

  Maximum number of evenly distributed SNPs used for each chromosome
  PCA. This bounds computation while retaining chromosome-wide coverage.
  Default: `2000`.

- arrangement.labels:

  Three labels, ordered from the lowest to highest regional PC1 cluster,
  used when `cluster.k = 3` and quantitative three-cluster support is
  present. Default: `arrangement.labels = c("AA", "AB", "BB")`.

- known.regions:

  Optional data frame describing centromeres, regions of low
  recombination, assembly gaps, or other annotations. It must contain
  `chromosome`, `start`, `end`, and `type` columns. Overlapping
  annotation types are reported for each candidate but are not used to
  select or score candidate windows.

- ld.max.snps:

  Maximum number of evenly spaced SNPs used for each regional LD matrix.
  This bounds memory use without changing the GDS input.

- return.ld:

  Logical indicating whether sampled regional LD matrices are retained
  in the result.

- save.plots:

  Logical indicating whether standard PDF and PNG diagnostic figures are
  written to the results folder. Tables are written in either case.

- plot.formats:

  One or more of `"png"` and `"pdf"`.

- random.seed:

  Integer seed used for reproducible k-means clustering.

- verbose:

  Logical indicating whether progress messages are printed.

- ...:

  Further arguments for the standard radr workflow. Use `path.folder` to
  choose the parent results directory.

## Value

An object of class `detect_inversions` containing:

- `windows`: coordinates, quality statistics, MDS coordinates, robust
  scores, and candidate flags for all analysed windows;

- `candidates`: one row per contiguous candidate region;

- `intervals`: the same candidate table under interval terminology;

- `candidate.summaries`: concise narrative summaries of the evidence,
  arrangement groups, regional LD, and boundary caution for each
  candidate;

- `diagnostics`: regional PCA scores, cluster assignments,
  heterozygosity, coverage, allele balance, cluster-number comparison,
  assignment stability, sample-metadata audit, marker loadings,
  arrangement differentiation, and optional LD matrices;

- `arrangement.genotypes`: one row per individual and candidate with
  putative arrangement genotype and relative assignment confidence;

- `homokaryotype.whitelist`: candidate-specific `AA` and `BB`
  individuals, plus `homokaryotype.all.candidates` for the intersection;
  when `strata` includes `STRATA`, candidate output folders also contain
  arrangement tables with `INDIVIDUALS`, `STRATA`, and inferred `AA`,
  `AB`, or `BB` assignments;

- `sensitivity`: optional summaries for additional fixed-SNP window
  sizes;

- `chromosome.pca`: independent chromosome or linkage-group PCA scores
  and summaries. Candidate-region arrangement labels are joined only for
  plotting and never influence these chromosome-wide PCAs;

- `chromosome.lengths`: declared or estimated chromosome lengths,
  observed marker maxima, and the provenance of each length;

- `reference.context`: reference identifier, reference path,
  chromosome-length sources, and coordinate conventions;

- `path.folder` and `output.files`: locations of written results;

- `settings`: the effective analysis settings.

## Start with a genome-wide scan

1.  Apply sample and marker quality control, then scan before LD
    pruning. Extended LD is part of the signal.

2.  Review `candidates` and the regional plots. Check cluster sizes,
    heterozygosity, LD, call rate, read depth, and metadata
    associations.

3.  Rerun promising chromosomes with overlapping windows, several window
    widths, and defensible sample and marker filters. Record how the
    interval, group assignments, and diagnostics change.

4.  Compare analyses with the full panel, with the candidate interval
    excluded, and within the interval or putative arrangements. Use
    [`filter_genomic_range()`](https://thierrygosselin.github.io/radr/reference/filter_genomic_range.md)
    on a writable copy to exclude the interval.

5.  Seek structural evidence, such as breakpoint-spanning reads, a
    validated assembly comparison, linkage mapping, or cytogenetics.

## Choose windows and check their boundaries

Each window belongs to one chromosome, linkage group, or scaffold. The
scan compares low-rank covariance summaries from local PCA across all
valid windows in the current scan using classical multidimensional
scaling (MDS). Restricting `chromosome` changes the set of windows used
for comparison.

- **Fixed SNP count** is the default. Set `step.snps` below
  `window.snps` for overlapping windows.

- **Fixed physical width** is selected by `window.bp`. Set `step.bp`
  below `window.bp` for overlapping windows.

- **LD-scaled windows** are experimental and controlled by
  `ld.window.*`.

- **Quick comparison across SNP counts** uses `sensitivity.window.snps`
  to summarise first principal component (PC1) variance and mean LD in
  additional non-overlapping windows. For new outlier calls and
  boundaries, rerun the primary scan at each width and step.

`boundary_contrast` is the median candidate-window score minus the
highest score among its available neighbouring windows on the same
chromosome. `flanking_mean_ld_r2` averages mean LD in those neighbours.
Neighbours can overlap the candidate in an overlapping scan. For a
separate background comparison, choose non-overlapping flanks or other
windows of comparable SNP count, density, missingness, and allele
frequency.

## Interpret the regional clusters

- **Number of groups.** The requested `cluster.k` controls k-means
  clustering on regional PC1. An approximate Bayesian information
  criterion (BIC) compares models from one cluster up to
  `cluster.model.max.k` where the data permit. A preferred model above
  three flags a potentially complex haploblock for review.

- **Three-group support.** `three_cluster_evidence` requires three
  inferred groups, at least three individuals in each, a smallest group
  comprising at least 5% of the samples, and a minimum gap between
  adjacent centres of one pooled within-group standard deviation.
  Candidates meeting these criteria receive the putative labels `AA`,
  `AB`, and `BB` by default and dosages 0, 1, and 2. Other candidates
  retain numeric cluster IDs with neutral group labels. The ordered
  labels follow PC1 and can be reversed across runs. Establish
  arrangement identity with structural or haplotype data.

- **Heterozygosity.** `middle_heterozygosity_excess` is the mean
  regional heterozygosity of the middle group minus the mean of the two
  outer group means. A heterokaryotype is expected to show an excess
  mainly at SNPs differentiated between arrangements. Young, weakly
  differentiated, or sparsely tagged arrangements can show little
  excess.

- **Assignment stability.** With `stability.replicates > 0`, the
  function samples regional SNPs with replacement for the same
  individuals, refits PCA and clustering, and reverses the PC1 order
  when that improves agreement with the original calls.
  `arrangement.genotypes$assignment_stability` gives the fraction of
  usable replicates agreeing for each individual.
  `candidates$assignment_stability` is the mean of those fractions. The
  separate `arrangement_confidence` is a relative distance-to-centre
  score.

- **Chromosome-wide context.** With `chromosome.pca = TRUE`, each
  chromosome gets an independent PCA using evenly distributed SNPs.
  Candidate group labels colour the resulting plots after fitting.
  Similar separation on many chromosomes warrants checking genome-wide
  structure, relatedness, and technical effects. A short haploblock can
  be diluted in a chromosome-wide PCA.

Regional PC1 loadings rank SNPs by their absolute contribution to that
axis. Pairwise allele-frequency contrasts and Hudson's fixation index
(FST) describe separation among groups inferred using the same SNPs. For
separate population comparisons, use independently defined strata and
compare windowed FST, nucleotide diversity from
[`pi()`](https://thierrygosselin.github.io/radr/reference/pi.md), and
absolute divergence from `assigner::dxy()` where suitable data are
available. See the inversion vignette for callable-site requirements.

## Check geography, filters, and technical effects

- **Geography.** Include sampling stratum or ocean basin in `strata` to
  see their associations with regional PC1 and inferred groups. The
  metadata audit describes associations, and the PCA is fit to
  genotypes. For geographic sensitivity, rerun with balanced sampling,
  within sufficiently represented groups, or with one stratum or basin
  omitted. Rare or locally absent arrangements can lead to fewer groups
  within a stratum.

- **Marker filters.** Compare defensible minimum minor allele count
  (MAC), call-rate, and depth filters in separate runs. In
  reduced-representation data, test whether the signal persists with one
  SNP per read or locus, for example by retaining the SNP with the
  highest MAC in each locus.

- **Sample filters.** Check duplicates, technical replicates, relatives,
  mixed genomes, and individuals with unusual missingness, depth, or
  heterozygosity. Compare scans on the corresponding sample subsets.

- **Technical covariates.** Add project, batch, plate, or library
  columns to `strata`. Inspect the metadata-by-group counts and PCA
  plots coloured by metadata. Candidate-level call rates use observed
  genotypes. Mean depth and heterozygote allele balance use stored read
  depth (`DP`) and allele depths (`AD`) or genometranslator
  `READ_DEPTH`, `ALLELE_REF_DEPTH`, and `ALLELE_ALT_DEPTH` nodes when
  available.

SNPs below `min.call.rate` are dropped within each window. Retained
missing genotypes are temporarily replaced with the SNP mean for PCA, so
their centred dosage is zero. Heterozygosity and pairwise-complete LD
use observed genotypes. Structured missingness or allele dropout can
still alter the PCA.

## Read the evidence score and structural status

A candidate earns one point for each observation.

- Quantitative three-group support.

- Positive middle-group heterozygosity excess.

- Positive candidate-to-flank score contrast.

- Mean regional LD higher than the mean in available flanking windows.

- Continuity across at least two candidate windows.

`evidence_strength` is `weak` for 0–2 points, `moderate` for 3–4, and
`strong` for 5. This grade prioritises follow-up. The separate
`structural_status` records `"unvalidated SNP-supported haploblock"` for
every candidate. Even three well-separated clusters can reflect
geographic structure, an unusually linked set of SNPs, technical
effects, a centromere, or another low-recombination region.
`known.regions` overlaps inform `candidate_class` and are recorded
separately from the score.

## Candidate coordinates and output files

- The tab-separated (TSV) interval table uses one-based inclusive GDS
  coordinates. The BED interval file uses zero-based, half-open
  coordinates. Both describe marker-supported intervals.

- Chromosome lengths come from `chromosome.lengths`, `reference.genome`,
  or the retained Variant Call Format (VCF) contig dictionary, in that
  order. Length lookup can match names such as `14` and `chr14`. If a
  length is unavailable, the last observed marker position is used and
  flagged as an underestimate. The candidate's chromosome percentage can
  then be overestimated.

- Each call records arguments and writes tables to its results folder.
  With `save.plots = TRUE` it also writes diagnostic plots in
  `plot.formats` (PNG and PDF by default). The result returns these
  paths in `output.files`.

## References

Li H, Ralph P (2019). Local PCA shows how the effect of population
structure differs along the genome. Genetics, 211, 289-304.
[doi:10.1534/genetics.118.301747](https://doi.org/10.1534/genetics.118.301747)
.

Faria R, Johannesson K, Butlin RK, Westram AM (2019). Evolving
inversions. Trends in Ecology & Evolution, 34, 239-248.
[doi:10.1016/j.tree.2018.12.005](https://doi.org/10.1016/j.tree.2018.12.005)
.

Wellenreuther M, Bernatchez L (2018). Eco-evolutionary genomics of
chromosomal inversions. Trends in Ecology & Evolution, 33, 427-440.
[doi:10.1016/j.tree.2018.04.002](https://doi.org/10.1016/j.tree.2018.04.002)
.

Hudson RR, Slatkin M, Maddison WP (1992). Estimation of levels of gene
flow from DNA sequence data. Genetics, 132, 583-589.

Bhatia G, Patterson N, Sankararaman S, Price AL (2013). Estimating and
interpreting FST: the impact of rare variants. Genome Research, 23,
1514-1521.
[doi:10.1101/gr.154831.113](https://doi.org/10.1101/gr.154831.113) .

Akopyan M, Tigano A, Jacobs A, Wilder AP, Therkildsen NO (2025). Genetic
Differentiation is Constrained to Chromosomal Inversions and Putative
Centromeres in Locally Adapted Populations With Higher Gene Flow.
Molecular Biology and Evolution, 42, msaf092.
[doi:10.1093/molbev/msaf092](https://doi.org/10.1093/molbev/msaf092) .

Stuart KC, Oomen RA, Tigano A, Wellenreuther M, Wold J, Field DL, Mérot
C (2026). A Beginner's Guide to Structural Variants in Eco-Evolutionary
Population Genomics. Molecular Ecology, 35(2), e70216.
[doi:10.1111/mec.70216](https://doi.org/10.1111/mec.70216) .

Schneller NM, Strugnell JM, Field MA, Johannesson K, Cooke I (2025).
Putting Structural Variants Into Practice: The Role of Chromosomal
Inversions in the Management of Marine Environments. Molecular Ecology,
34(23), e17776.
[doi:10.1111/mec.17776](https://doi.org/10.1111/mec.17776) .

## See also

[`filter_genomic_range()`](https://thierrygosselin.github.io/radr/reference/filter_genomic_range.md),
[`genome_scan_context()`](https://thierrygosselin.github.io/radr/reference/genome_scan_context.md),
and
[`vignette("detecting_inversions", package = "radr")`](https://thierrygosselin.github.io/radr/articles/detecting_inversions.md).

## Author

Thierry Gosselin <Thierry.Gosselin@csiro.au>

## Examples

``` r
if (FALSE) { # \dontrun{
scan <- detect_inversions("filtered.gds", strata = "strata.tsv")
scan$candidates

# Substitute a candidate chromosome label from your GDS.
focused <- detect_inversions(
  "filtered.gds", strata = "strata.tsv", chromosome = "LG14",
  window.bp = 1000000L, step.bp = 500000L,
  stability.replicates = 200L
)
focused$arrangement.genotypes
} # }
```
