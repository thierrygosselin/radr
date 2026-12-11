# Diagnose heterozygosity outliers and genotype miscall

Compare observed and Hardy-Weinberg expected genotype frequencies for
active biallelic GDS markers. The function reports standardized
heterozygote residuals by stratum and optionally fits the Anderson
heterozygote-miscall model by MCMC to a reproducible marker subset.

## Usage

``` r
detect_het_outliers(
  data,
  strata = NULL,
  group.column = "STRATA",
  z.threshold = 4,
  estimate.miscall = TRUE,
  nreps = 2000L,
  burn.in = 500L,
  max.mcmc.markers = 10000L,
  min.mcmc.samples = 10L,
  min.mcmc.markers = 10L,
  seed = 1L,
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

  Optional metadata containing `INDIVIDUALS` and `group.column`.

- group.column:

  Metadata column defining strata.

- z.threshold:

  Absolute heterozygote-residual z-score used to flag marker-stratum
  combinations.

- estimate.miscall:

  Fit the heterozygote-miscall MCMC model.

- nreps:

  Number of MCMC iterations.

- burn.in:

  Number of initial MCMC iterations discarded.

- max.mcmc.markers:

  Maximum markers used by the MCMC model.

- min.mcmc.samples:

  Minimum called samples per stratum and marker.

- min.mcmc.markers:

  Minimum polymorphic markers per stratum.

- seed:

  Random seed used for marker subsampling and MCMC.

- chunk.size:

  Number of variants read at a time.

- write.files:

  Write statistics and figures.

- verbose:

  Display progress and summary messages.

- ...:

  Common arguments: `path.folder` and `internal`.

## Value

A `detect_het_outliers` object containing marker statistics, outliers,
MCMC results when requested, plots, and output information.

## Details

The miscall model assumes true heterozygotes can be observed as either
homozygote with a common probability. Population structure, inbreeding,
null alleles, paralogy, allele dropout, and batch effects can violate
this model. Its estimate is therefore a diagnostic under explicit
assumptions, not a universal sequencing-error rate.

MCMC runs independently within each metadata stratum. Insufficient
groups are skipped, never pooled. Minimums are safeguards, not
guarantees of statistical power. A single group assumes population
homogeneity. Posterior intervals are conditional on the model, not
convergence checks.

## Author

Eric Anderson <eric.anderson@noaa.gov> and Thierry Gosselin
<thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
outliers <- radr::detect_het_outliers(
  "study.gds", strata = "sample_metadata.tsv", burn.in = 500
)
} # }
```
