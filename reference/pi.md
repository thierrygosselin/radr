# Estimate nucleotide diversity

Estimate nucleotide diversity (\\\pi\\), the mean number of nucleotide
differences per site between two chromosome copies sampled from the same
group. Estimates are calculated within each stratum and in the pooled
sample, across the active genomic data structure (GDS) selection,
linkage groups, or fixed genomic windows.

## Usage

``` r
pi(
  data,
  strata = NULL,
  group.column = "STRATA",
  scale = c("per_variant", "per_base"),
  callable.bases = NULL,
  chunk.size = 2000L,
  write.files = TRUE,
  verbose = TRUE,
  all.sites = FALSE,
  linkage.group = FALSE,
  window.size = NULL,
  ...
)
```

## Arguments

- data:

  A genomic data structure (GDS) filepath or open `SeqVarGDSClass`
  object.

- strata:

  Optional metadata containing `INDIVIDUALS` and `group.column`.

- group.column:

  Metadata column defining strata.

- scale:

  Either `"per_variant"` (default) or `"per_base"`. Enabling `all.sites`
  selects `"per_base"` when `scale` is omitted.

- callable.bases:

  Positive callable-base denominator for a legacy `"per_base"` analysis.
  A scalar applies to all groups. A named vector can provide
  group-specific denominators, including the pooled group `OVERALL`.
  With `all.sites = TRUE`, the denominator is counted directly.

- chunk.size:

  Number of site records read at a time.

- write.files:

  Write result tables and a plot.

- verbose:

  Display progress and summary messages.

- all.sites:

  Use observed chromosome-pair counts from diploid biallelic
  single-nucleotide variants and explicit invariant nucleotide records.
  Requires invariant records in the active selection and one record per
  genomic position. Default: `FALSE`.

- linkage.group:

  Return a summary by chromosome or linkage group. Enabled automatically
  when `window.size` is supplied. Default: `FALSE`.

- window.size:

  Width in base pairs for fixed, non-overlapping windows. Default:
  `NULL`. For per-base window or linkage-group estimates, use
  `all.sites = TRUE`.

- ...:

  Common arguments: `path.folder` and `internal`.

## Value

A `pi` object containing `marker.statistics`, `population.statistics`,
`individual.statistics`, `plot`, and output information. Spatial
summaries are returned in `linkage.group.statistics` and
`window.statistics` when requested. In all-sites mode
`COUNT_DIFFERENCES` and `COUNT_COMPARISONS` are the raw pair counts,
`N_CALLABLE_BASES` counts sites with at least one comparison, and
`N_VARIABLE_SITES` counts sites with an observed difference within the
group. Individual heterozygosity is the fraction of called records that
are heterozygous in the corresponding input mode.

## Details

**Within-group comparisons**

For one group at site \\s\\, let \\r_s\\ and \\a_s\\ be the reference
and alternate allele counts, and let \\n_s = r_s + a_s\\ be the number
of called chromosome copies. A called diploid genotype contributes two
copies. If its genotype is missing, both copies are omitted. The counts
of differing and comparable unordered pairs are \$\$D_s = r_s a_s,\qquad
C_s = \frac{n_s(n_s - 1)}{2}.\$\$ When \\C_s \> 0\\, the site estimate
is \$\$\hat{\pi}\_s = \frac{D_s}{C_s} = \frac{n_s}{n_s - 1}\\2p_s(1 -
p_s), \qquad p_s = \frac{a_s}{n_s}.\$\$ The factor \\n_s/(n_s - 1)\\
accounts for drawing two distinct chromosome copies (Nei, 1987, equation
10.5).

**All-sites estimate (`all.sites = TRUE`)**

For a set of sites \\W\\, the function combines pair counts as in pixy
(Korunes and Samuk, 2021, and the 2022 corrigendum). \$\$\hat{\pi}\_W =
\frac{\sum\_{s \in W} D_s}{\sum\_{s \in W} C_s}.\$\$ Sites with more
observed chromosome pairs carry more weight. An explicit callable
invariant site adds zero differences and a positive number of
comparisons. A window with zero comparisons returns `NA`. Keep rare
variants and callable invariant sites in the analysis selection.

**Variant-panel and supplied-denominator estimates**

With `all.sites = FALSE`, the default `scale = "per_variant"` gives each
retained marker record with calls in the group equal weight. For that
set of marker records \\V\\, the estimate is
\$\$\hat{\pi}\_{\mathrm{panel}} = \frac{\sum\_{s \in
V}\hat{\pi}\_s}{\|V\|}.\$\$ With `scale = "per_base"` and a supplied
`callable.bases`, the legacy estimator divides this same sum by the
independently established number of callable bases on the matching
target. The marker-panel calculations apply the finite-sample correction
to expected heterozygosity from
[`summarise_genomic_data()`](https://thierrygosselin.github.io/radr/reference/summarise_genomic_data.md).

Physical windows start at position 1 and have inclusive endpoints. Empty
windows are retained. The final window ends at the declared contig
length when available, or at the last active site. Contig lengths define
window geometry only. With reduced-representation data the estimate is
per callable base within the retained loci.

## References

Nei M, Li WH (1979). Mathematical model for studying genetic variation
in terms of restriction endonucleases. *Proceedings of the National
Academy of Sciences*, 76, 5269-5273.
[doi:10.1073/pnas.76.10.5269](https://doi.org/10.1073/pnas.76.10.5269) .

Nei M (1987). *Molecular Evolutionary Genetics*. Columbia University
Press. Equation 10.5.

Korunes KL, Samuk K (2021). pixy: Unbiased estimation of nucleotide
diversity and divergence in the presence of missing data. *Molecular
Ecology Resources*, 21, 1359-1368.
[doi:10.1111/1755-0998.13326](https://doi.org/10.1111/1755-0998.13326) .

Corrigendum (2022). *Molecular Ecology Resources*, 22, 1228-1229.
[doi:10.1111/1755-0998.13571](https://doi.org/10.1111/1755-0998.13571) .

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
diversity <- radr::pi("study.gds", strata = "sample_metadata.tsv")

gds <- genometranslator::read_vcf(
  "populations.all.vcf", all.sites = TRUE, filter.haplotype.format = FALSE
)
diversity <- radr::pi(
  gds, strata = "sample_metadata.tsv", all.sites = TRUE,
  window.size = 50000L, write.files = FALSE
)
diversity$linkage.group.statistics
diversity$window.statistics
SeqArray::seqClose(gds)
} # }
```
