# Explore and filter genomic data

Run a guided or scripted quality-control workflow on a Genomic Data
Structure (GDS) file. The workflow applies filters in a defined order,
records exclusions in the GDS, and writes diagnostics for the resulting
sample and marker panels. Choose filters and thresholds based on the
sequencing design, marker type, and analysis objective.

## Usage

``` r
explore_genomes(
  data,
  interactive.filter = TRUE,
  output = NULL,
  filename = NULL,
  verbose = TRUE,
  parallel.core = parallel::detectCores() - 1,
  ...
)
```

## Arguments

- data:

  A GDS filepath or an open, writable `SeqVarGDSClass` connection. Use
  [`genometranslator::read_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcf.html),
  [`genometranslator::read_dart()`](https://thierrygosselin.github.io/genometranslator/reference/read_dart.html)
  or
  [`genometranslator::read_plink()`](https://thierrygosselin.github.io/genometranslator/reference/read_plink.html)
  to import other formats.

- interactive.filter:

  Logical. `TRUE` (default) offers diagnostic plots and prompts for
  thresholds. `FALSE` uses named settings supplied through `...` and the
  workflow defaults.

- output:

  Optional character vector of output formats passed to
  [`genometranslator::genome_translator()`](https://thierrygosselin.github.io/genometranslator/reference/genome_translator.html).
  The default, `NULL`, skips format conversion.

- filename:

  Optional filename or prefix for the translated output. In the current
  workflow the export uses the default basename `"filtered_genome"`. For
  a custom filename, export the returned GDS with
  [`genometranslator::genome_translator()`](https://thierrygosselin.github.io/genometranslator/reference/genome_translator.html).

- verbose:

  Logical. Display progress messages. Default: `TRUE`.

- parallel.core:

  Number of processor cores passed to supported operations. Default:
  `parallel::detectCores() - 1`.

- ...:

  Named options for individual filters and workflow outputs. See the
  sections below for the available options and their batch defaults.

## Value

A named list with `gds`, the filtered open GDS connection, and `output`,
the conversion result. The latter is `"not selected"` when
`output = NULL` and `"written"` when the conversion writes a file and
returns no object. Close the GDS connection with
[`SeqArray::seqClose()`](https://rdrr.io/pkg/SeqArray/man/seqClose.html)
when finished.

## Details

The workflow updates the supplied GDS in place. Use a writable working
copy for each comparison that starts from the same set of samples and
markers. At the end of the workflow, the active GDS selection is
synchronized with the saved sample and marker whitelists.

## Filter order and options in `...`

The list gives the order of operations. Unless stated otherwise,
optional thresholds default to `NULL` and their filters are skipped in
batch mode when no threshold is supplied.

1.  **Known sample exclusions.** Supply `blacklist.id` as a character
    vector of exact GDS sample IDs or a tab-separated file with one
    column named `INDIVIDUALS`. Use character IDs to preserve leading
    zeros.
    [`filter_individuals()`](https://thierrygosselin.github.io/radr/reference/filter_individuals.md)
    applies the list without prompting, reports unknown IDs as errors
    before applying exclusions, and keeps earlier filtering reasons.
    When samples are newly excluded, it also checks for
    genotype-monomorphic markers before the next step.

2.  **Diversity Arrays Technology (DArT) reproducibility.** For DArT
    data with reproducibility scores, set `filter.reproducibility` to
    the minimum score or `"outliers"`. See
    [`filter_dart_reproducibility()`](https://thierrygosselin.github.io/radr/reference/filter_dart_reproducibility.md).

3.  **Marker panel.** The workflow checks for monomorphic markers and
    keeps markers present in every stratum by default
    (`filter.monomorphic = TRUE`, `filter.common.markers = TRUE`). Set
    either flag to `FALSE` to skip that dedicated step. Sample filters
    can still trigger a monomorphic-marker check. For an explicit marker
    panel, apply
    [`filter_whitelist()`](https://thierrygosselin.github.io/radr/reference/filter_whitelist.md)
    directly before exploration. The wrapper currently leaves
    `biallelic` undefined when a `whitelist.markers` list is supplied.

4.  **Sample quality.** `filter.individuals.missing` is the maximum
    proportion of missing genotypes per sample.
    `filter.individuals.heterozygosity` specifies lower and upper limits
    for observed heterozygosity. With depth data, use
    `filter.individuals.coverage.total`,
    `filter.individuals.coverage.median`, or
    `filter.individuals.coverage.iqr` for per-sample depth filters. The
    last uses the interquartile range of depth. See
    [`filter_individuals()`](https://thierrygosselin.github.io/radr/reference/filter_individuals.md)
    for numeric bounds and outlier rules.

5.  **Marker quality.** Set `filter.ma` to the minimum global minor
    allele count. Use `filter.coverage` for marker mean-depth bounds
    when depth data exist, and `filter.genotyping` for the maximum
    proportion of missing genotypes per marker. See
    [`filter_ma()`](https://thierrygosselin.github.io/radr/reference/filter_ma.md),
    [`filter_coverage()`](https://thierrygosselin.github.io/radr/reference/filter_coverage.md),
    and
    [`filter_genotyping()`](https://thierrygosselin.github.io/radr/reference/filter_genotyping.md).

6.  **Marker position and number.** `filter.snp.position.read` screens
    single-nucleotide polymorphisms (SNPs) by position on the read when
    that information is available. `filter.snp.number` sets the maximum
    SNP count per locus and excludes loci above it. See
    [`filter_snp_position_read()`](https://thierrygosselin.github.io/radr/reference/filter_snp_position_read.md)
    and
    [`filter_snp_number()`](https://thierrygosselin.github.io/radr/reference/filter_snp_number.md).

7.  **Linkage disequilibrium (LD).** `filter.short.ld` selects a SNP per
    shared locus using `"mac"` (highest global minor allele count),
    `"random"`, `"first"`, `"middle"`, or `"last"`. Omit it in batch
    mode to skip within-locus pruning. Set `filter.long.ld` for
    longer-range pruning. The default `ld.method = "r2"` interprets the
    cutoff as squared correlation. `long.ld.missing = TRUE` requests the
    missingness-based selection in
    [`filter_ld()`](https://thierrygosselin.github.io/radr/reference/filter_ld.md).

8.  **Mixed and duplicate genomes.** In batch mode,
    `detect.mixed.genomes = TRUE` enables
    [`detect_mixed_genomes()`](https://thierrygosselin.github.io/radr/reference/detect_mixed_genomes.md),
    with optional lower and upper `ind.heterozygosity.threshold` bounds.
    `detect.duplicate.genomes = TRUE` enables
    [`detect_duplicate_genomes()`](https://thierrygosselin.github.io/radr/reference/detect_duplicate_genomes.md).
    Supply a positive `dup.threshold` to blacklist pairs with relative
    distance strictly below that cutoff. With no positive cutoff in
    batch mode, duplicate detection produces diagnostics. Both detection
    flags default to `FALSE` in batch mode.

9.  **Hardy-Weinberg equilibrium (HWE).** The interactive workflow
    displays evidence and asks for thresholds. In batch mode,
    `filter.hwe = TRUE` enables
    [`filter_hwe()`](https://thierrygosselin.github.io/radr/reference/filter_hwe.md)
    with its defaults, including a Benjamini-Hochberg-adjusted mid-p
    cutoff of `1e-4` and a departure in at least one eligible stratum.
    For custom HWE settings, call
    [`filter_hwe()`](https://thierrygosselin.github.io/radr/reference/filter_hwe.md)
    separately. The legacy `hw.pop.threshold` and `midp.threshold`
    options have no effect in this wrapper.

## Running interactively or in a script

In interactive mode, inspect the diagnostic plots before choosing
cutoffs. Answers to prompts can replace thresholds supplied in the call.
For a repeatable script, set `interactive.filter = FALSE`, give named
thresholds, and set `random.seed` for steps that use randomness. If
omitted, the workflow generates a seed. It records the seed used.
`path.folder` sets the workflow's parent directory, which defaults to
the working directory. Call individual filters directly when you need a
different order or settings specific to a lower-level function.

## Outputs

The dated workflow directory contains the recorded arguments, seed,
filter history and per-step audit tables, diagnostic figures, and a
`filtered` subdirectory with the final marker whitelist, marker and
sample blacklists when exclusions exist, filtered strata, and final
statistics. Use
[`genometranslator::list_filters()`](https://thierrygosselin.github.io/genometranslator/reference/list_filters.html)
with `history = TRUE` to inspect filtering operations saved in the GDS.
Use
[`genometranslator::extract_individuals_metadata()`](https://thierrygosselin.github.io/genometranslator/reference/extract_individuals_metadata.html)
with `blacklist = TRUE` to inspect excluded sample IDs and their
reasons.

## See also

[`filter_individuals()`](https://thierrygosselin.github.io/radr/reference/filter_individuals.md),
[`filter_monomorphic()`](https://thierrygosselin.github.io/radr/reference/filter_monomorphic.md),
[`filter_common_markers()`](https://thierrygosselin.github.io/radr/reference/filter_common_markers.md),
[`filter_ma()`](https://thierrygosselin.github.io/radr/reference/filter_ma.md),
[`filter_genotyping()`](https://thierrygosselin.github.io/radr/reference/filter_genotyping.md),
[`filter_ld()`](https://thierrygosselin.github.io/radr/reference/filter_ld.md),
[`filter_hwe()`](https://thierrygosselin.github.io/radr/reference/filter_hwe.md),
[`genometranslator::list_filters()`](https://thierrygosselin.github.io/genometranslator/reference/list_filters.html).

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
# Work on a copy of the imported GDS. The blacklist is applied first.
guided <- radr::explore_genomes(
  data = "shark_guided.gds",
  blacklist.id = "blacklist.tsv",
  interactive.filter = TRUE
)
SeqArray::seqClose(guided$gds)

# Example thresholds for a scripted run on another working copy.
screened <- radr::explore_genomes(
  data = "shark_batch.gds",
  interactive.filter = FALSE,
  blacklist.id = c("001", "002"),
  filter.individuals.missing = 0.30,
  filter.genotyping = 0.20,
  random.seed = 42L
)
genometranslator::extract_individuals_metadata(
  screened$gds, blacklist = TRUE
)
SeqArray::seqClose(screened$gds)
} # }
```
