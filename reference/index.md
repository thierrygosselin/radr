# Package index

## Core workflow

Inspect a new dataset, run guided exploration, and review its state.

- [`explore_genomes()`](https://thierrygosselin.github.io/radr/reference/explore_genomes.md)
  : Explore and filter genomic data
- [`detect_ibm()`](https://thierrygosselin.github.io/radr/reference/detect_ibm.md)
  : Detect identity-by-missingness structure
- [`summarise_genomic_data()`](https://thierrygosselin.github.io/radr/reference/summarise_genomic_data.md)
  : Summarise genomic data
- [`radr_dependencies()`](https://thierrygosselin.github.io/radr/reference/radr_dependencies.md)
  : Check radr dependencies

## Diagnose samples and markers

Investigate missingness, duplicates, mixed samples, marker behaviour,
and data origin before filtering.

- [`detect_all_missing()`](https://thierrygosselin.github.io/radr/reference/detect_all_missing.md)
  : Detect markers with all missing genotypes
- [`detect_rare_alleles()`](https://thierrygosselin.github.io/radr/reference/detect_rare_alleles.md)
  : Evaluate read support for rare alleles
- [`detect_private_alleles()`](https://thierrygosselin.github.io/radr/reference/detect_private_alleles.md)
  : Detect private alleles
- [`detect_biallelic_problems()`](https://thierrygosselin.github.io/radr/reference/detect_biallelic_problems.md)
  : Diagnose biallelic and multiallelic variants
- [`detect_cnv()`](https://thierrygosselin.github.io/radr/reference/detect_cnv.md)
  : Diagnose candidate copy-number variation
- [`detect_duplicate_genomes()`](https://thierrygosselin.github.io/radr/reference/detect_duplicate_genomes.md)
  : Compute pairwise genome similarity or distance between individuals
  to highlight potential duplicate individuals
- [`detect_het_outliers()`](https://thierrygosselin.github.io/radr/reference/detect_het_outliers.md)
  : Diagnose heterozygosity outliers and genotype miscall
- [`detect_inversions()`](https://thierrygosselin.github.io/radr/reference/detect_inversions.md)
  : Detect candidate inversion-associated genomic intervals
- [`genome_scan_context()`](https://thierrygosselin.github.io/radr/reference/genome_scan_context.md)
  : Summarise genomic context around genome-scan signals
- [`detect_mixed_genomes()`](https://thierrygosselin.github.io/radr/reference/detect_mixed_genomes.md)
  : Detect mixed genomes
- [`detect_paralogs()`](https://thierrygosselin.github.io/radr/reference/detect_paralogs.md)
  : Detect candidate paralogous markers
- [`detect_ref_genome()`](https://thierrygosselin.github.io/radr/reference/detect_ref_genome.md)
  : Detect whether a dataset is reference-guided or de novo assembled
- [`diagnostic_pca()`](https://thierrygosselin.github.io/radr/reference/diagnostic_pca.md)
  : Inspect genomic principal components before filtering

## Filter samples and markers

Apply explicit quality-control and marker-selection decisions to GDS
data.

- [`filter_individuals()`](https://thierrygosselin.github.io/radr/reference/filter_individuals.md)
  : Filter individuals by sample ID or quality thresholds
- [`filter_genotyping()`](https://thierrygosselin.github.io/radr/reference/filter_genotyping.md)
  : Filter markers based on genotyping / missing rate
- [`filter_coverage()`](https://thierrygosselin.github.io/radr/reference/filter_coverage.md)
  : Filter markers mean coverage
- [`filter_ma()`](https://thierrygosselin.github.io/radr/reference/filter_ma.md)
  : Filter markers by minor allele count, frequency or depth
- [`filter_het()`](https://thierrygosselin.github.io/radr/reference/filter_het.md)
  : Filter heterozygosity outliers
- [`filter_fis()`](https://thierrygosselin.github.io/radr/reference/filter_fis.md)
  : Filter markers using FIS
- [`filter_hwe()`](https://thierrygosselin.github.io/radr/reference/filter_hwe.md)
  : Filter Hardy-Weinberg disequilibrium
- [`filter_ld()`](https://thierrygosselin.github.io/radr/reference/filter_ld.md)
  : Filter linkage disequilibrium
- [`filter_monomorphic()`](https://thierrygosselin.github.io/radr/reference/filter_monomorphic.md)
  : Filter monomorphic markers
- [`filter_common_markers()`](https://thierrygosselin.github.io/radr/reference/filter_common_markers.md)
  : Filter common markers between strata
- [`filter_dart_reproducibility()`](https://thierrygosselin.github.io/radr/reference/filter_dart_reproducibility.md)
  : Filter data based on DArT reproducibility statistics
- [`filter_snp_number()`](https://thierrygosselin.github.io/radr/reference/filter_snp_number.md)
  : Filter SNP number per locus/read
- [`filter_genomic_range()`](https://thierrygosselin.github.io/radr/reference/filter_genomic_range.md)
  : Exclude a chromosome or genomic interval from a GDS
- [`filter_snp_position_read()`](https://thierrygosselin.github.io/radr/reference/filter_snp_position_read.md)
  : Filter markers/SNP based on their position on the read

## Filter by lists

Include or exclude selected individuals and markers.

- [`filter_lists()`](https://thierrygosselin.github.io/radr/reference/filter_lists.md)
  : Filter individuals and markers using ID lists
- [`filter_whitelist()`](https://thierrygosselin.github.io/radr/reference/filter_whitelist.md)
  : Filter dataset with whitelist of markers

## Filter VCF files with bcftools

Apply selected filters directly to VCF files before or outside the GDS
workflow.

- [`filter_genotyping_vcf()`](https://thierrygosselin.github.io/radr/reference/filter_genotyping_vcf.md)
  : Filter SNPs in a VCF based on genotyping / missing rate (bcftools)
- [`filter_mac_vcf()`](https://thierrygosselin.github.io/radr/reference/filter_mac_vcf.md)
  : Filter VCF variants by minor allele count
- [`filter_monomorphic_vcf()`](https://thierrygosselin.github.io/radr/reference/filter_monomorphic_vcf.md)
  : Filter monomorphic SNPs in a VCF using bcftools (AC/AN-based)

## Population-genetic summaries

Calculate diversity, differentiation, relatedness, and private
variation.

- [`beta_estimator()`](https://thierrygosselin.github.io/radr/reference/beta_estimator.md)
  : Estimate population-specific genetic differentiation
- [`ibdg_fh()`](https://thierrygosselin.github.io/radr/reference/ibdg_fh.md)
  : Estimate individual genomic inbreeding with FH
- [`pi()`](https://thierrygosselin.github.io/radr/reference/pi.md) :
  Estimate nucleotide diversity
- [`private_haplotypes()`](https://thierrygosselin.github.io/radr/reference/private_haplotypes.md)
  : Detect private phased haplotypes

## Specialized analyses

Investigate specialized marker classes and run external analytical
workflows.

- [`detect_microsatellites()`](https://thierrygosselin.github.io/radr/reference/detect_microsatellites.md)
  : Detect candidate microsatellite motifs
- [`sexy_markers()`](https://thierrygosselin.github.io/radr/reference/sexy_markers.md)
  : Screen a GDS for candidate sex-linked markers
- [`run_bayescan()`](https://thierrygosselin.github.io/radr/reference/run_bayescan.md)
  : Run a BayeScan genome scan
- [`install_bayescan()`](https://thierrygosselin.github.io/radr/reference/install_bayescan.md)
  : Install BayeScan with Conda or Mamba

## Superseded interfaces

Compatibility names retained for older scripts; use the recommended
replacement documented on each page.

- [`radr_pkg_install()`](https://thierrygosselin.github.io/radr/reference/radr_pkg_install.md)
  : Legacy radr dependency helper
