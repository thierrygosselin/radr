# Filter VCF variants by minor allele count

Count allele copies from the genotypes of all samples in a VCF, retain
records meeting a minimum minor allele count (MAC), and write a
blacklist of rejected records.

## Usage

``` r
filter_mac_vcf(
  vcf,
  mac.threshold = 4L,
  out.vcf = NULL,
  blacklist.file = NULL,
  bcftools.path = "bcftools",
  compress = TRUE,
  index = TRUE,
  verbose = TRUE
)
```

## Arguments

- vcf:

  (character) Path to the input VCF (`.vcf` or `.vcf.gz`) with at least
  one sample and a `FORMAT/GT` header definition.

- mac.threshold:

  (integer) Inclusive minimum minor allele count, a non-negative whole
  number. A threshold of zero retains all records with at least one
  called allele. Default: `mac.threshold = 4L`.

- out.vcf:

  (optional, character) Output path for records passing the MAC filter.
  Relative paths are resolved from the input VCF directory. Output
  paths, including their index files, must be distinct from the input
  VCF and its index files. If `NULL`, the function generates a filename
  from the input VCF root by appending `".mac.vcf"` and `".gz"` when
  `compress = TRUE`. Default: `out.vcf = NULL`.

- blacklist.file:

  (optional, character) Path to a headerless TSV file listing excluded
  variants (`CHROM`, `POS`, `ID`). Relative paths are resolved from the
  input VCF directory. A companion file ending in `"_reasons.tsv"`
  records the exclusion reasons. If `NULL`, the function generates a
  filename from the VCF root by appending `".mac_blacklist.tsv"`.
  Default: `blacklist.file = NULL`.

- bcftools.path:

  (character) Path or name of the `bcftools` executable (e.g.
  `"bcftools"` or a full path inside a conda environment). Default:
  `bcftools.path = "bcftools"`.

- compress:

  (logical) Compress the output VCF using bgzip (`-Oz`). Default:
  `compress = TRUE`.

- index:

  (logical) Index the output VCF with tabix when `compress = TRUE`. A
  run that would leave an existing index out of date requires a
  different output VCF path. Default: `index = TRUE`.

- verbose:

  (logical) Show progress messages and bcftools command lines. Default:
  `verbose = TRUE`.

## Value

Invisibly returns a list with:

- `mac.vcf` – path to the VCF filtered on minor allele count;

- `blacklist` – path to the excluded variant list;

- `log` – path to the bcftools log file;

- `blacklist.audit` – path to the TSV with columns `CHROM`, `POS`, `ID`,
  `REF`, `ALT`, `AC` (ALT counts in VCF allele order), `AN`, `REF_AC`,
  `MAC`, and `REASON`.

## Details

- At a biallelic site, \\MAC = \min(AC, AN - AC)\\, where `AC` is the
  ALT copy count and `AN` is the total number of called allele copies. A
  site with 1 REF and 7 ALT copies has MAC 1.

- At a multiallelic site, MAC is the smallest count among the declared
  REF and ALT alleles, including alleles with zero copies.
  Reference-only records have MAC zero when at least one copy is called.

- Counts are pooled across the input samples. Each called allele in
  `FORMAT/GT` contributes one copy, including called alleles in partial
  genotypes such as `./1`. Missing alleles contribute zero copies.

- The output VCF has `INFO/AC` and `INFO/AN` recalculated from its
  genotypes. Sample order, genotype calls, and other annotations are
  retained. Other allele-frequency tags, if present, keep their input
  values.

The reason audit uses `no_called_alleles` for records with zero called
copies or an absent GT field, and `below_mac_threshold` for records
whose MAC is below the cutoff.

Use this filter to reduce per-scaffold VCFs before merging or importing
into a GDS. Recalculate MAC after sample removal or genotype masking
with
[`filter_ma`](https://thierrygosselin.github.io/radr/reference/filter_ma.md)
on the resulting GDS panel.

**Filter target:** VCF variants.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
filter_mac_vcf(
  vcf            = "chr1_freebayes_poly.vcf.gz",
  mac.threshold  = 4L,
  out.vcf        = NULL,   # will append ".mac.vcf.gz" by default
  blacklist.file = NULL,
  bcftools.path  = "bcftools"
)
} # }
```
