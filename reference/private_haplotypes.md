# Detect private phased haplotypes

Construct genuine phased haplotypes across variants sharing a `LOCUS`
and identify haplotypes observed in exactly one stratum. Unlike the
historical implementation, this function does not label a single-marker
diploid genotype string as a haplotype.

## Usage

``` r
private_haplotypes(
  data,
  strata = NULL,
  group.column = "STRATA",
  min.variants = 2L,
  min.haplotype.count = 1L,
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

- min.variants:

  Minimum variants required to define a haplotype.

- min.haplotype.count:

  Minimum chromosome count in the private stratum.

- write.files:

  Write result and summary tables.

- verbose:

  Display progress and summary messages.

- ...:

  Common arguments: `path.folder` and `internal`.

## Value

A `private_haplotypes` object containing `private.haplotypes`,
`haplotype.statistics`, `stratum.summary`, and output information.

## Details

A sample-locus observation is usable when every variant is called and
every heterozygous genotype is phased. Homozygous genotypes do not
require phase. Loci with fewer than `min.variants` active variants are
not analysed.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
private <- radr::private_haplotypes(
  "phased.gds", strata = "sample_metadata.tsv"
)
} # }
```
