# Estimate individual genomic inbreeding with FH

Estimate the method-of-moments FH coefficient from active biallelic GDS
genotypes. For each individual, observed homozygous genotype counts are
compared with expected homozygous counts calculated from allele
frequencies at exactly the markers called in that individual.

## Usage

``` r
ibdg_fh(
  data,
  strata = NULL,
  group.column = "STRATA",
  chunk.size = 2000L,
  min.call.rate = 0,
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

- chunk.size:

  Number of variants read at a time.

- min.call.rate:

  Minimum individual call rate retained in summaries.

- write.files:

  Write result tables and figures.

- verbose:

  Display progress and summary messages.

- ...:

  Common arguments: `path.folder` and `internal`.

## Value

An `ibdg_fh` object with individual and stratum statistics, plots, and
output information.

## Details

The implemented estimator is `(O - E) / (N - E)`, matching the
count-scale form used by PLINK's heterozygosity report. `FH_STRATUM`
uses allele frequencies from the individual's stratum; `FH_POOLED` uses
frequencies from all active samples. These are genomic method-of-moments
estimators, not direct proof that chromosome segments are identical by
descent.

## References

Keller MC, Visscher PM, Goddard ME (2011). Quantification of inbreeding
due to distant ancestors and its detection using dense SNP data.
*Genetics*, 189, 237-249.

Kardos M, Luikart G, Allendorf FW (2015). Measuring individual
inbreeding in the age of genomics. *Heredity*, 115, 63-72.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
fh <- radr::ibdg_fh("study.gds", strata = "sample_metadata.tsv")
} # }
```
