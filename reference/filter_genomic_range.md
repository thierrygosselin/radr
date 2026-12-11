# Exclude a chromosome or genomic interval from a GDS

Blacklist active, whitelisted markers on a chromosome or linkage group.
The filter records `filter.genomic.range` in the genometranslator
`markers.meta` node and updates the active variant selection. Genotypes
remain in the file. Use a separate working copy to retain both panels.

## Usage

``` r
filter_genomic_range(
  data,
  chromosome,
  start = NULL,
  end = NULL,
  verbose = TRUE
)
```

## Arguments

- data:

  A writable, open genometranslator GDS (`SeqVarGDSClass`).

- chromosome:

  One chromosome name matching the GDS exactly.

- start, end:

  Optional first and last base-pair positions (1-based, both inclusive).
  Omit both to exclude the entire chromosome.

- verbose:

  Print counts of newly excluded and remaining active markers.

## Value

The same open GDS object, modified in place.

## Examples

``` r
if (FALSE) { # \dontrun{
# Use the candidate coordinates from detect_inversions().
region <- scan$candidates[1, ]
gds <- filter_genomic_range(gds, region$chromosome, region$start, region$end)
# Whole linkage group, using its exact identifier in the GDS:
gds <- filter_genomic_range(gds, chromosome = "LG14")
} # }
```
