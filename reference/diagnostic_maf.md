# MA diagnostic

Minor Allele diagnostic, help choose a filter threshold.

## Usage

``` r
diagnostic_ma(
  data,
  group.rank,
  filename = NULL,
  strata = NULL,
  group.column = "STRATA"
)
```

## Arguments

- data:

  A file in the working directory or object in the global environment in
  wide or long (tidy) formats. To import, the function uses
  [genometranslator](https://github.com/thierrygosselin/genometranslator)
  [`read_genome`](https://thierrygosselin.github.io/genometranslator/reference/read_genome.html).
  *See details of this function for more info*.

- group.rank:

  (Number) The number of group to class the MAF.

- filename:

  (optional) Name of the file written to the working directory.

- strata:

  Optional sample metadata containing `INDIVIDUALS` and `group.column`.

- group.column:

  Metadata column used to calculate local MAF.

## Details

Highly recommended to look at the distribution of MAF

## See also

[filter_ma](https://thierrygosselin.github.io/radr/reference/filter_ma.md)

## Examples

``` r
if (FALSE) { # \dontrun{
problem <- radr::diagnostic_ma(
data = tidy.salmon.data, group.rank = 10)
} # }
```
