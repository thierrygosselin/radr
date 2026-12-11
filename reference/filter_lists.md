# Filter individuals and markers using ID lists

Apply any combination of individual and marker lists to a prepared
genome GDS. A whitelist keeps matching records from the current
selection. A blacklist then excludes matching records. Earlier filter
reasons are retained.

## Usage

``` r
filter_lists(
  data = NULL,
  whitelist.individuals = NULL,
  blacklist.individuals = NULL,
  whitelist.markers = NULL,
  blacklist.markers = NULL
)
```

## Arguments

- data:

  A writable genometranslator GDS connection or path to a GDS file.

- whitelist.individuals, blacklist.individuals:

  Character vector of sample IDs or a TSV with an `INDIVIDUALS` column.
  IDs are matched exactly, including leading zeros.

- whitelist.markers, blacklist.markers:

  Character vector of `MARKERS` names, numeric vector of GDS
  `VARIANT_ID` values, or a TSV with either column. When both columns
  are supplied they must identify the same rows. Variant IDs refer to
  the GDS from which they were exported.

## Value

The open GDS, with its metadata and active selection updated in place.
Close the returned connection when finished. With four NULL lists,
returns the supplied object or path as is.

## Details

All lists default to `NULL`. Duplicate IDs are counted once. Unknown or
ambiguous IDs and selections that leave no individuals or markers raise
an error before filtering. Only active, previously whitelisted records
can acquire the label `filter.lists`. Genotypes are not rescanned.
Successive calls narrow the current selection.

Each run writes its input lists, the cumulative filter history and the
standard radr audit of retained and newly excluded metadata records to a
numbered, dated folder in the working directory. To compare independent
scenarios, restore all list exclusions with
`genometranslator::reset_filters(gds, filter.lists = TRUE)` between
runs.

## See also

[`filter_whitelist()`](https://thierrygosselin.github.io/radr/reference/filter_whitelist.md),
[`genometranslator::list_filters()`](https://thierrygosselin.github.io/genometranslator/reference/list_filters.html)

## Examples

``` r
if (FALSE) { # \dontrun{
gds <- filter_lists("swordfish.gds", whitelist.individuals = adult_ids,
                    blacklist.markers = "inversion_markers.tsv")
genometranslator::reset_filters(gds, filter.lists = TRUE)
gds <- filter_lists(gds, whitelist.individuals = adult_ids)
} # }
```
