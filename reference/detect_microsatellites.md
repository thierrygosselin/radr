# Detect candidate microsatellite motifs

Scans marker sequences for perfect tandem repeats, also called simple
sequence repeats (SSRs). A detected repeat is a sequence motif
consistent with a microsatellite; it is not evidence that the locus is
polymorphic or suitable as a microsatellite marker.

## Usage

``` r
detect_microsatellites(
  data,
  motif.lengths = 1:6,
  min.repeats = c(10, 6, 5, 4, 4, 4),
  canonicalize = TRUE,
  chunk.size = 50000L,
  save.plots = TRUE,
  plot.formats = c("png", "pdf"),
  verbose = TRUE,
  ...
)
```

## Arguments

- data:

  A GDS filepath or open `SeqVarGDSClass` object. Marker metadata must
  contain `SEQUENCE`.

- motif.lengths:

  Integer motif lengths to scan.

- min.repeats:

  Minimum consecutive copies for each motif length. Supply one value per
  `motif.lengths`, or one named value for every length.

- canonicalize:

  Group rotational and reverse-complement equivalents under one
  canonical motif label.

- chunk.size:

  Number of marker sequences scanned per chunk.

- save.plots:

  Save summary plots.

- plot.formats:

  One or both of `"png"` and `"pdf"`.

- verbose:

  Display concise progress messages.

- ...:

  Common arguments: `path.folder` and `internal`.

## Value

A `detect_microsatellites` object containing marker status, repeat hits,
candidate markers, markers with no detected repeats, markers lacking
sequence, thresholds, plots, output paths, and confirmation that the
active GDS filter was unchanged.

## Details

The scanner is implemented internally and requires no downloaded
software. Repeat thresholds are explicit and saved with every analysis.
By default, motif lengths one through six require 10, 6, 5, 4, 4, and 4
consecutive copies, respectively. Imperfect or interrupted repeats are
not detected.

## Note

Thanks to Peter Grewe for suggesting this diagnostic for radr.

## Interpretation

Markers are assigned one of three states:

- `SSR_DETECTED`: at least one qualifying perfect repeat was found;

- `NO_SSR_DETECTED`: a sequence was scanned but no repeat passed;

- `SEQUENCE_UNAVAILABLE`: the marker could not be evaluated.

Markers without sequence are never placed among markers without detected
repeats. Removing an SSR-containing marker is a separate filtering
decision.

## References

Wang X, Lu P, Luo Z (2013). GMATo: A novel tool for the identification
and analysis of microsatellites in large genomes. *Bioinformation*, 9,
541-544.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
ssr <- radr::detect_microsatellites(data = "study.gds")
ssr$candidates
} # }
```
