# Genomic data ecosystems compared

## 1 Purpose and scope

This source audit compares dartRverse with the ecosystem built around
`genometranslator`, `radr`, and their companion packages. It covers the
CRAN releases of `dartR.base` and `dartR.popgen` 1.3.0 (18 November
2026), and `dartR.sexlinked` and the `dartRverse` installer 1.3.0 (23
November 2026). The local comparison uses `genometranslator` 0.0.0.9001
and `radr` 0.0.0.2.
[dartR.base](https://cran.r-project.org/package=dartR.base) ·
[dartR.popgen](https://cran.r-project.org/package=dartR.popgen) ·
[dartR.sexlinked](https://cran.r-project.org/package=dartR.sexlinked) ·
[dartRverse](https://cran.r-project.org/package=dartRverse)

The distinction matters because the comparison is broader than two
filtering packages. dartRverse centres its workflow on a
`genlight`-derived object with in-memory or file-backed genotypes. The
current VCF reader can retain selected per-genotype read counts and
likelihoods. The `genometranslator`–`radr` ecosystem centres its
workflow on persistent GDS, standardized genomic evidence, recalculation
from the active data, and explicit filter provenance. These choices lead
to different strengths, limitations, and levels of readiness for
population-scale and whole-genome sequencing data.

The comparison asks four practical questions:

1.  Which input formats and biological quantities are actually retained?
2.  Are statistics recomputed from the active samples and markers?
3.  Can filtering decisions be reconstructed and audited later?
4.  What information can legitimately be written to downstream formats?

The distinction between phylogenetic interoperability and
population-genomic quality control is important. dartR has long had
broad phylogenetic and specialist export coverage. The modular releases
include tools for population differentiation, assignment, kinship, and
outlier scans.

The `radr` ecosystem prioritizes raw genotype evidence, population-aware
quality control, scalable repeated filtering, and provenance.

## 2 Why researchers should control genotyping and assembly

This report is not an argument against DArT genotyping products. I have
used them extensively, and they can be extremely valuable for marker
discovery, exploratory analyses, pilot studies, and projects in which
access to raw reads or computational expertise is limited. The concern
is narrower: for a detailed population-genomic investigation,
researchers should be able to understand, test, and reproduce the steps
that convert their reads into genotypes.

Much of my work concerns species with low population differentiation.
When the biological signal is small, it may be comparable in magnitude
to technical variation introduced by library, plate, sequencing run,
assembly, genotype calling, missing-data thresholds, or allele-frequency
filters. Small changes in pipeline parameters can alter the retained
loci, site-frequency spectrum, population structure, and downstream
estimates. Empirical comparisons have shown that RADseq assembly,
mapping, genotyping, and filtering choices can materially change
population-genetic inference (Andrews et al., 2016; Shafer et al.,
2017).

For that reason, I need to know what happened to the reads. At minimum,
a researcher should be able to answer:

- How were reads demultiplexed, trimmed, and screened for quality?
- Was locus construction de novo or reference guided, and which
  parameters controlled locus assembly and matching among individuals?
- Which aligner, reference assembly, and mapping-quality rules were
  used?
- Which genotype caller and model generated the calls?
- Which depth, likelihood, quality, allele-balance, missingness, and
  allele-frequency thresholds were applied?
- Were those statistics recalculated after samples or markers were
  removed?
- Were library, plate, lane, project, or sequencing-run effects
  examined?
- Can the complete workflow be rerun from raw reads with recorded
  software versions, commands, parameters, and random seeds?

This is not a demand that genotypes be called *manually*. On the
contrary, the workflow should be scripted, versioned, and automated.
Researchers do not need to invent an assembler or genotype caller, but
they should control the choice of software and parameters and retain the
intermediate evidence needed to evaluate the result.

The practical barrier is now much lower than it was when
reduced-representation sequencing first became common. Detailed reviews,
protocols, maintained manuals, forums, reproducible examples,
institutional support, and genomics workshops are widely available.
Stacks, for example, provides an integrated and tunable workflow for de
novo and reference-guided RADseq processing (Catchen et al., 2013;
Rochette & Catchen, 2017; Rochette et al., 2019), with an extensive
[online manual](https://catchenlab.life.illinois.edu/stacks/manual/).
Training a student to run, document, and interrogate such a workflow is
a valuable part of the scientific analysis rather than an optional
technical exercise.

The objective is not control for its own sake. It is to distinguish a
weak biological signal from a plausible technical signal, perform
sensitivity analyses, and make the path from reads to inference
inspectable by collaborators, reviewers, and future users of the data.

## 3 Overview of current genomic formats

File formats should be evaluated by what they preserve, not only by
whether a program can read them. A format may be excellent for a
specific analysis while being unsuitable as the primary record of
sequencing evidence.

| Format or family | Principal strength | Information normally retained | Recommended role |
|----|----|----|----|
| **VCF/BCF** | Standardized variant interchange | Coordinates, REF/ALT alleles, multiallelic records, filters, INFO annotations, `GT`, phase, and extensible FORMAT fields such as `GL`/`PL`, `AD`, `DP`, and `GQ` | **Preferred source and archival exchange format.** Prefer `GT` with `GL` or `PL`; retain allele depth and quality fields when available |
| **SeqArray GDS** | Compressed, indexed, disk-backed analytical storage | VCF-like variants and annotations in arrays that support selection, random access, and chunked computation | **Preferred persistent working format** for `genometranslator` and `radr` after import |
| **PLINK 2 PGEN/PVAR/PSAM** | Very fast, compact genotype analysis | REF/ALT tracking, hard calls, dosages, phase, multiallelic variants, selected VCF-style metadata, phenotypes, and covariates | Excellent **derived analysis format** for PLINK 2 workflows; generally not the sole archival record of sequencing evidence |
| **PLINK 1 BED/BIM/FAM** | Broad compatibility and efficient biallelic hard-call storage | Compact genotype dosage/calls, basic variant coordinates and alleles, sample/family fields | Useful derived compatibility format; substantially less expressive than VCF or PGEN |
| **DArT two-row allele counts** | Retains allele-specific DArT read support | Per-individual counts for both alleles, from which depth, balance, and genotypes can be evaluated | Preferred DArT input when VCF is unavailable; convert to standardized GDS for analysis |
| **DArT one- or two-row genotype reports** | Convenient vendor genotype delivery | Called genotypes and vendor locus summaries | Usable, but less informative than allele counts because the evidence behind each call is reduced or absent |
| **Genepop, FSTAT, and STRUCTURE-style genotype matrices** | Simple exchange with established population-genetics programs | Primarily sample, population, locus, and genotype codes | Legacy analysis/exchange formats only; do not use as the authoritative sequencing-data archive |

### 3.1 VCF/BCF, GDS, and PLINK serve different purposes

- **VCF or BCF is the evidence-preserving interchange format.** The VCF
  specification defines variant alleles, coordinates, filters,
  annotations, genotype calls, genotype likelihoods, depth, quality, and
  phase (Danecek et al., 2011). BCF is its binary representation. This
  is the best starting point when the caller can provide `GT` with `GL`
  or `PL`, and preferably `AD`, `DP`, `GQ`, and genotype filters. See
  the official [VCF 4.5
  specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf) and
  [HTS specifications
  repository](https://github.com/samtools/hts-specs).
- **GDS is the persistent analytical representation.** SeqArray
  reorganizes VCF-like information into compressed arrays that can be
  selected and read in chunks without materializing the complete
  genotype matrix (Zheng et al., 2017). In this ecosystem, VCF/BCF is
  imported once and GDS becomes the filtered, auditable working object.
- **PLINK is an excellent derived analysis representation.** PLINK 2’s
  PGEN/PVAR/PSAM files improve on BED/BIM/FAM by tracking REF/ALT
  alleles and supporting dosage, phase, multiallelic variants, and
  additional metadata. They are optimized for PLINK operations and broad
  analytical compatibility (Purcell et al., 2007; Chang et al., 2015).
  See the official [PLINK 2 format
  reference](https://www.cog-genomics.org/plink/2.0/formats).
- **Conversion is directional.** A rich VCF can be converted to a
  purpose-built PLINK dataset. If likelihoods, allele depths, filters,
  or annotations are discarded during that conversion, converting back
  to VCF cannot recreate them. The original VCF/BCF and the GDS audit
  trail should therefore be kept.

For this ecosystem the recommended sequence is:

1.  Preserve the original VCF/BCF, preferably with `GT`, `GL` or `PL`,
    and the available depth and quality fields.
2.  Import it with
    [`genometranslator::read_genome()`](https://thierrygosselin.github.io/genometranslator/reference/read_genome.html)
    to create or open the persistent GDS working representation.
3.  Perform QC and filtering from the active GDS state with complete
    audits.
4.  Export PGEN or BED only when a downstream PLINK-compatible analysis
    needs it.

### 3.2 Why legacy population-genetics formats are insufficient

Genepop, FSTAT, and STRUCTURE-style formats were designed for multilocus
genotype analyses rather than for preserving sequencing evidence. They
remain useful as narrow inputs to the programs and methods for which
they were created (Goudet, 1995; Pritchard et al., 2000; Rousset, 2008).
The problem is using them as the master copy of RADseq or whole-genome
data.

For RADseq, conversion to a legacy genotype matrix commonly loses or
obscures:

- per-sample REF and ALT read depth, genotype likelihood, and genotype
  quality;
- the relationship among multiple SNPs originating from the same read or
  RAD locus;
- read position, locus sequence, reference placement, and technical
  metrics;
- site and genotype filters, multiallelic state, phase, and explicit
  missingness provenance; and
- enough information to recalculate depth- and confidence-based
  statistics after samples are removed.

These losses matter because RADseq QC is not only a question of whether
a cell contains a genotype. Allele dropout, paralogy, uneven depth,
batch structure, linked SNPs on the same sequence, and genotype
uncertainty can all produce a plausible-looking genotype matrix.

At whole-genome scale, the limitations become more severe:

- plain-text genotype matrices grow very large and are slow to parse
  repeatedly;
- most operations require reading or materializing the full matrix
  rather than selecting compressed genomic ranges or annotation fields;
- variant coordinates and alleles may be represented minimally or by
  local conventions rather than a sequencing-variant schema;
- rich per-variant and per-genotype annotations have no standard
  destination; and
- programs developed for relatively small sets of approximately
  independent loci may require aggressive LD pruning and model-specific
  preparation before millions of linked variants can be analysed
  responsibly.

The last point separates the **file format** from the **analysis
model**. For example, the original STRUCTURE model assumes loci are
unlinked and in linkage equilibrium within populations (Pritchard et
al., 2000). Exporting a whole genome to STRUCTURE text does not make all
of its linked variants appropriate for that model. A legacy export
should be a deliberate, filtered endpoint—not the beginning of quality
control and not the archival dataset.

## 4 The fundamental difference: the data model

The most important difference between the two ecosystems is not the
number of functions. It is the object used internally to represent
genomic data.

dartR uses a class derived from
[`adegenet::genlight`](https://rdrr.io/pkg/adegenet/man/genlight.html).
The in-memory genotype representation uses bit-level compression for
allele dosage (Jombart & Ahmed, 2011). The optional file-backed matrix
(FBM) serves the genotype matrix from disk. In 1.3.0, functions such as
the call-rate and HWE filters and `gl.fst.pop()` can process file-backed
genotypes in blocks. Other operations, including `gl.outflank()`, decode
a genotype matrix. Locus, sample, and optional per-genotype evidence are
stored in `@other`. [dartR.base release
notes](https://cran.r-project.org/web/packages/dartR.base/news/news.html)
· [OutFLANK wrapper
source](https://github.com/cran/dartR.popgen/blob/1.3.0/R/gl.outflank.r)

The packages developed around `radr` use two complementary
representations:

1.  **SeqArray GDS is the persistent genomic data store.** GDS is a
    hierarchical, array-oriented, compressed, disk-backed format.
    SeqArray builds a sequencing-variant schema on GDS and supports
    efficient random access to samples, variants, genotypes, alleles,
    and VCF-like annotations without loading the entire dataset into
    memory (Zheng et al., 2017).
2.  **Tibbles are the analytical and reporting representation.**
    Selected data are extracted from GDS into rectangular tables and
    manipulated with focused tidyverse packages. Under the tidy-data
    model, each variable is a column, each observation is a row, and
    each cell contains one value. Each type of observational unit
    belongs in its own table (Wickham, 2014; Wickham et al., 2019). For
    example, one table describes markers, another samples, and a long
    genotype table can use one row per sample-marker observation.

GDS and tibbles are therefore not alternatives. The GDS is the
compressed source of truth; tibbles are explicit, readable views used
for calculations, joins, summaries, audits, and figures. Results can be
written back to GDS as metadata or active selections without making the
full genotype matrix an in-memory table.

### 4.1 What kinds of genomic data can each representation hold?

| Data type or property | dartR’s `genlight`-derived object | SeqArray GDS used by `genometranslator` | Tibbles used by the ecosystem |
|----|----|----|----|
| Biallelic SNP genotypes | Native strength: compact allele dosage per individual and locus | Native and compact | Straightforward in either wide or long form |
| Variable ploidy | Supported by `genlight`; values represent allele counts or frequencies within the declared ploidy | Ploidy-aware genotype arrays can be stored when represented by the importer and schema | Can represent any ploidy explicitly, but conventions must be defined |
| Multiallelic variants | Not naturally represented as one dosage value at one locus; records generally need to be removed, reduced, or split | Native VCF-style variant records may contain multiple alternate alleles | Naturally represented using allele identifiers or separate rows, although potentially large |
| Phased genotypes and haplotypes | No native phase-aware haplotype representation in the core dosage matrix | Phased genotype information and related FORMAT annotations can be retained when available in the source | Can represent haplotypes explicitly in columns/rows, but without storage compression |
| Indels and complex alleles | A biallelic dosage could be stored, but many `genlight`/dartR paths assume single-base SNP allele labels | REF and ALT strings and associated annotations can represent SNPs, indels, and other VCF records | Can store arbitrary allele strings and variant classes |
| Structural-variant annotations | Not a native strength | Can store variant records and annotations hierarchically; support by a particular analysis remains function-specific | Can describe intervals, breakpoints, and annotations explicitly |
| Dominant presence/absence markers | Values can be stored, and dartR uses `genlight` for SilicoDArT, but biological meaning depends on external datatype conventions | Can be stored with an explicit marker type and separate presence/depth semantics | Naturally represented as logical or 0/1 observations |
| Total depth per genotype | The vcfR route summarizes FORMAT `DP` as mean depth per locus among called genotypes | Retained as a sample-by-variant FORMAT field when imported | Can be analysed as a variable in a long table |
| REF and ALT depth per genotype | The vcfR route can retain REF and ALT count matrices with `read.counts = TRUE` | Retained as allele-depth arrays for compatible inputs | Can be represented explicitly, with a memory cost for large tables |
| Genotype likelihood or quality | The vcfR route can retain three Phred-scaled likelihood matrices with `likelihoods = TRUE` | Can retain VCF FORMAT annotations such as genotype quality or likelihood fields when imported | Can represent the values explicitly after selective extraction |
| Marker and sample metadata | Stored through `genlight` slots and dartR conventions such as `@other$loc.metrics` and `@other$ind.metrics` | Stored as GDS annotations with standardized extraction functions | Natural rectangular representation for joining, checking, and reporting metadata |
| Complete filter state | Successive objects and `@other$history` record much of the workflow | Active sample/variant selections and filter annotations persist in the GDS | Kept/removed audit tables make decisions directly inspectable |
| Whole-genome scale | Bit-packed or file-backed biallelic dosages. Peak memory depends on the reader, metadata, and whether the analysis runs in blocks | Compressed, disk-backed genotypes and annotations with sample and variant selection, random access, and chunked processing | Useful for selected subsets and summaries |

The ability of a container to hold a data type does not imply that every
analysis can use it. For example, SeqArray can retain multiallelic
variants and complex annotations, while an HWE or LD function may
deliberately require filtered biallelic SNPs. The advantage is that
unsupported information need not be silently destroyed during import; it
can be retained, inspected, and filtered explicitly.

### 4.2 Scale illustration: 2,000 individuals and 100,000 SNPs

Consider a modest whole-genome subset containing 2,000 individuals and
100,000 SNPs. It contains 200 million sample-by-variant genotype cells.

| Representation | Approximate implication |
|----|----|
| Ordinary R numeric matrix | 200 million double-precision values require about 1.6 GB before object overhead, metadata, missing-value structures, and temporary copies |
| Ordinary R integer matrix | About 800 MB for the genotype values alone, again before overhead and copies |
| Bit-packed biallelic dosage | The theoretical core genotype information is on the order of tens of megabytes; for example, two bits per diploid genotype would require about 50 MB, before object metadata and implementation overhead |
| Plain VCF containing only `GT` | Approximately 0.8 GB is plausible from three genotype characters plus a separator per cell, before site columns and headers; the exact size depends on genotype spelling and missingness |
| Plain VCF containing `GT:AD:DP:GQ` | Commonly several gigabytes because every cell also carries text representations of allele depth, total depth, and genotype quality |
| Compressed VCF/BCF or GDS | Size is highly data-dependent because missingness, allele frequencies, repeated strings, annotations, compression method, and depth fields all matter; dimensions alone cannot provide a defensible file-size prediction |

These values illustrate scale. Compare the retained fields as well as
file sizes. A dosage-only object stores fewer values than a dataset that
also retains allele depth, genotype quality, filters, and other
annotations.

Opening a SeqArray GDS reads its structure and selection metadata.
Genotypes are decoded when a function reads them. Time the import,
reopen, and analysis steps separately, and record whether the analysis
decodes the entire matrix or reads it in blocks.

Actual project-specific values should be reported rather than estimated.
The following pattern records file sizes and connection times without
extracting the complete genotype matrix:

Code

``` r

vcf <- "study.vcf.gz"
gds.file <- "study.gds"

data.frame(
  file = c(vcf, gds.file),
  size_gib = file.info(c(vcf, gds.file))$size / 1024^3
)

open.time <- system.time({
  genome <- genometranslator::read_genome(
    data = gds.file,
    verbose = FALSE
  )
})

close.time <- system.time({
  SeqArray::seqClose(genome)
})

open.time
close.time
```

This measures the cost of reopening an already imported GDS. It should
not be presented as the time required to read or analyse every genotype.
Extraction time must be benchmarked separately for the particular subset
and fields used by an analysis.

### 4.3 Why GDS was chosen

The decision to build around GDS was made approximately a decade ago,
before whole-genome resequencing became routine in many of these
projects. It was a strategic, long-term choice: reduced-representation
datasets were already growing, and it was clear that repeatedly
materializing complete genomic matrices in memory would not remain
sustainable as projects moved toward whole genomes.

That choice now allows the same overall workflow to span DArT, RADseq,
and whole-genome data while retaining richer evidence than a dosage
matrix alone. The objective was not merely to make today’s filtering run
faster. It was to avoid redesigning the ecosystem when variant counts
reached millions, depth and allele balance became essential QC
variables, and analyses needed to be resumed from a persistent filtered
state.

### 4.4 Division of responsibilities around the data model

| Responsibility | Package |
|----|----|
| STACKS/genotyping workflows | `stackr` |
| Standardization | `standart` |
| Reference placement and genome-coordinate work | `scaffoldr` |
| Format detection, translation, metadata normalization, and GDS construction | `genometranslator` |
| Quality control, filtering, diagnostics, and genomic discovery | `radr` |
| Downstream individual and sex assignment | `assigner` |

This separation is intentional. `genometranslator` should not decide
which markers are biologically acceptable, and `radr` should not require
a different implementation for every input format. Once information is
normalized in GDS, the same QC method can operate on DArT, VCF, PLINK,
or another supported source.

## 5 Reading: format names are not enough

The preferred input is a **VCF containing called genotypes (`GT`) and
genotype likelihoods (`GL`) or Phred-scaled genotype likelihoods
(`PL`)**. When the sequencing pipeline provides them, allele depth
(`AD`), total depth (`DP`), genotype quality (`GQ`), and genotype-level
filters (`FT`) should also be retained. A called genotype alone records
the pipeline’s final decision; likelihoods and read depths retain
evidence needed to evaluate that decision.

The following table lists genotype inputs, rather than merely naming
broad format families. Preferred inputs are listed first. It reflects
the inspected package sources as of the date of this report.

| Preference and input | dartR reader | [`genometranslator::read_genome()`](https://thierrygosselin.github.io/genometranslator/reference/read_genome.html) detection and underlying reader | Important consequence |
|----|----|----|----|
| **1. VCF (`.vcf` or `.vcf.gz`) with `GT` and `GL` or `PL`** | [`dartR.base::gl.read.vcf()`](https://github.com/cran/dartR.base/blob/1.3.0/R/gl.read.vcf.r) supports a vcfR route with optional allele counts and likelihoods, and a C++ route for diploid SNP calls | Dispatches to [`genometranslator::read_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcf.html), which can preserve VCF INFO and FORMAT fields in SeqArray GDS | Specify which parser and evidence fields each workflow retains |
| **2. DArT two-row allele-count CSV** | No count-preserving reader was identified. `gl.read.dart()` recognizes one- and two-row genotype encodings, but its detector is not a reader for arbitrary per-allele counts | Detects DArT `counts` and dispatches to [`genometranslator::read_dart()`](https://thierrygosselin.github.io/genometranslator/reference/read_dart.html) | Preferred when DArT input is required: observed read support is retained separately for both alleles in every individual-marker cell |
| DArT two-row SNP genotype CSV | [`dartR.base::gl.read.dart()`](https://search.r-project.org/CRAN/refmans/dartR.base/html/gl.read.dart.html); automatically distinguishes the supported one- and two-row genotype reports | Detects DArT `2rows` and dispatches to [`genometranslator::read_dart()`](https://thierrygosselin.github.io/genometranslator/reference/read_dart.html) | Both read the called genotypes, but this is not equivalent to retaining per-allele counts |
| DArT one-row SNP genotype CSV | [`dartR.base::gl.read.dart()`](https://search.r-project.org/CRAN/refmans/dartR.base/html/gl.read.dart.html) | Detects DArT `1row` and dispatches to [`genometranslator::read_dart()`](https://thierrygosselin.github.io/genometranslator/reference/read_dart.html) | Both supported; less underlying evidence is available than in the count report |
| SilicoDArT presence/absence CSV | [`dartR.base::gl.read.silicodart()`](https://search.r-project.org/CRAN/refmans/dartR.base/html/gl.read.silicodart.html) | Detects SilicoDArT and dispatches to [`genometranslator::read_dart()`](https://thierrygosselin.github.io/genometranslator/reference/read_dart.html) | Both recognize dominant presence/absence markers |
| Count-valued SilicoDArT CSV | No distinct count-preserving route identified | Detects count-valued SilicoDArT through [`genometranslator::read_dart()`](https://thierrygosselin.github.io/genometranslator/reference/read_dart.html) | Presence/absence and its read support can remain distinct in GDS |
| PLINK binary files (`.bed`, `.bim`, `.fam`) | [`dartR.base::gl.read.PLINK()`](https://github.com/cran/dartR.base/blob/1.3.0/R/gl.read.PLINK.r) decodes BED in blocks through an FBM | `read_plink()` imports the binary fileset | Compare dosages against the allele labels because the counted allele depends on the importer |
| PLINK text files (`.ped`, `.map`) | Reads PED directly in R, with an optional MAP for coordinates. Uses PLINK when `plink.flags` is supplied | Detects PED/MAP and calls PLINK 2 through `read_plink()` to stage a VCF | External-tool requirements depend on the route |
| PLINK transposed files (`.tped`, `.tfam`) and PLINK 2 filesets (`.pgen`, `.pvar`, `.psam`) | The inspected `gl.read.PLINK()` supports BED and PED filesets | Detects these filesets and calls PLINK 2 through `read_plink()` to stage a VCF | Check the genotype and coordinate information retained in the staged VCF |
| Generic SNP genotype CSV (`0/1/2` or nucleotide pairs) | [`dartR.base::gl.read.csv()`](https://search.r-project.org/CRAN/refmans/dartR.base/html/gl.read.csv.html) | A standardized wide or long TSV/tibble is detected and normalized internally | The required table conventions differ; these are dosage/call tables, not substitutes for VCF likelihoods or allele depths |
| Aligned FASTA sequence files | [`dartR.base::gl.read.fasta()`](https://search.r-project.org/CRAN/refmans/dartR.base/html/gl.read.fasta.html); biallelic SNPs are extracted and multiallelic sites skipped | No FASTA genotype reader is dispatched by `read_genome()` | A genuine dartR-only direct reader in this comparison |
| Genepop (`.gen`) | No direct core genotype reader identified in the inspected dartR exports | Detects and dispatches to [`genometranslator::read_genepop()`](https://thierrygosselin.github.io/genometranslator/reference/read_genepop.html) | Normalized through the common interface |
| FSTAT (`.dat`) | No direct core genotype reader identified in the inspected dartR exports | Detects and dispatches to [`genometranslator::read_fstat()`](https://thierrygosselin.github.io/genometranslator/reference/read_fstat.html) | Normalized through the common interface |
| SeqArray GDS (`.gds`) | No direct GDS-to-`genlight` reader among the inspected `gl.read.*()` functions | Detects a GDS file and opens it; an existing `SeqVarGDSClass` connection is also accepted | Persistent filters and annotations are restored without loading the complete genotype matrix |
| VCF Zarr (`.vcz`, `.zarr`) | No direct VCF Zarr reader identified in the audited releases | `read_genome()` dispatches to `read_vcz()` using `vcztools` | Inspect the retained VCF fields for the selected input |
| Apache Parquet (`.parquet`) | No direct genotype reader identified | Detects Parquet and normalizes its tabular content internally | Useful for package-native tabular data, but it is not a VCF-equivalent variant schema |
| Legacy RAD/FST (`.rad`) | No direct reader identified | Detects and reads the legacy package format internally; deprecated | Supported for migration, not recommended for new data |
| `genind`, `genlight`, or `gtypes` R objects, including `.rds` | `genlight` is dartR’s native object | Detects the object/class and dispatches to `read_genind()`, `read_genlight()`, or `read_gtypes()` | Allows migration into the standardized ecosystem |

[`dartR.popgen::gl.read.structure()`](https://cloud.r-project.org/web/packages/dartR.popgen/refman/dartR.popgen.html#gl.read.structure)
is not counted above as a genotype importer: it reads output files
produced by STRUCTURE and returns run summaries and Q-matrices. It
serves a useful but different purpose.

For `genometranslator`, users normally need only:

Code

``` r

genome <- genometranslator::read_genome(
  data = "study.vcf.gz",
  strata = "study_strata.tsv"
)
```

`read_genome()` detects the supported input and dispatches to the
appropriate engine. The exported `read_*()` functions remain available
when a user needs format-specific arguments, but they are not required
for routine import.

### 5.1 VCF evidence retained by each reader

With dartR.base 1.3.0’s default `parser = "vcfR"`, `read.counts = TRUE`
stores REF and ALT counts from `AD` or `BSDP` in `@other$geno.metrics`.
In genotype mode, `likelihoods = TRUE` stores three normalized Phred
likelihood matrices from `PL` or converted `GL` for biallelic genotypes.
Both switches default to `FALSE`. Available `DP` is summarized as mean
depth per locus among called genotypes. The vcfR parser loads the VCF
into memory. With `fbm = TRUE`, the resulting genotype matrix is
file-backed, while the optional counts and likelihood matrices are held
in memory. [dartR.base 1.3.0 VCF
reader](https://github.com/cran/dartR.base/blob/1.3.0/R/gl.read.vcf.r)

The optional `parser = "cpp"` uses tidypopgen and reads diploid
biallelic SNP calls and fixed VCF columns in blocks. This route skips
indels and retains selected locus annotations. Read counts, likelihoods,
and the `DP` summary require the vcfR route. [dartR.base release
notes](https://cran.r-project.org/web/packages/dartR.base/news/news.html)

`genometranslator::read_vcf(vcf.metadata = TRUE)` retains compatible
FORMAT annotations in GDS, including per-genotype `AD`, `DP`, `GQ`,
`GL`, and `PL` when present. The separate `markers.info` argument
controls INFO fields. The importer expects a leading `GT` field and
retains represented invariant sites when called with `all.sites = TRUE`.
Check the [converter
comparison](https://thierrygosselin.github.io/genometranslator/articles/converter_comparison.html)
for field-level import and export limits.

### 5.2 Why VCF is preferred

VCF is preferred because it is a documented, community-maintained
interchange standard rather than a vendor-specific report layout. It
defines variant coordinates, REF and ALT alleles, filters, INFO
annotations, and extensible per-sample FORMAT fields (Danecek et al.,
2011). In particular, `GT` records the genotype call, `GL` records
log10-scaled genotype likelihoods, and `PL` records the corresponding
Phred-scaled likelihoods. This makes the meanings and ordering of the
values portable between compliant tools. See the [official VCF
specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf) and the
[HTS specifications repository](https://github.com/samtools/hts-specs).

The preferred VCF therefore contains `GT` plus `GL` or `PL`, rather than
`GT` alone. Retaining `AD`, `DP`, `GQ`, and `FT` where available further
strengthens quality control. It allows downstream analyses to revisit
confidence, allele balance, depth, and filters instead of treating every
called genotype as equally certain.

### 5.3 If DArT input is required, prefer two-row allele counts

DArT deliverables are not interchangeable. The principal forms
encountered by this ecosystem are:

- **one-row SNP genotype reports**, containing a called diploid genotype
  per individual and marker;
- **two-row SNP genotype reports**, using separate binary rows for the
  two alleles but still representing genotype calls rather than read
  counts;
- **two-row allele-count reports**, containing the observed read support
  for each allele in each individual; and
- **SilicoDArT reports**, representing dominant presence/absence
  markers, which may also contain count-valued read support.

If a project must work from DArT output, the preferred input is the
**two-row allele-count report**, not merely a two-row binary genotype
report. The two rows preserve, for each individual and marker, the
observed read depth supporting each allele.
[`genometranslator::read_dart()`](https://thierrygosselin.github.io/genometranslator/reference/read_dart.html)
can retain those allele-specific counts, total depth, and the derived
genotype in GDS.

Allele-specific depth makes it possible to evaluate allelic balance in
heterozygotes, weakly supported calls, allele dropout, unusually deep
markers, batch effects, and minor allele depth. It also permits relevant
summaries to be recomputed after individuals are removed. A called
genotype or an average depth per marker cannot reconstruct this
sample-by-marker evidence. The inspected dartR import path reduces the
data to a `genlight` genotype matrix and marker-level metrics; it does
not retain the full REF/ALT count matrix.

### 5.4 What dartR actually does with DArT depth

`gl.read.dart()` 1.3.0 reads genotype rows in blocks and can keep them
in an FBM. It recognises one-row dosage and two-row binary genotype
reports from their call codes and the number of rows per locus.
Arbitrary per-allele read counts exceed the supported call codes of
those genotype reports. [DArT CSV reader
source](https://github.com/cran/dartR.base/blob/1.3.0/R/utils.read.dart.r)

For ordinary DArT genotype input, dartR may calculate a marker-level
`rdepth` using the number of called individuals, genotype-derived
allele-presence proportions, and the imported DArT summary columns
`AvgCountRef` and `AvgCountSnp`. That quantity is an estimated average
for the marker. It is not the matrix of observed REF and ALT read counts
for every sample-marker pair.

This distinction matters because two datasets may have the same genotype
and average marker depth but very different allelic balance, dropout,
batch effects, or support for rare alleles. For population-genomic QC,
the count report is therefore the preferred DArT input whenever
available.

## 6 Recalculation after samples are removed

It would also be incorrect to say that dartR never recalculates
statistics. `gl.read.dart(recalc = TRUE)` recalculates several
genotype-derived locus metrics, including call rate, observed genotype
frequencies, and average PIC. Many dartR filters maintain flags
indicating whether a metric is current.

The limitation is narrower:

- DArT-supplied technical summaries that cannot be reconstructed from
  the `genlight` genotype matrix remain properties of the original DArT
  report.
- Some filters expose a `recalc` option and do not always enable it by
  default.
- Marker-level reconstructed depth cannot replace sample-by-marker REF
  and ALT counts that were never retained.
- A function call in `@other$history` records intent, but it is not a
  complete table of exactly which markers and samples were removed and
  retained.

In the GDS workflow, functions such as
[`summarise_genomic_data()`](https://thierrygosselin.github.io/radr/reference/summarise_genomic_data.md)
recompute statistics from the active samples and markers. Reopening with
`read_genome()` reapplies the saved whitelists. Functions that
resynchronise the GDS, such as
[`filter_hwe()`](https://thierrygosselin.github.io/radr/reference/filter_hwe.md),
use those whitelists when defining the analysis panel. radr filters can
record exclusion reasons and per-step audit tables, with details
specific to each filter.

## 7 Detection and filtering

| QC question | dartR | radr | Material difference |
|----|----|----|----|
| Missing genotypes per marker | `gl.filter.callrate()` | [`filter_genotyping()`](https://thierrygosselin.github.io/radr/reference/filter_genotyping.md) | radr recomputes active-sample missingness and writes complete marker audits |
| Missingness and heterozygosity per individual | Reporting, subsetting, and call-rate tools | [`filter_individuals()`](https://thierrygosselin.github.io/radr/reference/filter_individuals.md) | radr integrates sample missingness, heterozygosity, coverage, audit, and subsequent monomorphism checks |
| All-missing markers | `gl.filter.allna()` | [`detect_all_missing()`](https://thierrygosselin.github.io/radr/reference/detect_all_missing.md) plus relevant filters | radr separates diagnosis from removal |
| Rare alleles | `gl.filter.maf()` accepts frequency and count-style thresholds | [`filter_ma()`](https://thierrygosselin.github.io/radr/reference/filter_ma.md) accepts `"mac"`, `"maf"`, or `"mad"` via `ma.stats` | The radr MAC mode compares observed allele counts directly. MAD uses allele-read support. |
| REF/ALT calibration | Genlight dosage orientation and locus metrics | Count-, depth-, or ancestral-state calibration | radr can redefine the observed minor allele after sample filtering and distinguish count-based from depth-based evidence |
| Markers shared among strata | `gl.filter.callrate(method = "pop")` intersects loci passing the threshold in every population | [`filter_common_markers()`](https://thierrygosselin.github.io/radr/reference/filter_common_markers.md) checks marker representation across strata | The genotype call-rate cutoff and the representation requirement answer different questions |
| Monomorphic markers | `gl.filter.monomorphs()` and options such as `mono.rm` in individual call-rate filtering | [`filter_monomorphic()`](https://thierrygosselin.github.io/radr/reference/filter_monomorphic.md) and rechecks in filters such as [`filter_individuals()`](https://thierrygosselin.github.io/radr/reference/filter_individuals.md) | Check monomorphism again when the sample panel changes |
| DArT reproducibility | `gl.filter.reproducibility()` | [`filter_dart_reproducibility()`](https://thierrygosselin.github.io/radr/reference/filter_dart_reproducibility.md) | Both necessarily use a DArT pipeline metric; radr labels and audits that provenance |
| Read depth | `gl.filter.rdepth()` uses locus metrics, including mean called-genotype `DP` imported through the vcfR route | [`filter_coverage()`](https://thierrygosselin.github.io/radr/reference/filter_coverage.md) uses retained depth for sample and marker summaries | Review whether the rule operates on locus averages or the individual genotype calls |
| Secondary SNPs on reads | `gl.filter.secondaries()` | [`filter_snp_number()`](https://thierrygosselin.github.io/radr/reference/filter_snp_number.md) and [`filter_snp_position_read()`](https://thierrygosselin.github.io/radr/reference/filter_snp_position_read.md) | radr separates number-per-locus and position-on-read decisions |
| HWE | Exact or chi-square tests, by population or pooled, with optional multiple-testing adjustment | Exact mid-p tests within strata, Benjamini–Hochberg by default, and a whole-marker removal rule | The choice of groups, eligible tests, adjustment, and removal rule can change the retained panel. |
| Excess heterozygosity | `gl.report.hwe()` and `gl.filter.hwe()` support `direction = "excess"` and `min.hobs`. The older excess-heterozygosity wrappers are deprecated | [`detect_paralogs()`](https://thierrygosselin.github.io/radr/reference/detect_paralogs.md), [`detect_het_outliers()`](https://thierrygosselin.github.io/radr/reference/detect_het_outliers.md) and HWE diagnostics | Review excess together with depth, allele balance, and mapping |
| Duplicate samples | `gl.report.replicates()` and KING report/filter functions. The KING screen can use calls, likelihoods, or read counts | [`detect_duplicate_genomes()`](https://thierrygosselin.github.io/radr/reference/detect_duplicate_genomes.md) reports genotype identity and documents decisions | Relatedness estimates depend on the estimator and genotype evidence |
| Mixed or contaminated samples | `gl.report.contamination()` and `gl.filter.contamination()` use genotype patterns and can use locus depth, plate positions and REF/ALT counts | [`detect_mixed_genomes()`](https://thierrygosselin.github.io/radr/reference/detect_mixed_genomes.md) screens individual heterozygosity outliers | Interpret flags in the context of sample quality, ancestry and batch metadata |
| Identity by missingness | No close dedicated equivalent found | [`detect_ibm()`](https://thierrygosselin.github.io/radr/reference/detect_ibm.md) | radr can expose wet-lab plate/lane structure encoded in missingness |
| Private alleles | `gl.report.pa()` compares pairs or one population with the rest. `gl.filter.pa()` selects loci for a specified pair | [`detect_private_alleles()`](https://thierrygosselin.github.io/radr/reference/detect_private_alleles.md) reports REF or ALT observed in exactly one adequately called sampled stratum | Define the comparison strata and examine sampling and missingness |
| Rare-allele support and biallelic problems | `gl.report.maf()` summarizes rarity. The contamination screen can use allele read balance | [`detect_rare_alleles()`](https://thierrygosselin.github.io/radr/reference/detect_rare_alleles.md) evaluates read support for rare alleles. [`detect_biallelic_problems()`](https://thierrygosselin.github.io/radr/reference/detect_biallelic_problems.md) checks genotype representation | Use the current counts and allele-specific depth to review the candidate |
| Linkage disequilibrium | `gl.report.ld.map()` computes LD for mapped SNPs. `gl.filter.ld()` applies marker removal rules to reported pairs | [`filter_ld()`](https://thierrygosselin.github.io/radr/reference/filter_ld.md) uses active genomic coordinates and records marker decisions | Compare LD windows, pruning rules, grouping, and the sample panel |
| Sex-linked markers | `dartR.sexlinked` reports, retains, drops, and infers sex | [`sexy_markers()`](https://thierrygosselin.github.io/radr/reference/sexy_markers.md) combines presence, heterozygosity, and normalized depth while treating SilicoDArT as dominant | radr preserves evidence by method and produces an assignment-ready panel without interpreting dominant data as diploid heterozygosity |
| Inversion candidates | No equivalent identified in the inspected modules | [`detect_inversions()`](https://thierrygosselin.github.io/radr/reference/detect_inversions.md) | radr-specific discovery workflow |

### 7.1 Count thresholds when call rates vary

For biallelic SNPs, `filter_ma(ma.stats = "mac")` calculates m_j =
\min(n\_{\mathrm{REF},j}, n\_{\mathrm{ALT},j}) from the active GDS
genotypes at marker j. A cutoff of k requires m_j \ge k. With
`ma.stats = "maf", calibrate.alleles = "count"`, the filter uses m_j /
(n\_{\mathrm{REF},j} + n\_{\mathrm{ALT},j}).

The global `gl.filter.maf()` path in dartR.base 1.3.0 converts a valid
count-style threshold k \> 1 to k/(2N) for N diploid samples. The
marker’s MAF is calculated from the n_j samples with genotype calls at
that marker. The comparison m_j/(2n_j) \ge k/(2N) is equivalent to m_j
\ge k n_j/N. [Global filter
source](https://github.com/cran/dartR.base/blob/1.3.0/R/gl.filter.maf.r#L115-L209)
· [Observed allele frequency
source](https://github.com/cran/dartR.base/blob/1.3.0/R/gl.alf.r)

**The same rule applies to DArT one-row and two-row SNP genotype reports
imported with `gl.read.dart()` and to VCF genotype calls imported with
`gl.read.vcf()`.** `gl.filter.maf()` recalculates MAF from the genotype
calls in the dartR object. Given the same diploid samples and calls at a
biallelic SNP, all three input formats give the same filtering decision.

With 100 diploid samples, `threshold = 3` gives a frequency cutoff of
0.015. A SNP with 66 called samples and two observed minor allele copies
passes because 2/132 \> 3/200. The same SNP fails an observed MAC cutoff
of 3. With complete diploid calls, the criteria are algebraically
equivalent. With missingness, the minimum integer count drops only at
cutoff-specific call-rate boundaries. Evaluate which discordant loci
survive the full workflow before assessing downstream effects.

[`radr::filter_mac_vcf()`](https://thierrygosselin.github.io/radr/reference/filter_mac_vcf.md)
can apply an observed-copy threshold before GDS import. It counts REF
and ALT copies from the input VCF genotypes. Use
`filter_ma(ma.stats = "mac")` to evaluate the GDS panel after later
sample changes or genotype masking.

### 7.2 Hardy–Weinberg filtering by stratum

Both defaults use exact mid-p tests by population or stratum. In
dartR.base 1.3.0, `gl.filter.hwe()` offers pooled testing and a
chi-square option. Multiple-testing adjustment is optional and off by
default. When enabled, the default Benjamini–Yekutieli adjustment is
applied jointly to the tested locus–population combinations. `direction`
selects the departure to flag using the sign of observed minus expected
heterozygosity. [dartR.base 1.3.0 HWE
filter](https://github.com/cran/dartR.base/blob/1.3.0/R/gl.filter.hwe.r)

radr’s
[`filter_hwe()`](https://thierrygosselin.github.io/radr/reference/filter_hwe.md)
applies Benjamini–Hochberg adjustment within each stratum by default. It
requires eligible sample size, call rate and polymorphism for each test.
It retains loci with zero eligible strata as untested. Review the
evidence tables and compare retained panels across HWE rules. Pooled
tests can flag structure-informative loci through the Wahlund effect.
[Pearman et al. (2022)](https://doi.org/10.1111/1755-0998.13646).

### 7.3 Putative paralogs

The dartR HWE excess screen and the radr paralog diagnostics can both
flag unusual genotype proportions. Duplication, collapsed loci, sex
linkage, population mixture, contamination, and genotyping error can
produce similar patterns. Use coverage, allele balance, reproducibility
and reference placement to evaluate candidate paralogs.

### 7.4 Rare and private alleles

[`detect_private_alleles()`](https://thierrygosselin.github.io/radr/reference/detect_private_alleles.md)
requires genotype calls in every compared stratum and reports an allele
observed in exactly one of them. In an AD- or DArT allele-count GDS,
[`detect_rare_alleles()`](https://thierrygosselin.github.io/radr/reference/detect_rare_alleles.md)
can check read support for those candidates. Match the results by
marker, stratum, and REF or ALT allele. The [Get started
example](https://thierrygosselin.github.io/radr/articles/using_radr.html#check-read-support-for-rare-private-alleles)
shows the join, and the [DArTseq review
table](https://thierrygosselin.github.io/radr/articles/using_radr.html#reviewing-private-alleles-in-dartseq-data)
covers sampling, missingness and dropout.

### 7.5 Differentiation outliers

`dartR.popgen::gl.outflank()` 1.3.0 passes one dosage column per SNP to
OutFLANK, correcting the earlier duplication of allele columns. The same
release includes `gl.run.bayescan()`. Like
[`radr::run_bayescan()`](https://thierrygosselin.github.io/radr/reference/run_bayescan.md),
it uses an external BayeScan executable, and the sign of alpha helps
label significant high- and low-differentiation candidates. Run pcadapt
separately from these dartRverse modules. [dartR.popgen release
notes](https://cran.r-project.org/web/packages/dartR.popgen/news/news.html)

## 8 Writing and the `gl2*` functions

dartR exports to many phylogenetic and specialist programs. A round trip
depends on both the fields retained by the reader and the fields emitted
by the writer.

| Writer or pattern | What the inspected code does | Limitation or risk |
|----|----|----|
| `gl2vcf()` | Recodes SNP genotypes through PLINK 1.9 and pins allele orientation from `loc.all` | Exports a genotype VCF. Selected counts and likelihoods stored at import are omitted |
| DArT SNP to VCF | Writes a genotype VCF from DArT SNP calls and allele labels | Original per-genotype read evidence requires an input and writer that both carry those fields |
| SilicoDArT to VCF/PLINK | Both `gl2vcf()` and `gl2plink()` now require SNP data | The datatype check protects the dominant presence/absence interpretation |
| `gl2plink()` missing data | Uses the PLINK missing allele pair `0 0` | Check missing genotype counts after conversion |
| `gl2plink()` alleles | Extracts alleles using fixed character positions in labels such as `A/T` | The recoding assumes single-character biallelic alleles |
| `gl2vcf()` coordinates | Uses explicitly requested locus fields first, then chromosome and position slots. Unset coordinates are represented by zero | The earlier small-position heuristic was removed. Validate coordinate fields against the reference |
| `gl2vcf()` external command | Checks for PLINK, quotes paths and reports nonzero exit status from [`system2()`](https://rdrr.io/r/base/system2.html) | Requires PLINK 1.9 and an accessible output directory |
| Temporary files | PLINK intermediates for `gl2vcf()` use fixed names in the session temporary directory. The writer cleans up several intermediates after a successful export | Check temporary and output files when diagnosing failures |
| `gl2gds()` | Writes an SNPRelate GDS containing genotypes, IDs, coordinates and alleles. Release 1.3.0 corrects per-locus sorting and dosage orientation | The exported SNPRelate schema carries a narrower field set than a SeqArray import made directly from the source VCF |
| Specialist `gl2*` exporters | Many correctly target PHYLIP, PAUP, SNAPPER, TreeMix, BayesAss, GenAlEx, STRUCTURE, and related programs | These are genuine dartR strengths, but many are terminal text exports rather than reversible translations |
| Return values | Several writers return `NULL`; some return a generated table invisibly | Programmatic composition and validation are inconsistent across writers |

The coordinate, orientation and external-tool changes are documented in
the [dartR.base release
notes](https://cran.r-project.org/web/packages/dartR.base/news/news.html).
The released `gl2vcf()` and `gl2gds()` implementations are available in
the [VCF writer
source](https://github.com/cran/dartR.base/blob/1.3.0/R/gl2vcf.r) and
[SNPRelate writer
source](https://github.com/cran/dartR.base/blob/1.3.0/R/gl2gds.r).

### 8.1 VCF round-trip fidelity

The dosage object carries genotype calls, allele labels, and selected
locus annotations. The optional import matrices can also hold read
counts and likelihoods. `gl2vcf()` exports via PLINK and omits these
matrices, original FORMAT quality/depth fields, phase, and the full
source INFO and header.

For a round trip, compare genotype calls, alleles, coordinates, missing
values and annotations against the source records. A SeqArray GDS
imported directly from a VCF can retain fields needed for re-export. The
genomic [converter
comparison](https://thierrygosselin.github.io/genometranslator/articles/converter_comparison.html)
describes field-level checks and the current VCF/BCF and VCF Zarr
routes.

## 9 Provenance and reproducibility

| Provenance level | dartR | genometranslator + radr |
|----|----|----|
| Function history | Calls are appended to `@other$history` by many functions | Function calls and arguments are written and filter parameters are retained |
| Current metric flags | `@other$loc.metrics.flags` tracks whether several metrics are believed current | Statistics are derived from the active GDS state when needed |
| Removed markers | Recover by comparing identifiers before and after filtering or using available reports | Many filters record exclusion reasons and write a per-step blacklist |
| Retained markers | Present in the returned object | GDS whitelist with retained-marker tables from relevant filters |
| Removed/retained samples | Usually inferred from successive objects | Explicit sample audits for functions capable of sample removal |
| Reopening a project | `gl.save()` serializes file-backed genotypes as a self-contained, bit-packed copy. `gl.load(fbm = TRUE)` can make them file-backed again | `read_genome()` reopens the GDS and applies saved filters |
| Genotype evidence | Dosage and selected metrics, including optional VCF read count and likelihood matrices | VCF annotations, genotype evidence, and source metadata when retained at import |

[`radr::filter_lists()`](https://thierrygosselin.github.io/radr/reference/filter_lists.md)
applies sample and marker lists by identifier while preserving existing
exclusion reasons. `genometranslator::list_filters(history = TRUE)`
shows the saved filtering history. `reset_filters(filter.lists = TRUE)`
can restore samples and markers excluded by that filter.

## 10 Overall interpretation

dartRverse 1.3.0 combines a broad range of specialist exports with
blockwise genotype processing for many workflows. Its vcfR reader can
preserve selected read counts and likelihoods for analyses such as
contamination and KING screening. The C++ route serves workflows based
on diploid SNP calls, and the vcfR route serves workflows that need
those optional genotype fields. The ordinary DArT genotype CSV path
still gives calls and locus summaries.

The `genometranslator -> radr -> assigner` design is strongest when the
goal is to maintain a traceable chain from raw genotype evidence to
filtered markers and downstream assignment:

1.  ingest heterogeneous sources through one interface;
2.  retain technical evidence in a disk-backed GDS;
3.  recompute statistics from active samples and markers;
4.  separate detection from removal;
5.  audit every removal and retention decision; and
6.  export only representations that are biologically valid for the
    marker type.

## 11 Recommendations for the radr ecosystem

1.  Continue treating the DArT allele-count report as the preferred DArT
    SNP input and explain why it differs from the two-row binary
    genotype report.
2.  Record the import engine, options, retained annotations, and
    external tools for each route.
3.  Maintain an explicit matrix of which fields survive every
    conversion.
4.  Refuse or strongly warn about biologically invalid
    dominant-to-diploid conversions, particularly SilicoDArT to VCF,
    PLINK, or HWE workflows.
5.  Recalculate monomorphism and allele statistics whenever active
    individuals change.
6.  Keep assembly/genotyping responsibilities in `stackr`, normalization
    in `standart`, reference placement in `scaffoldr`, format
    translation in `genometranslator`, QC/discovery in `radr`, and
    assignment in `assigner`.
7.  Add round-trip tests that compare genotypes, alleles, coordinates,
    missing values, metadata, and depth—not merely whether an output
    file was created.

## 12 Audited source locations

The principal dartR files inspected for this report were:

- `dartR.base/R/gl.read.dart.r`
- `dartR.base/R/utils.read.dart.r`
- `dartR.base/R/utils.dart2genlight.r`
- `dartR.base/R/gl.read.vcf.r`
- `dartR.base/R/gl.read.PLINK.r`
- `dartR.base/R/gl.save.r`
- `dartR.base/R/gl2vcf.r`
- `dartR.base/R/gl2plink.r`
- `dartR.base/R/gl2gds.r`
- `dartR.base/R/gl.filter.callrate.r`
- `dartR.base/R/gl.filter.maf.r`
- `dartR.base/R/gl.filter.hwe.r`
- `dartR.base/R/gl.report.contamination.r`
- `dartR.base/R/gl.report.replicates.KING.r`
- `dartR.base/R/gl.report.pa.r`
- `dartR.popgen/R/gl.outflank.r`
- `dartR.popgen/R/gl.run.bayescan.r`
- `dartR.sexlinked/R/gl.report.sexlinked.r`
- `dartR.sexlinked/R/gl.filter.sexlinked.r`
- `dartR.sexlinked/R/gl.infer.sex.r`

The principal local comparison files were:

- `genometranslator/R/read_genome.R`
- `genometranslator/R/dart.R`
- `genometranslator/R/vcf.R`
- `genometranslator/R/plink.R`
- `genometranslator/R/gds.R`
- `radr/R/filter_genotyping.R`
- `radr/R/filter_individuals.R`
- `radr/R/filter_ma.R`
- `radr/R/filter_monomorphic.R`
- `radr/R/filter_common_markers.R`
- `radr/R/filter_hwe.R`
- `radr/R/filter_coverage.R`
- `radr/R/filter_lists.R`
- `radr/R/filter_mac_vcf.R`
- `radr/R/detect_private_alleles.R`
- `radr/R/detect_rare_alleles.R`
- `radr/R/detect_paralogs.R`
- `radr/R/sex_markers.R`

Because this is a source-snapshot audit, findings should be rechecked
when any of the compared implementations changes.

## 13 References

Andrews, K. R., Good, J. M., Miller, M. R., Luikart, G., & Hohenlohe, P.
A. (2016). Harnessing the power of RADseq for ecological and
evolutionary genomics. *Nature Reviews Genetics*, *17*, 81–92.
https://doi.org/10.1038/nrg.2015.28

Catchen, J., Hohenlohe, P. A., Bassham, S., Amores, A., & Cresko, W. A.
(2013). Stacks: An analysis tool set for population genomics. *Molecular
Ecology*, *22*(11), 3124–3140. https://doi.org/10.1111/mec.12354

Chang, C. C., Chow, C. C., Tellier, L. C. A. M., Vattikuti, S., Purcell,
S. M., & Lee, J. J. (2015). Second-generation PLINK: Rising to the
challenge of larger and richer datasets. *GigaScience*, *4*, 7.
https://doi.org/10.1186/s13742-015-0047-8

Danecek, P., Auton, A., Abecasis, G., Albers, C. A., Banks, E.,
DePristo, M. A., Handsaker, R. E., Lunter, G., Marth, G. T., Sherry, S.
T., McVean, G., & Durbin, R. (2011). The variant call format and
VCFtools. *Bioinformatics*, *27*(15), 2156–2158.
https://doi.org/10.1093/bioinformatics/btr330. Current format
specification: https://samtools.github.io/hts-specs/VCFv4.5.pdf

Graffelman, J., & Moreno, V. (2013). The mid p-value in exact tests for
Hardy–Weinberg equilibrium. *Statistical Applications in Genetics and
Molecular Biology*, *12*(4), 433–448.

Gruber, B., Unmack, P. J., Berry, O. F., & Georges, A. (2018). dartr: An
R package to facilitate analysis of SNP data generated from reduced
representation genome sequencing. *Molecular Ecology Resources*,
*18*(3), 691–699. https://doi.org/10.1111/1755-0998.12745

Goudet, J. (1995). FSTAT (version 1.2): A computer program to calculate
F-statistics. *Journal of Heredity*, *86*(6), 485–486.
https://doi.org/10.1093/oxfordjournals.jhered.a111627

Jombart, T., & Ahmed, I. (2011). adegenet 1.3-1: New tools for the
analysis of genome-wide SNP data. *Bioinformatics*, *27*(21), 3070–3071.
https://doi.org/10.1093/bioinformatics/btr521

Linck, E., & Battey, C. J. (2019). Minor allele frequency thresholds
strongly affect population structure inference with genomic data sets.
*Molecular Ecology Resources*, *19*(3), 639–647.

Purcell, S., Neale, B., Todd-Brown, K., Thomas, L., Ferreira, M. A. R.,
Bender, D., et al. (2007). PLINK: A tool set for whole-genome
association and population-based linkage analyses. *The American Journal
of Human Genetics*, *81*(3), 559–575.

Pritchard, J. K., Stephens, M., & Donnelly, P. (2000). Inference of
population structure using multilocus genotype data. *Genetics*,
*155*(2), 945–959.

Rousset, F. (2008). genepop’007: A complete re-implementation of the
Genepop software for Windows and Linux. *Molecular Ecology Resources*,
*8*(1), 103–106. https://doi.org/10.1111/j.1471-8286.2007.01931.x

Rochette, N. C., & Catchen, J. M. (2017). Deriving genotypes from
RAD-seq short-read data using Stacks. *Nature Protocols*, *12*,
2640–2659. https://doi.org/10.1038/nprot.2017.123

Rochette, N. C., Rivera-Colon, A. G., & Catchen, J. M. (2019). Stacks 2:
Analytical methods for paired-end sequencing improve RADseq-based
population genomics. *Molecular Ecology*, *28*(21), 4737–4754.
https://doi.org/10.1111/mec.15253

Robledo-Ruiz, D. A., Austin, L., Amos, J. N., Castrejon-Figueroa, J.,
Harley, D. K., Magrath, M. J. L., Sunnucks, P., & Pavlova, A. (2023).
Easy-to-use R functions to separate reduced-representation genomic
datasets into sex-linked and autosomal loci, and conduct sex assignment.
*Molecular Ecology Resources*.

Shafer, A. B. A., Peart, C. R., Tusso, S., Maayan, I., Brelsford, A.,
Wheat, C. W., & Wolf, J. B. W. (2017). Bioinformatic processing of
RAD-seq data dramatically impacts downstream population genetic
inference. *Methods in Ecology and Evolution*, *8*(8), 907–917.
https://doi.org/10.1111/2041-210X.12700

Waples, R. S. (2015). Testing for Hardy–Weinberg proportions: Have we
lost the plot? *Journal of Heredity*, *106*(1), 1–19.

Wigginton, J. E., Cutler, D. J., & Abecasis, G. R. (2005). A note on
exact tests of Hardy–Weinberg equilibrium. *The American Journal of
Human Genetics*, *76*(5), 887–893.

Wickham, H. (2014). Tidy data. *Journal of Statistical Software*,
*59*(10), 1–23. https://doi.org/10.18637/jss.v059.i10

Wickham, H., Averick, M., Bryan, J., Chang, W., McGowan, L. D.,
Francois, R., Grolemund, G., Hayes, A., Henry, L., Hester, J., Kuhn, M.,
Pedersen, T. L., Miller, E., Bache, S. M., Muller, K., Ooms, J.,
Robinson, D., Seidel, D. P., Spinu, V., Takahashi, K., Vaughan, D.,
Wilke, C., Woo, K., & Yutani, H. (2019). Welcome to the tidyverse.
*Journal of Open Source Software*, *4*(43), 1686.
https://doi.org/10.21105/joss.01686

Zheng, X., Gogarten, S. M., Lawrence, M., Stilp, A., Conomos, M. P.,
Weir, B. S., Laurie, C., & Levine, D. (2017). SeqArray—a
storage-efficient high-performance data format for WGS variant calls.
*Bioinformatics*, *33*(15), 2251–2257.
https://doi.org/10.1093/bioinformatics/btx145
