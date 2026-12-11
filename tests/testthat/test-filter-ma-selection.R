.ma_selection_fixture <- function(output) {
  samples <- c("001", "002", "003", "005", "006")
  gt.ad <- rbind(
    c("0/1:8,2", "0/0:8,0", "0/0:8,0", "1/1:0,10", "1/1:0,10"),
    c("0/1:8,2", "0/0:8,0", "0/0:8,0", "1/1:0,10", "1/1:0,10"),
    c("0/1:5,5", "0/1:5,5", "0/0:8,0", "0/0:8,0", "0/0:8,0"),
    c("0/1:9,1", "0/1:9,1", "0/0:8,0", "1/1:0,10", "1/1:0,10"),
    c("0/1:8,2", "0/0:8,0", "0/0:8,0", "1/1:0,10", "1/1:0,10")
  )
  vcf <- file.path(output, "ma.vcf")
  gds.path <- file.path(output, "ma.gds")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##contig=<ID=1,length=1000>",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depth">',
    paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
            "FORMAT", samples), collapse = "\t"),
    vapply(seq_len(nrow(gt.ad)), function(i) {
      paste(c("1", 100L * i, paste0("m", i), "A", "G", ".", "PASS", ".",
              "GT:AD", gt.ad[i, ]), collapse = "\t")
    }, character(1))
  ), vcf)
  SeqArray::seqVCF2GDS(vcf, gds.path, verbose = FALSE)
  gds <- SeqArray::seqOpen(gds.path, readonly = FALSE)
  invisible(genometranslator::genome_gds_skeleton(gds))
  genometranslator::update_genome_gds(gds, node.name = "data.source", value = "vcf")
  genometranslator::update_genome_gds(
    gds, node.name = "individuals.meta",
    value = data.frame(
      INDIVIDUALS = samples, STRATA = "A",
      FILTERS = c(rep("whitelist", 4L), "filter.individuals.blacklist")
    )
  )

  ids <- c(5L, 3L, 1L, 4L, 2L)
  genometranslator::update_genome_gds(
    gds, node.name = "markers.meta",
    value = data.frame(
      VARIANT_ID = ids, MARKERS = paste0("m", ids), CHROM = "1",
      LOCUS = paste0("m", ids), POS = 100L * ids,
      FILTERS = ifelse(ids == 5L, "filter.genomic.range", "whitelist")
    )
  )
  gds
}

test_that("count filtering associates the active GDS markers with the correct IDs", {
  output <- tempfile("filter-ma-")
  dir.create(output)
  previous <- setwd(output)
  on.exit({
    setwd(previous)
    unlink(output, recursive = TRUE)
  }, add = TRUE)
  gds <- .ma_selection_fixture(output)
  on.exit(SeqArray::seqClose(gds), add = TRUE, after = FALSE)

  SeqArray::seqSetFilter(
    gds, sample.id = c("001", "002", "003", "006"),
    variant.id = c(2L, 5L), verbose = FALSE
  )
  expect_message(
    filtered <- filter_ma(
      gds, interactive.filter = FALSE, ma.stats = "mac", filter.ma = 2,
      calibrate.alleles = "count", parallel.core = 1L, verbose = FALSE
    ),
    NA
  )
  expect_identical(SeqArray::seqGetData(filtered, "sample.id"), c("001", "002", "003"))
  expect_identical(SeqArray::seqGetData(filtered, "variant.id"), integer())
  metadata <- genometranslator::extract_markers_metadata(gds)
  expect_identical(metadata$VARIANT_ID, c(5L, 3L, 1L, 4L, 2L))
  expect_identical(metadata$FILTERS, c("filter.genomic.range", rep("whitelist", 3), "filter.ma"))

  folder <- list.dirs(".", full.names = TRUE, recursive = FALSE)
  expect_length(folder, 1L)
  stats <- readr::read_tsv(file.path(folder, "ma.global.tsv"), show_col_types = FALSE)
  expect_equal(stats$VARIANT_ID, 2)
  expect_equal(stats$MAC_GLOBAL_CORR, 1)
  expect_equal(stats$MAF_GLOBAL_COUNT_CORR, 1 / 6)
  helper <- readr::read_tsv(file.path(folder, "mac.helper.table.tsv"), show_col_types = FALSE)
  expect_equal(helper$MAF[1], 0.1667)
  audit <- readr::read_tsv(file.path(folder, "filter_audit_manifest.tsv"), show_col_types = FALSE)
  expect_equal(audit$INDIVIDUALS_BEFORE, 3)
  expect_equal(audit$INDIVIDUALS_KEPT, 3)
  expect_equal(audit$MARKERS_BEFORE, 1)
  expect_equal(audit$MARKERS_REMOVED, 1)
  expect_equal(audit$MARKERS_KEPT, 0)
  removed <- readr::read_tsv(file.path(folder, audit$MARKERS_REMOVED_FILE), show_col_types = FALSE)
  expect_equal(removed$VARIANT_ID, 2)
})

test_that("depth-calibrated MAF uses only selected samples and variants", {
  output <- tempfile("filter-ma-")
  dir.create(output)
  previous <- setwd(output)
  on.exit({
    setwd(previous)
    unlink(output, recursive = TRUE)
  }, add = TRUE)
  gds <- .ma_selection_fixture(output)
  on.exit(SeqArray::seqClose(gds), add = TRUE, after = FALSE)

  SeqArray::seqSetFilter(
    gds, sample.id = c("001", "002", "003"),
    variant.id = c(3L, 4L), verbose = FALSE
  )
  filtered <- filter_ma(
    gds, interactive.filter = FALSE, ma.stats = "maf", filter.ma = 0.1,
    calibrate.alleles = "depth", parallel.core = 1L, verbose = FALSE
  )
  expect_identical(SeqArray::seqGetData(filtered, "sample.id"), c("001", "002", "003"))
  expect_identical(SeqArray::seqGetData(filtered, "variant.id"), 3L)
  folder <- list.dirs(".", full.names = TRUE, recursive = FALSE)
  stats <- readr::read_tsv(file.path(folder, "ma.global.tsv"), show_col_types = FALSE)
  expect_equal(stats$VARIANT_ID, c(3, 4))
  expect_equal(stats$MAC_GLOBAL_CORR, c(2, 2))
  expect_equal(stats$MAF_GLOBAL_DEPTH_CORR, c(10 / 28, 2 / 28))
  kept <- list.files(folder, pattern = "^whitelist\\.markers\\.ma_.*\\.tsv$", full.names = TRUE)
  expect_equal(readr::read_tsv(kept, show_col_types = FALSE)$VARIANT_ID, 3)
})
