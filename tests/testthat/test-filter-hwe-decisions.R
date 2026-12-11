run_hwe_decision_fixture <- function(
    folder, p.threshold, strata.threshold, adjustment = "none",
    interactive.filter = FALSE
) {
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  sample.ids <- paste0("sample", seq_len(24L))
  metadata <- data.frame(
    INDIVIDUALS = sample.ids,
    STRATA = rep(c("A", "B"), each = 12L)
  )
  heterozygous <- rep("0/1", 12L)
  fixed <- rep("0/0", 12L)
  balanced <- rep(c("0/0", "0/1", "1/1"), c(3L, 6L, 3L))
  records <- list(
    c(heterozygous, heterozygous),
    c(heterozygous, fixed),
    c(heterozygous, balanced),
    c(fixed, rep("1/1", 12L)),
    rep("./.", 24L),
    c(rep("0/0", 11L), "0/1", fixed)
  )
  vcf <- file.path(folder, "fixture.vcf")
  gds.path <- file.path(folder, "fixture.gds")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##contig=<ID=1,length=1000>",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
            "FORMAT", sample.ids), collapse = "\t"),
    vapply(seq_along(records), function(i) paste(c(
      "1", i * 100L, paste0("marker", i), "A", "G", ".", "PASS", ".",
      "GT", records[[i]]
    ), collapse = "\t"), character(1))
  ), vcf)
  SeqArray::seqVCF2GDS(vcf, gds.path, verbose = FALSE)
  gds <- SeqArray::seqOpen(gds.path, readonly = FALSE)
  on.exit(SeqArray::seqClose(gds), add = TRUE, after = FALSE)
  genometranslator::update_genome_gds(
    gds, node.name = "individuals.meta",
    value = dplyr::mutate(metadata, FILTERS = "whitelist"), sync = FALSE
  )

  filter_hwe(
    gds, strata = metadata, p.threshold = p.threshold,
    strata.threshold = strata.threshold, adjustment = adjustment,
    min.call.rate = 0, chunk.size = 2L, interactive.filter = interactive.filter,
    verbose = FALSE, path.folder = folder
  )
  evidence.path <- list.files(
    folder, pattern = "^hwe_filter_evidence[.]tsv$",
    recursive = TRUE, full.names = TRUE
  )
  output <- dirname(evidence.path)
  read_output <- function(name) {
    readr::read_tsv(file.path(output, name), show_col_types = FALSE)
  }
  manifest <- read_output("filter_audit_manifest.tsv")
  list(
    tests = read_output("hwe_stratum_tests.tsv"),
    evidence = read_output("hwe_filter_evidence.tsv"),
    sensitivity = read_output("hwe_sensitivity.tsv"),
    manifest = manifest,
    audit.removed = read_output(manifest$MARKERS_REMOVED_FILE),
    audit.kept = read_output(manifest$MARKERS_KEPT_FILE),
    active.variant.ids = SeqArray::seqGetData(gds, "variant.id"),
    metadata = genometranslator::extract_markers_metadata(gds, whitelist = FALSE)
  )
}

test_that("HWE counts departures and leaves untestable markers active", {
  cutoff <- HardyWeinberg::HWExactStats(
    matrix(c(0L, 12L, 0L), nrow = 1L), plinkcode = TRUE, midp = TRUE
  )
  thresholds <- c(1, 2, 0.75)
  expected <- list(1:3, 1L, 1:2)
  for (i in seq_along(thresholds)) {
    result <- run_hwe_decision_fixture(
      tempfile("hwe-decisions-"), cutoff, thresholds[i]
    )
    removed <- expected[[i]]
    kept <- setdiff(seq_len(6L), removed)
    expect_equal(result$evidence$VARIANT_ID, seq_len(6L))
    expect_equal(result$evidence$N_ELIGIBLE_STRATA, c(2, 1, 2, 0, 0, 1))
    expect_equal(result$evidence$N_DEPARTING_STRATA, c(2, 1, 1, 0, 0, 0))
    expect_equal(result$evidence$PROPORTION_DEPARTING, c(1, 1, 0.5, NA, NA, 0))
    expect_false(anyNA(result$tests$ELIGIBLE))
    expect_false(anyNA(result$tests$DEPARTURE))
    expect_true(all(is.na(result$tests$MID_P_VALUE[!result$tests$ELIGIBLE])))
    expect_true(all(is.na(result$evidence$MIN_P_VALUE[4:5])))
    expect_equal(result$evidence$REMOVE, seq_len(6L) %in% removed)
    expect_equal(result$active.variant.ids, kept)
    expect_equal(result$metadata$VARIANT_ID[result$metadata$FILTERS == "filter.hwe"],
                 removed)
    expect_equal(result$manifest$MARKERS_REMOVED, length(removed))
    expect_equal(result$audit.removed$VARIANT_ID, removed)
    expect_equal(result$audit.kept$VARIANT_ID, kept)
    expect_false(anyNA(result$sensitivity$N_MARKERS))
  }
})

test_that("interactive HWE preserves the preview and applies both chosen cutoffs", {
  if (utils::packageVersion("testthat") < "3.1.7") {
    skip("This regression requires local_mocked_bindings.")
  }
  folder <- tempfile("hwe-interactive-")
  testthat::local_mocked_bindings(
    .hwe_read_cutoff = function(label, current) {
      if (identical(label, "BH-adjusted mid-p cutoff")) {
        preview.path <- list.files(
          folder, pattern = "^hwe_filter_evidence[.]tsv$",
          recursive = TRUE, full.names = TRUE
        )
        preview <- readr::read_tsv(preview.path, show_col_types = FALSE)
        expect_false(any(preview$REMOVE))
        preview.tests <- readr::read_tsv(
          file.path(dirname(preview.path), "hwe_stratum_tests.tsv"),
          show_col_types = FALSE
        )
        expect_false(any(preview.tests$DEPARTURE))
        return(0.005)
      }
      expect_identical(label, "Strata threshold")
      2L
    },
    .package = "radr"
  )
  result <- run_hwe_decision_fixture(
    folder, p.threshold = 1e-4, strata.threshold = 1L,
    adjustment = "BH", interactive.filter = TRUE
  )
  for (group in split(result$tests, result$tests$GROUP)) {
    eligible <- group[group$ELIGIBLE, ]
    expected <- stats::p.adjust(eligible$MID_P_VALUE, method = "BH")
    expect_equal(eligible$ADJUSTED_P_VALUE, expected)
  }
  expect_equal(sum(result$tests$DEPARTURE), 4L)
  expect_equal(result$evidence$N_DEPARTING_STRATA, c(2, 1, 1, 0, 0, 0))
  expect_equal(result$evidence$VARIANT_ID[result$evidence$REMOVE], 1L)
  expect_equal(result$active.variant.ids, 2:6)
  expect_equal(result$manifest$VALUE, "0.005 / 2 / BH")
  expect_equal(result$manifest$MARKERS_REMOVED, 1L)
  expect_equal(result$audit.removed$VARIANT_ID, 1L)
})
