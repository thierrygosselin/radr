make_popgen_gds <- function(readonly = TRUE, records = list(
  rep("0/1", 12),
  c(rep("0/0", 6), rep("1/1", 6)),
  c(rep("0/0", 4), rep("0/1", 4), rep("1/1", 4))
)) {
  sample.id <- paste0("sample", seq_len(12))
  vcf <- tempfile(fileext = ".vcf")
  gds.file <- tempfile(fileext = ".gds")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##contig=<ID=1,length=1000>",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    paste(c(
      "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
      "INFO", "FORMAT", sample.id
    ), collapse = "\t"),
    vapply(seq_along(records), function(i) paste(c(
      "1", i * 100, paste0("marker", i), "A", "G", ".", "PASS", ".",
      "GT", records[[i]]
    ), collapse = "\t"), character(1))
  ), vcf)
  SeqArray::seqVCF2GDS(vcf, gds.file, verbose = FALSE)
  list(
    gds = SeqArray::seqOpen(gds.file, readonly = readonly),
    files = c(vcf, gds.file), sample.id = sample.id,
    metadata = data.frame(
      INDIVIDUALS = sample.id,
      STRATA = rep(c("A", "B"), each = 6)
    )
  )
}

test_that("MCMC is stratified, reproducible, and skips insufficient groups", {
  fixture <- make_popgen_gds()
  on.exit({
    SeqArray::seqClose(fixture$gds)
    unlink(fixture$files)
  }, add = TRUE)
  before <- SeqArray::seqGetFilter(fixture$gds)
  run <- function(...) detect_het_outliers(
    fixture$gds, fixture$metadata, nreps = 30, burn.in = 10,
    min.mcmc.samples = 4, min.mcmc.markers = 1,
    write.files = FALSE, verbose = FALSE, ...
  )
  result <- run()
  expect_setequal(result$posterior.summary$GROUP, c("A", "B"))
  expect_true(all(result$posterior.summary$N_SAMPLES == 6))
  expect_true(all(result$posterior.summary$STATUS == "FITTED"))
  expect_equal(nrow(result$mcmc.trace), 60)
  expect_false(any(vapply(result$mcmc.variant.id, function(x) 2L %in% x,
                          logical(1))))
  expect_equal(result$mcmc.trace, run()$mcmc.trace)
  expect_identical(SeqArray::seqGetFilter(fixture$gds), before)
  skipped <- detect_het_outliers(
    fixture$gds, fixture$metadata, nreps = 30, burn.in = 10,
    write.files = FALSE, verbose = FALSE
  )
  expect_true(all(skipped$posterior.summary$STATUS == "INSUFFICIENT_SAMPLES"))
  expect_equal(nrow(skipped$mcmc.trace), 0)
  expect_null(skipped$trace.plot)
})

test_that("modern population diagnostics are GDS-native and restore filters", {
  skip_if_not_installed("SeqArray")
  fixture <- make_popgen_gds()
  on.exit({
    try(SeqArray::seqClose(fixture$gds), silent = TRUE)
    unlink(fixture$files)
  }, add = TRUE)
  SeqArray::seqSetFilter(fixture$gds, variant.id = 1:2, verbose = FALSE)
  before <- SeqArray::seqGetFilter(fixture$gds)

  biallelic <- detect_biallelic_problems(
    fixture$gds, write.files = FALSE, verbose = FALSE
  )
  private <- detect_private_alleles(
    fixture$gds, fixture$metadata, write.files = FALSE, verbose = FALSE
  )
  diversity <- pi(
    fixture$gds, fixture$metadata, write.files = FALSE, verbose = FALSE
  )
  fh <- ibdg_fh(
    fixture$gds, fixture$metadata, write.files = FALSE, verbose = FALSE
  )
  het <- detect_het_outliers(
    fixture$gds, fixture$metadata, estimate.miscall = FALSE,
    write.files = FALSE, verbose = FALSE
  )
  after <- SeqArray::seqGetFilter(fixture$gds)

  expect_equal(nrow(biallelic$statistics), 2)
  expect_true(all(biallelic$statistics$RECORD_TYPE == "BIALLELIC"))
  expect_true(nrow(private$private.alleles) > 0)
  expect_true(all(c("A", "B", "OVERALL") %in%
                    diversity$population.statistics$GROUP))
  expect_equal(nrow(fh$individual.statistics), 12)
  expect_equal(nrow(het$statistics), 6)
  expect_true(all(vapply(
    list(biallelic, private, diversity, fh, het),
    function(x) isTRUE(x$active.selection.restored), logical(1)
  )))
  expect_identical(before$sample.sel, after$sample.sel)
  expect_identical(before$variant.sel, after$variant.sel)
})

test_that("private alleles need called genotypes in every comparator stratum", {
  ref.in.a <- c("0/1", "1/1", "1/1", "1/1")
  alt.in.a <- c("0/1", "0/0", "0/0", "0/0")
  c.uncalled <- c("./.", "./.", "./.", "0/1")
  fixture <- make_popgen_gds(records = list(
    rep("0/1", 12L),
    c(ref.in.a, rep("1/1", 8L)),
    c(alt.in.a, rep("0/0", 4L), c("0/0", "0/0", "./.", "0/0")),
    c(ref.in.a, rep("1/1", 4L), c.uncalled),
    c(alt.in.a, rep("0/0", 4L), c.uncalled)
  ))
  on.exit({
    SeqArray::seqClose(fixture$gds)
    unlink(fixture$files)
  }, add = TRUE)
  fixture$metadata$STRATA <- rep(c("A", "B", "C"), each = 4L)
  SeqArray::seqSetFilter(
    fixture$gds, sample.id = fixture$sample.id[-c(4L, 8L, 12L)],
    variant.id = 2:5, verbose = FALSE
  )
  before <- SeqArray::seqGetFilter(fixture$gds)
  run <- function(...) detect_private_alleles(
    fixture$gds, fixture$metadata, write.files = FALSE, verbose = FALSE, ...
  )

  result <- run()
  stats <- result$marker.statistics
  missing.comparators <- stats[stats$GROUP == "C" & stats$VARIANT_ID %in% 4:5, ]
  expect_equal(missing.comparators$NUMBER_CALLED, c(0, 0))
  expect_equal(missing.comparators$CALL_RATE, c(0, 0))

  observed <- result$private.alleles
  expect_identical(paste(observed$VARIANT_ID, observed$ALLELE), c("2 REF", "3 ALT"))
  expect_equal(observed$ALLELE_COUNT, c(1, 1))
  expect_identical(observed$GROUP, c("A", "A"))
  expect_identical(run(min.call.rate = 0)$private.alleles, observed)
  expect_identical(run(min.call.rate = 2 / 3)$private.alleles, observed)
  expect_equal(run(min.call.rate = 2 / 3 + 1e-7)$private.alleles$VARIANT_ID, 2L)
  expect_true(result$active.selection.restored)
  expect_identical(SeqArray::seqGetFilter(fixture$gds), before)
})

test_that("private allele detection rejects haploid genotypes", {
  fixture <- make_popgen_gds(records = list(c(rep("0", 6L), rep("1", 6L))))
  on.exit({
    SeqArray::seqClose(fixture$gds)
    unlink(fixture$files)
  }, add = TRUE)
  expect_error(detect_private_alleles(
    fixture$gds, fixture$metadata, write.files = FALSE, verbose = FALSE
  ), "[Dd]iploid")
})

test_that("private allele detection honours saved sample and marker blacklists", {
  fixture <- make_popgen_gds(readonly = FALSE, records = list(
    c(rep("0/0", 11L), "0/1"),
    c(rep("0/0", 6L), rep("1/1", 6L)),
    c("0/1", rep("1/1", 11L))
  ))
  gds <- fixture$gds
  on.exit({
    if (!is.null(gds)) SeqArray::seqClose(gds)
    unlink(fixture$files)
  }, add = TRUE)
  genometranslator::update_genome_gds(
    gds, node.name = "individuals.meta",
    value = transform(fixture$metadata, FILTERS = c(
      rep("whitelist", 11L), "filter.individuals.blacklist"
    ))
  )
  genometranslator::update_genome_gds(
    gds, node.name = "markers.meta",
    value = data.frame(
      VARIANT_ID = 1:3, CHROM = "1", POS = 100L * (1:3),
      FILTERS = c("whitelist", "filter.genomic.range", "whitelist")
    )
  )
  SeqArray::seqClose(gds)
  gds <- NULL
  run <- function(metadata) detect_private_alleles(
    fixture$files[[2L]], metadata, write.files = FALSE, verbose = FALSE
  )

  expect_error(run(fixture$metadata[-10L, ]), "sample10|[Mm]etadata")
  result <- run(fixture$metadata)
  expect_setequal(result$marker.statistics$VARIANT_ID, c(1L, 3L))
  expect_equal(
    unique(result$marker.statistics$N_SAMPLES[result$marker.statistics$GROUP == "B"]),
    5L
  )
  expect_equal(result$private.alleles$VARIANT_ID, 3L)
  expect_identical(result$private.alleles$ALLELE, "REF")
})

test_that("FH uses count-scale observed and expected homozygotes", {
  fixture <- make_popgen_gds()
  on.exit({
    try(SeqArray::seqClose(fixture$gds), silent = TRUE)
    unlink(fixture$files)
  }, add = TRUE)
  result <- ibdg_fh(
    fixture$gds, fixture$metadata, write.files = FALSE, verbose = FALSE
  )$individual.statistics
  expect_true(all(result$OBSERVED_HOMOZYGOTES <= result$NUMBER_CALLED))
  expect_true(all(result$EXPECTED_HOMOZYGOTES_STRATUM <=
                    result$NUMBER_CALLED + 1e-8))
  expect_true(all(is.finite(result$FH_STRATUM)))
})

test_that("modern filters update the GDS audit metadata", {
  skip_if_not_installed("SeqArray")
  cases <- list(
    fis = function(gds, metadata, path) filter_fis(
      gds, metadata, fis.min.threshold = -0.2, fis.max.threshold = 0.2,
      min.call.rate = 0, verbose = FALSE, path.folder = path
    ),
    het = function(gds, metadata, path) filter_het(
      gds, metadata, marker.range = c(0, 0.8),
      min.marker.call.rate = 0, verbose = FALSE, path.folder = path
    ),
    hwe = function(gds, metadata, path) filter_hwe(
      gds, metadata, p.threshold = 0.1, adjustment = "none",
      min.samples = 2, min.call.rate = 0, verbose = FALSE,
      path.folder = path
    )
  )
  for (name in names(cases)) {
    fixture <- make_popgen_gds(readonly = FALSE)
    path <- tempfile(paste0(name, "-"))
    dir.create(path)
    suppressWarnings(cases[[name]](fixture$gds, fixture$metadata, path))
    marker <- genometranslator::extract_markers_metadata(
      fixture$gds, whitelist = FALSE
    )
    expect_true(any(marker$FILTERS == paste0("filter.", name)), info = name)
    expect_true(any(grepl("filter", list.files(path, recursive = TRUE))),
                info = name)
    SeqArray::seqClose(fixture$gds)
    unlink(c(fixture$files, path), recursive = TRUE)
  }
})

test_that("private haplotypes require and use phased multi-variant loci", {
  skip_if_not_installed("SeqArray")
  sample.id <- paste0("sample", 1:4)
  vcf <- tempfile(fileext = ".vcf")
  gds.file <- tempfile(fileext = ".gds")
  writeLines(c(
    "##fileformat=VCFv4.2", "##contig=<ID=1,length=1000>",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    paste(c(
      "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
      "INFO", "FORMAT", sample.id
    ), collapse = "\t"),
    paste(c(
      "1", "100", "marker1", "A", "G", ".", "PASS", ".", "GT",
      "0|0", "0|0", "1|1", "1|1"
    ), collapse = "\t"),
    paste(c(
      "1", "110", "marker2", "C", "T", ".", "PASS", ".", "GT",
      "0|0", "0|0", "1|1", "1|1"
    ), collapse = "\t")
  ), vcf)
  SeqArray::seqVCF2GDS(vcf, gds.file, verbose = FALSE)
  gds <- SeqArray::seqOpen(gds.file, readonly = FALSE)
  on.exit({
    try(SeqArray::seqClose(gds), silent = TRUE)
    unlink(c(vcf, gds.file))
  }, add = TRUE)
  marker <- genometranslator::extract_markers_metadata(
    gds, whitelist = FALSE
  )
  marker$LOCUS <- "locus1"
  invisible(genometranslator::update_genome_gds(
    gds = gds, node.name = "markers.meta", value = marker, sync = TRUE
  ))
  metadata <- data.frame(
    INDIVIDUALS = sample.id, STRATA = c("A", "A", "B", "B")
  )
  result <- private_haplotypes(
    gds, metadata, write.files = FALSE, verbose = FALSE
  )
  expect_equal(nrow(result$private.haplotypes), 2)
  expect_setequal(result$private.haplotypes$HAPLOTYPE, c("A|C", "G|T"))
  expect_true(result$active.selection.restored)
})

test_that("short-distance LD keeps one complete marker record per locus", {
  fixture <- make_popgen_gds(readonly = FALSE)
  on.exit({
    try(SeqArray::seqClose(fixture$gds), silent = TRUE)
    unlink(fixture$files)
  }, add = TRUE)
  marker <- genometranslator::extract_markers_metadata(
    fixture$gds, whitelist = FALSE
  )
  marker$LOCUS[1:2] <- "shared_locus"
  invisible(genometranslator::update_genome_gds(
    gds = fixture$gds, node.name = "markers.meta",
    value = marker, sync = TRUE
  ))
  path <- tempfile("ld-")
  dir.create(path)
  suppressWarnings(suppressMessages(filter_ld(
    fixture$gds, interactive.filter = FALSE,
    filter.short.ld = "first", filter.long.ld = NULL,
    verbose = FALSE, path.folder = path
  )))
  result <- genometranslator::extract_markers_metadata(
    fixture$gds, whitelist = FALSE
  )
  expect_equal(sum(result$FILTERS == "filter.short.ld"), 1)
  expect_equal(result$FILTERS[result$VARIANT_ID == 1], "whitelist")
})

test_that("filters open GDS filepaths with write access", {
  fixture <- make_popgen_gds()
  SeqArray::seqClose(fixture$gds)
  path <- tempfile("fis-path-")
  dir.create(path)
  result <- suppressWarnings(filter_fis(
    fixture$files[[2L]], fixture$metadata,
    fis.min.threshold = -0.2, fis.max.threshold = 0.2,
    min.call.rate = 0, verbose = FALSE, path.folder = path
  ))
  expect_s4_class(result, "SeqVarGDSClass")
  expect_true(any(
    genometranslator::extract_markers_metadata(
      result, whitelist = FALSE
    )$FILTERS == "filter.fis"
  ))
  SeqArray::seqClose(result)
  unlink(c(fixture$files, path), recursive = TRUE)
})
