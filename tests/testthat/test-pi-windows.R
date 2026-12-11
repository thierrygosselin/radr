make_pi_window_gds <- function(invariant = TRUE) {
  sample.id <- c("a1", "a2", "b1", "b2", "excluded")
  records <- c(
    "chr14\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/0\t1/1\t1/1\t0/0",
    "chr14\t2\t.\tA\tG\t.\tPASS\t.\tGT\t1/1\t1/1\t1/1\t1/1\t0/0",
    "chr14\t5\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t./.\t0/0\t0/0\t0/0",
    "chr14\t6\t.\tA\t.\t.\tPASS\t.\tGT\t0/0\t0/0\t0/0\t0/0\t0/0",
    "chr14\t10\t.\tA\t.\t.\tPASS\t.\tGT\t0/0\t./.\t0/0\t0/0\t0/0",
    "chr14\t11\t.\tA\t.\t.\tPASS\t.\tGT\t./.\t./.\t./.\t./.\t0/0",
    "chr14\t21\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/0\t1/1\t1/1\t0/0",
    "chr14\t22\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/1\t0/1\t0/1\t0/0",
    "chr15\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/1\t1/1\t1/1\t0/0"
  )
  if (!invariant) records <- records[-(4:6)]

  vcf <- tempfile(fileext = ".vcf")
  gds.path <- tempfile(fileext = ".gds")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##contig=<ID=chr14,length=22>",
    "##contig=<ID=chr15,length=3>",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    paste(c(
      "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
      sample.id
    ), collapse = "\t"),
    records
  ), vcf)
  SeqArray::seqVCF2GDS(vcf, gds.path, ignore.chr.prefix = "", verbose = FALSE)

  list(
    gds = SeqArray::seqOpen(gds.path),
    files = c(vcf, gds.path),
    sample.id = sample.id,
    metadata = data.frame(
      INDIVIDUALS = rev(sample.id), STRATA = c("excluded", "B", "B", "A", "A")
    )
  )
}

test_that("all-sites diversity uses observed chromosome pairs across scales", {
  fixture <- make_pi_window_gds()
  on.exit({
    SeqArray::seqClose(fixture$gds)
    unlink(fixture$files)
  }, add = TRUE)
  SeqArray::seqSetFilter(
    fixture$gds, sample.id = fixture$sample.id[1:4], variant.id = c(1:7, 9),
    verbose = FALSE
  )
  before <- SeqArray::seqGetFilter(fixture$gds)

  result <- pi(
    fixture$gds, strata = fixture$metadata, all.sites = TRUE,
    linkage.group = TRUE, window.size = 5L, chunk.size = 2L,
    write.files = FALSE, verbose = FALSE
  )
  expect_identical(SeqArray::seqGetFilter(fixture$gds), before)
  expect_true(result$active.selection.restored)

  genome <- result$population.statistics
  expect_setequal(genome$GROUP, c("A", "B", "OVERALL"))
  a <- genome[genome$GROUP == "A", ]
  b <- genome[genome$GROUP == "B", ]
  expect_equal(a$SCALE, "per_base")
  expect_equal(a$N_CALLABLE_BASES, 7)
  expect_equal(a$COUNT_DIFFERENCES, 5)
  expect_equal(a$COUNT_COMPARISONS, 32)
  expect_equal(a$PI, 5 / 32)
  expect_equal(b$COUNT_COMPARISONS, 42)
  expect_equal(b$PI, 0)

  linkage <- result$linkage.group.statistics
  a <- linkage[linkage$GROUP == "A", ]
  a <- a[match(c("chr14", "chr15"), a$CHROM), ]
  expect_equal(a$N_CALLABLE_BASES, c(6, 1))
  expect_equal(a$COUNT_DIFFERENCES, c(1, 4))
  expect_equal(a$COUNT_COMPARISONS, c(26, 6))
  expect_equal(a$PI, c(1 / 26, 4 / 6))

  windows <- result$window.statistics
  a <- windows[windows$GROUP == "A" & windows$CHROM == "chr14", ]
  a <- a[match(c(1, 6, 11, 16, 21), a$WINDOW_START), ]
  expect_equal(a$WINDOW_START, c(1, 6, 11, 16, 21))
  expect_equal(a$WINDOW_END, c(5, 10, 15, 20, 22))
  expect_equal(a$N_CALLABLE_BASES, c(3, 2, 0, 0, 1))
  expect_equal(a$COUNT_DIFFERENCES, c(1, 0, 0, 0, 0))
  expect_equal(a$COUNT_COMPARISONS, c(13, 7, 0, 0, 6))
  expect_equal(a$PI[c(1, 2, 5)], c(1 / 13, 0, 0))
  expect_true(all(is.na(a$PI[c(3, 4)])))
  a.chr15 <- windows[windows$GROUP == "A" & windows$CHROM == "chr15", ]
  expect_equal(a.chr15$WINDOW_START, 1)
  expect_equal(a.chr15$WINDOW_END, 3)
})

test_that("SNP-only data retain per-variant diversity and cannot assert all sites", {
  fixture <- make_pi_window_gds(invariant = FALSE)
  on.exit({
    SeqArray::seqClose(fixture$gds)
    unlink(fixture$files)
  }, add = TRUE)
  SeqArray::seqSetFilter(
    fixture$gds, sample.id = fixture$sample.id[1:4],
    verbose = FALSE
  )
  before <- SeqArray::seqGetFilter(fixture$gds)

  expect_error(pi(
    fixture$gds, strata = fixture$metadata, all.sites = TRUE,
    write.files = FALSE, verbose = FALSE
  ), "(?i)all.?sites|invariant|snp.only")
  expect_identical(SeqArray::seqGetFilter(fixture$gds), before)

  legacy <- pi(
    fixture$gds, strata = fixture$metadata, write.files = FALSE, verbose = FALSE
  )
  with.windows <- pi(
    fixture$gds, strata = fixture$metadata, linkage.group = TRUE,
    window.size = 5L, write.files = FALSE, verbose = FALSE
  )
  expect_equal(legacy$population.statistics, with.windows$population.statistics)
  genome <- legacy$population.statistics
  a <- genome[genome$GROUP == "A", ]
  expect_equal(a$SCALE, "per_variant")
  expect_equal(a$PI, (1 + 2 / 3 + 2 / 3) / 6, tolerance = 1e-6)
  a.first <- with.windows$window.statistics
  a.first <- a.first[
    a.first$GROUP == "A" & a.first$CHROM == "chr14" & a.first$WINDOW_START == 1,
  ]
  expect_equal(a.first$PI, 1 / 3, tolerance = 1e-6)
})
