write_mac_fixture <- function(path) {
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##contig=<ID=1,length=1000>",
    '##INFO=<Number=A,ID=AC,Type=Integer,Description="ALT counts">',
    '##INFO=<Description="Called alleles, counted across samples",ID=AN,Number=1,Type=Integer>',
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Site depth">',
    '##FORMAT=<Number=1,Type=String,ID=GT,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Sample depth">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts2\ts4\ts1\ts3",
    "1\t10\tboundary_alt\tA\tG\t.\tPASS\tAC=1;AN=8;DP=30\tGT\t0/0\t0/0\t0/0\t1|1",
    "1\t11\tboundary_ref\tA\tG\t.\tPASS\t.\tGT\t1/1\t1/1\t1/1\t0|0",
    "1\t20\tref_singleton\tA\tG\t.\tPASS\tAC=7;AN=8\tGT\t1/1\t1/1\t1/1\t0/1",
    "1\t20\talt_singleton\tA\tT\t.\tPASS\tAC=2;AN=8\tGT\t0/0\t0/0\t0/0\t0/1",
    "1\t30\tno_gt\tA\tG\t.\tPASS\tAC=4;AN=8\tDP\t6\t6\t6\t6",
    "1\t40\tuncalled\tA\tG\t.\tPASS\tAC=4;AN=8\tGT\t./.\t./.\t./.\t./.",
    "1\t50\tmulti_below\tA\tG,T\t.\tPASS\t.\tGT\t0/0\t1/1\t1/1\t1/2",
    "1\t60\tmulti_pass\tA\tG,T\t.\tPASS\t.\tGT\t0/0\t1/1\t1/1\t2/2",
    "1\t70\tunused_alt\tA\tG,T\t.\tPASS\t.\tGT\t0/0\t0/1\t0/1\t1/1",
    "1\t80\tpartial\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/.\t./1\t1",
    "1\t90\ttriploid\tA\tG\t.\tPASS\t.\tGT\t0/0/1\t0/0/1\t0/0/1\t0/0/1",
    "1\t100\treference_only\tA\t.\t.\tPASS\t.\tGT\t0/0\t0/0\t0/0\t0/0",
    "1\t110\tunused_ref\tA\tG,T\t.\tPASS\t.\tGT\t1/1\t1/1\t2/2\t2/2"
  ), path)
}

test_that("MAC filters both allele orientations using called genotype copies", {
  exe <- Sys.which("bcftools")
  skip_if(!nzchar(exe), "bcftools is unavailable")
  work <- tempfile("filter-mac-vcf-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE))
  input <- file.path(work, "input.vcf")
  write_mac_fixture(input)
  original <- readLines(input)
  original.path <- normalizePath(input, winslash = "/")
  dir.create(file.path(work, "separate output"))
  result <- filter_mac_vcf(
    input,
    mac.threshold = 2L,
    out.vcf = file.path(work, "separate output", "kept.vcf"),
    blacklist.file = "rejected.tsv",
    bcftools.path = exe,
    verbose = FALSE
  )

  expect_identical(result$mac.vcf, file.path(dirname(original.path), "separate output", "kept.vcf.gz"))
  expect_true(file.exists(paste0(result$mac.vcf, ".tbi")))
  expect_true(file.exists(result$log))
  kept <- genometranslator::bcftools_exec(
    exe, c("query", "-f", "%ID\\t%INFO/AC\\t%INFO/AN\\n", result$mac.vcf), verbose = FALSE
  )$stdout
  expect_identical(strsplit(kept, "\n", fixed = TRUE)[[1L]], c(
    "boundary_alt\t2\t8", "boundary_ref\t6\t8", "multi_pass\t4,2\t8",
    "partial\t2\t5", "triploid\t4\t12"
  ))
  samples <- genometranslator::bcftools_exec(
    exe, c("query", "-l", result$mac.vcf), verbose = FALSE
  )$stdout
  expect_identical(samples, "s2\ns4\ns1\ns3\n")
  expect_identical(readLines(result$blacklist), c(
    "1\t20\tref_singleton", "1\t20\talt_singleton", "1\t30\tno_gt", "1\t40\tuncalled",
    "1\t50\tmulti_below", "1\t70\tunused_alt", "1\t100\treference_only", "1\t110\tunused_ref"
  ))
  expect_identical(readLines(result$blacklist.audit), c(
    "CHROM\tPOS\tID\tREF\tALT\tAC\tAN\tREF_AC\tMAC\tREASON",
    "1\t20\tref_singleton\tA\tG\t7\t8\t1\t1\tbelow_mac_threshold",
    "1\t20\talt_singleton\tA\tT\t1\t8\t7\t1\tbelow_mac_threshold",
    "1\t30\tno_gt\tA\tG\t.\t.\t.\t.\tno_called_alleles",
    "1\t40\tuncalled\tA\tG\t0\t0\t.\t.\tno_called_alleles",
    "1\t50\tmulti_below\tA\tG,T\t5,1\t8\t2\t1\tbelow_mac_threshold",
    "1\t70\tunused_alt\tA\tG,T\t4,0\t8\t4\t0\tbelow_mac_threshold",
    "1\t100\treference_only\tA\t.\t.\t8\t8\t0\tbelow_mac_threshold",
    "1\t110\tunused_ref\tA\tG,T\t4,4\t8\t0\t0\tbelow_mac_threshold"
  ))
  records <- readLines(gzfile(result$mac.vcf))
  expect_true(any(grepl("DP=30;AC=2;AN=8\tGT\t0/0\t0/0\t0/0\t1|1", records, fixed = TRUE)))
  expect_identical(readLines(input), original)
})

test_that("zero MAC needs called alleles and does not need input AC or AN tags", {
  exe <- Sys.which("bcftools")
  skip_if(!nzchar(exe), "bcftools is unavailable")
  work <- tempfile("filter-mac-no-info-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE))
  input <- file.path(work, "input.vcf")
  write_mac_fixture(input)
  rows <- readLines(input)
  rows <- rows[!grepl("^##INFO=.*[,<]ID=(AC|AN),", rows)]
  records <- !startsWith(rows, "#")
  rows[records] <- sub("\tPASS\t[^\t]*\t", "\tPASS\t.\t", rows[records])
  writeLines(rows, input)

  result <- filter_mac_vcf(input, mac.threshold = 0L, compress = FALSE,
                           bcftools.path = exe, verbose = FALSE)
  expect_identical(readLines(result$blacklist), c("1\t30\tno_gt", "1\t40\tuncalled"))
  expect_true(any(grepl("\treference_only\t", readLines(result$mac.vcf))))
})

test_that("an INFO-only VCF cannot be used for genotype-based MAC", {
  exe <- Sys.which("bcftools")
  skip_if(!nzchar(exe), "bcftools is unavailable")
  work <- tempfile("filter-mac-sites-only-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE))
  input <- file.path(work, "input.vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##contig=<ID=1,length=1000>",
    '##INFO=<ID=AC,Number=A,Type=Integer,Description="ALT counts">',
    '##INFO=<ID=AN,Number=1,Type=Integer,Description="Called copies">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "1\t10\tsite\tA\tG\t.\tPASS\tAC=2;AN=4"
  ), input)

  expect_error(filter_mac_vcf(input, bcftools.path = exe, verbose = FALSE),
               "requires VCF samples and a FORMAT/GT header definition")
  expect_false(file.exists(file.path(work, "input.mac.vcf.gz")))
})

test_that("MAC pre-filter catches VCF, blacklist, audit, and index path collisions", {
  work <- tempfile("filter-mac-paths-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE))
  input <- file.path(work, "input.vcf")
  write_mac_fixture(input)
  original <- readLines(input)
  dir.create(file.path(work, "nested"))
  filter <- function(...) filter_mac_vcf(
    input, ..., bcftools.path = "not-called-on-path-collision", verbose = FALSE
  )

  expect_error(filter(out.vcf = basename(input), compress = FALSE), "Path collision")
  expect_error(filter(blacklist.file = file.path(work, "nested", "..", basename(input))),
               "Path collision")
  expect_error(filter(out.vcf = "shared.tsv", blacklist.file = "shared.tsv", compress = FALSE),
               "Path collision")
  expect_error(filter(out.vcf = "rejected_reasons.tsv", blacklist.file = "rejected.tsv",
                      compress = FALSE), "Path collision")

  index.path <- paste0(input, ".tbi")
  writeLines("original index", index.path)
  expect_error(filter(blacklist.file = index.path), "Path collision")
  expect_error(filter(blacklist.file = "kept.vcf.gz.tbi", out.vcf = "kept.vcf.gz"),
               "Path collision")
  link <- file.path(work, "kept.vcf.gz.tbi")
  if (isTRUE(suppressWarnings(file.symlink(index.path, link)))) {
    expect_error(filter(out.vcf = "kept.vcf.gz"), "Path collision")
  }
  expect_identical(readLines(input), original)
  expect_identical(readLines(index.path), "original index")
  expect_false(file.exists(file.path(work, "kept.vcf.gz")))
  expect_length(list.files(work, pattern = "\\.log$"), 0L)
})

test_that("MAC publication restores existing products after a late failure", {
  work <- tempfile("filter-mac-publication-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE))
  paths <- file.path(work, c("first", "second"))
  staged <- file.path(work, c("staged-first", "staged-missing"))
  writeLines("old first", paths[1L])
  writeLines("old second", paths[2L])
  writeLines("new first", staged[1L])

  expect_error(suppressWarnings(.mac_vcf_publish(staged, paths)), "Could not publish")
  expect_identical(readLines(paths[1L]), "old first")
  expect_identical(readLines(paths[2L]), "old second")
  expect_setequal(list.files(work, all.files = TRUE, no.. = TRUE), basename(paths))
})
