# filter_mac_vcf --------------------------------------------------------------
#' @title Filter VCF variants by minor allele count
#'
#' @description
#' Count allele copies from the genotypes of all samples in a VCF, retain
#' records meeting a minimum minor allele count (MAC), and write a blacklist
#' of rejected records.
#'
#' @details
#' \itemize{
#'   \item At a biallelic site, \eqn{MAC = \min(AC, AN - AC)}{MAC = min(AC, AN - AC)}, where
#'     \code{AC} is the ALT copy count and \code{AN} is the total number
#'     of called allele copies. A site with 1 REF and 7 ALT copies has MAC 1.
#'   \item At a multiallelic site, MAC is the smallest count among the
#'     declared REF and ALT alleles, including alleles with zero copies.
#'     Reference-only records have MAC zero when at least one copy is called.
#'   \item Counts are pooled across the input samples. Each called allele
#'     in \code{FORMAT/GT} contributes one copy, including called alleles in
#'     partial genotypes such as \code{./1}. Missing alleles contribute zero
#'     copies.
#'   \item The output VCF has \code{INFO/AC} and \code{INFO/AN} recalculated
#'     from its genotypes. Sample order, genotype calls, and other annotations
#'     are retained. Other allele-frequency tags, if present, keep their input
#'     values.
#' }
#'
#' The reason audit uses \code{no_called_alleles} for records with zero
#' called copies or an absent GT field, and \code{below_mac_threshold} for
#' records whose MAC is below the cutoff.
#'
#' Use this filter to reduce per-scaffold VCFs before merging or importing
#' into a GDS. Recalculate MAC after sample removal or genotype masking
#' with \code{\link{filter_ma}} on the resulting GDS panel.
#'
#' **Filter target:** VCF variants.
#'
#' @param vcf (character)
#' Path to the input VCF (\code{.vcf} or \code{.vcf.gz}) with at least
#' one sample and a \code{FORMAT/GT} header definition.
#'
#' @param mac.threshold (integer)
#' Inclusive minimum minor allele count, a non-negative whole number.
#' A threshold of zero retains all records with at least one called allele.
#' Default: \code{mac.threshold = 4L}.
#'
#' @param out.vcf (optional, character)
#' Output path for records passing the MAC filter. Relative paths are
#' resolved from the input VCF directory. Output paths, including their index
#' files, must be distinct from the input VCF and its index files.
#' If \code{NULL}, the function generates a filename from the input VCF root by
#' appending \code{".mac.vcf"} and \code{".gz"} when \code{compress = TRUE}.
#' Default: \code{out.vcf = NULL}.
#'
#' @param blacklist.file (optional, character)
#' Path to a headerless TSV file listing excluded variants (\code{CHROM},
#' \code{POS}, \code{ID}). Relative paths are resolved from the input VCF
#' directory. A companion file ending in \code{"_reasons.tsv"} records the
#' exclusion reasons.
#' If \code{NULL}, the function generates a filename from the VCF root by
#' appending \code{".mac_blacklist.tsv"}.
#' Default: \code{blacklist.file = NULL}.
#'
#' @param bcftools.path (character)
#' Path or name of the \code{bcftools} executable (e.g. \code{"bcftools"} or a
#' full path inside a conda environment).
#' Default: \code{bcftools.path = "bcftools"}.
#'
#' @param compress (logical)
#' Compress the output VCF using bgzip (\code{-Oz}).
#' Default: \code{compress = TRUE}.
#'
#' @param index (logical)
#' Index the output VCF with tabix when \code{compress = TRUE}.
#' A run that would leave an existing index out of date requires a different
#' output VCF path.
#' Default: \code{index = TRUE}.
#'
#' @param verbose (logical)
#' Show progress messages and bcftools command lines.
#' Default: \code{verbose = TRUE}.
#'
#' @return
#' Invisibly returns a list with:
#' \itemize{
#'   \item \code{mac.vcf} – path to the VCF filtered on minor allele count;
#'   \item \code{blacklist} – path to the excluded variant list;
#'   \item \code{log} – path to the bcftools log file;
#'   \item \code{blacklist.audit} – path to the TSV with columns
#'     \code{CHROM}, \code{POS}, \code{ID}, \code{REF}, \code{ALT},
#'     \code{AC} (ALT counts in VCF allele order), \code{AN},
#'     \code{REF_AC}, \code{MAC}, and \code{REASON}.
#' }
#'
#' @examples
#' \dontrun{
#' filter_mac_vcf(
#'   vcf            = "chr1_freebayes_poly.vcf.gz",
#'   mac.threshold  = 4L,
#'   out.vcf        = NULL,   # will append ".mac.vcf.gz" by default
#'   blacklist.file = NULL,
#'   bcftools.path  = "bcftools"
#' )
#' }
#'
#' @name filter_mac_vcf
#' @rdname filter_mac_vcf
#' @export
#' @author Thierry Gosselin \email{thierrygosselin@@icloud.com}
filter_mac_vcf <- function(
    vcf,
    mac.threshold  = 4L,
    out.vcf        = NULL,
    blacklist.file = NULL,
    bcftools.path  = "bcftools",
    compress       = TRUE,
    index          = TRUE,
    verbose        = TRUE
) {

  vcf <- .mac_vcf_path(vcf, "vcf")
  if (!file.exists(vcf)) {
    rlang::abort(stringi::stri_join("VCF not found: ", vcf))
  }

  if (!is.numeric(mac.threshold) || is.complex(mac.threshold) || length(mac.threshold) != 1L ||
      !is.finite(mac.threshold) || mac.threshold < 0 ||
      mac.threshold > .Machine$integer.max || mac.threshold != floor(mac.threshold)) {
    rlang::abort("`mac.threshold` must be a non-negative whole number.")
  }
  mac.threshold <- as.integer(mac.threshold)

  vcf.base <- basename(vcf)
  vcf.dir  <- dirname(vcf)
  vcf.root <- sub("\\.(vcf|vcf\\.gz)$", "", vcf.base, ignore.case = TRUE)
  out.vcf <- .mac_vcf_path(
    out.vcf %||% paste0(vcf.root, ".mac.vcf"), "out.vcf", vcf.dir,
    append.gz = compress
  )
  blacklist.file <- .mac_vcf_path(
    blacklist.file %||% paste0(vcf.root, ".mac_blacklist.tsv"),
    "blacklist.file", vcf.dir
  )
  audit.file <- paste0(sub("\\.tsv$", "", blacklist.file, ignore.case = TRUE), "_reasons.tsv")
  output.indices <- paste0(out.vcf, c(".tbi", ".csi"))
  outputs <- c(out.vcf, blacklist.file, audit.file, output.indices)
  input.files <- unique(c(vcf, normalizePath(vcf, winslash = "/", mustWork = TRUE)))
  input.files <- c(input.files, paste0(input.files, ".tbi"), paste0(input.files, ".csi"))
  output.keys <- normalizePath(outputs, winslash = "/", mustWork = FALSE)
  input.keys <- normalizePath(input.files, winslash = "/", mustWork = FALSE)
  if (any(output.keys %in% input.keys) || anyDuplicated(output.keys)) {
    rlang::abort("Path collision: the input, outputs, and index paths must be distinct.")
  }
  if (any(dir.exists(outputs))) {
    rlang::abort("An output or index path is a directory.")
  }
  unused.indices <- if (compress && index) output.indices[2L] else output.indices
  if (any(file.exists(unused.indices))) {
    rlang::abort("An existing index would become stale. Choose a different output VCF path.")
  }

  genometranslator::bcftools_require(bcftools.path = bcftools.path)
  log.file <- tempfile(paste0(vcf.root, ".bcftools_mac_"), tmpdir = vcf.dir, fileext = ".log")
  if (!file.create(log.file)) {
    rlang::abort(paste("Could not create bcftools log:", log.file))
  }
  destinations <- c(out.vcf, blacklist.file, audit.file)
  staged <- vapply(dirname(destinations), function(folder) {
    tempfile(".filter_mac_", tmpdir = folder)
  }, character(1), USE.NAMES = FALSE)
  staged.vcf <- staged[1L]
  query.file <- tempfile(".filter_mac_query_", tmpdir = dirname(blacklist.file))
  sample.file <- tempfile(".filter_mac_samples_", tmpdir = dirname(out.vcf))
  stripped.vcf <- tempfile(".filter_mac_stripped_", tmpdir = dirname(out.vcf), fileext = ".bcf")
  counted.vcf <- tempfile(".filter_mac_counted_", tmpdir = dirname(out.vcf), fileext = ".bcf")
  on.exit(unlink(c(staged, paste0(staged.vcf, ".tbi"), query.file, sample.file,
                   stripped.vcf, counted.vcf)), add = TRUE)

  if (verbose) {
    message("\nGenerating MAC-filtered VCF \u2192 ", out.vcf)
    message("Minor allele count threshold: ", mac.threshold)
  }
  header <- genometranslator::bcftools_exec(
    bcftools.path = bcftools.path, args = c("view", "-h", vcf),
    log.file = log.file, label = "read VCF header", verbose = verbose
  )$stdout
  header <- strsplit(header, "\n", fixed = TRUE)[[1L]]
  columns <- strsplit(grep("^#CHROM\t", header, value = TRUE), "\t", fixed = TRUE)[[1L]]
  # Mask quoted values so commas in descriptions do not split header fields.
  metadata <- grep("^##(INFO|FORMAT)=<", header, value = TRUE)
  metadata <- gsub('"(?:[^"\\\\]|\\\\.)*"', '""', metadata, perl = TRUE)
  tags <- stringi::stri_match_first_regex(
    metadata, "^##(INFO|FORMAT)=<(?:[^,>]*,)*ID=([^,>]+)[,>]"
  )
  gt.header <- any(tags[, 2L] == "FORMAT" & tags[, 3L] == "GT", na.rm = TRUE)
  if (length(columns) < 10L || !gt.header) {
    rlang::abort("MAC filtering requires VCF samples and a FORMAT/GT header definition.")
  }
  writeLines(columns[-seq_len(9L)], sample.file)

  # Remove caller counts before recounting so GT-less records cannot inherit them.
  count.tags <- tags[which(tags[, 2L] == "INFO" & tags[, 3L] %in% c("AC", "AN")), 3L]
  count.input <- vcf
  if (length(count.tags)) {
    genometranslator::bcftools_exec(
      bcftools.path = bcftools.path,
      args = c("annotate", "-x", paste(paste0("INFO/", count.tags), collapse = ","), "-Ob",
               "-o", stripped.vcf, vcf),
      log.file = log.file, label = "remove caller allele counts", verbose = verbose
    )
    count.input <- stripped.vcf
  }
  # Explicit sample selection makes bcftools view recompute AC and AN from GT.
  genometranslator::bcftools_exec(
    bcftools.path = bcftools.path,
    args = c("view", "-S", sample.file, "-Ob", "-o", counted.vcf, count.input),
    log.file = log.file, label = "count genotype allele copies", verbose = verbose
  )
  unlink(stripped.vcf)
  mac.expr <- "INFO/AN>0"
  if (mac.threshold > 0L) {
    mac.expr <- paste0(
      mac.expr, " && N_ALT>=1",
      " && MIN(INFO/AC[*])>=", mac.threshold,
      " && INFO/AN-SUM(INFO/AC[*])>=", mac.threshold
    )
  }
  genometranslator::bcftools_exec(
    bcftools.path = bcftools.path,
    args = c("view", "-i", mac.expr, if (compress) "-Oz" else "-Ov",
             "-o", staged.vcf, counted.vcf),
    log.file = log.file, label = "MAC filter (view)", verbose = verbose
  )
  if (compress && index) {
    res.idx <- genometranslator::bcftools_exec(
      bcftools.path = bcftools.path,
      args = c("index", "-t", staged.vcf),
      log.file = log.file, label = "index", verbose = verbose,
      fail_on_status = FALSE
    )
    if (identical(res.idx$status, 0L)) {
      staged <- c(staged, paste0(staged.vcf, ".tbi"))
      destinations <- c(destinations, output.indices[1L])
    } else {
      if (file.exists(output.indices[1L])) {
        rlang::abort(paste("Indexing failed and the existing index would become stale. See log:", log.file))
      }
      warning("bcftools index failed for the filtered VCF. See log: ", log.file, call. = FALSE)
    }
  }
  genometranslator::bcftools_exec(
    bcftools.path = bcftools.path,
    args = c("query", "-f", "%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%INFO/AC\\t%INFO/AN\\n",
             "-e", mac.expr, "-o", query.file, counted.vcf),
    log.file = log.file, label = "MAC blacklist (query)", verbose = verbose
  )
  .mac_vcf_write_blacklists(query.file, staged[2L], staged[3L])
  .mac_vcf_publish(staged, destinations)
  invisible(list(
    mac.vcf = out.vcf,
    blacklist = blacklist.file,
    log = log.file,
    blacklist.audit = audit.file
  ))
}

# Used by scaffoldr to reject older implementations when MAC is requested.
attr(filter_mac_vcf, "mac.threshold.type") <- "minor_genotype"

.mac_vcf_path <- function(path, label, relative.to = NULL, append.gz = FALSE) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    rlang::abort(paste0("`", label, "` must be one file path."))
  }
  path <- path.expand(path)
  absolute <- startsWith(path, "/") ||
    (.Platform$OS.type == "windows" && grepl("^([[:alpha:]]:)?[/\\\\]", path))
  if (!is.null(relative.to) && !absolute) {
    path <- file.path(relative.to, path)
  }
  if (append.gz && !endsWith(path, ".gz")) path <- paste0(path, ".gz")
  if (!dir.exists(dirname(path))) {
    rlang::abort(paste0("Directory for `", label, "` does not exist: ", dirname(path)))
  }
  path <- file.path(normalizePath(dirname(path), winslash = "/", mustWork = TRUE), basename(path))
  if (dir.exists(path)) rlang::abort(paste0("`", label, "` points to a directory: ", path))
  path
}

.mac_vcf_write_blacklists <- function(query.file, blacklist.file, audit.file) {
  input <- file(query.file, "rt")
  on.exit(close(input), add = TRUE)
  blacklist <- file(blacklist.file, "wt")
  on.exit(close(blacklist), add = TRUE)
  audit <- file(audit.file, "wt")
  on.exit(close(audit), add = TRUE)
  writeLines("CHROM\tPOS\tID\tREF\tALT\tAC\tAN\tREF_AC\tMAC\tREASON", audit)
  repeat {
    rows <- readLines(input, n = 10000L)
    if (!length(rows)) break
    fields <- stringi::stri_split_fixed(rows, "\t", simplify = TRUE)
    an <- as.numeric(replace(fields[, 7L], fields[, 7L] == ".", NA_character_))
    called <- !is.na(an) & an > 0
    ref <- mac <- rep(".", length(rows))
    alt <- strsplit(fields[called, 6L], ",", fixed = TRUE)
    alt <- lapply(alt, function(counts) as.numeric(counts[counts != "."]))
    ref.counts <- an[called] - vapply(alt, sum, numeric(1))
    min.alt <- vapply(alt, function(counts) {
      if (length(counts)) min(counts) else 0
    }, numeric(1))
    ref[called] <- ref.counts
    mac[called] <- pmin(ref.counts, min.alt)
    reason <- ifelse(called, "below_mac_threshold", "no_called_alleles")
    writeLines(sub("^([^\t]*\t[^\t]*\t[^\t]*)\t.*$", "\\1", rows), blacklist)
    writeLines(paste(rows, ref, mac, reason, sep = "\t"), audit)
  }
}

.mac_vcf_publish <- function(staged, destinations) {
  present <- function(paths) {
    links <- Sys.readlink(paths)
    file.exists(paths) | (!is.na(links) & nzchar(links))
  }
  existed <- present(destinations)
  backups <- rep(NA_character_, length(destinations))
  published <- rep(FALSE, length(destinations))
  complete <- FALSE
  on.exit({
    restore <- !is.na(backups)
    if (complete) {
      unlink(backups[restore])
    } else {
      unlink(destinations[published])
      if (any(restore) && !all(file.rename(backups[restore], destinations[restore]))) {
        warning("Could not restore all pre-existing outputs. Inspect these backups: ",
                paste(backups[restore], collapse = ", "), call. = FALSE)
      }
    }
  }, add = TRUE)
  for (i in seq_along(destinations)) {
    destination <- destinations[i]
    if (present(destination) != existed[i]) {
      rlang::abort(paste("Output path changed during publication:", destination))
    }
    if (existed[i]) {
      backup <- tempfile(".filter_mac_backup_", tmpdir = dirname(destination))
      if (!file.rename(destination, backup)) {
        rlang::abort(paste("Could not back up existing output:", destination))
      }
      backups[i] <- backup
    }
    if (!file.rename(staged[i], destination)) {
      rlang::abort(paste("Could not publish filtered output:", destination))
    }
    published[i] <- TRUE
  }
  complete <- TRUE
}
