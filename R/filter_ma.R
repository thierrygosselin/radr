# Minor Allele Count filtering
#' @name filter_ma
#' @title Filter markers by minor allele count, frequency or depth
#' @description Remove or blacklist markers using the global minor allele count
#' (MAC), minor allele frequency (MAF), or minor allele depth (MAD). In MAC
#' mode, the cutoff is applied directly to the number of observed minor allele
#' copies at each marker in the active genotype panel.
#'
#' Filtering rare alleles also changes the allele-frequency spectrum. This can
#' bias analyses that depend on that spectrum, including population structure,
#' demographic inference, differentiation, and assignment. Select a threshold
#' that matches the intended analysis, and report it explicitly.
#'
#' **Filter target:** Markers.
#'
#' \strong{Statistics}: Minor allele count, frequency, or read depth per marker.
#' The statistic is computed globally across the active individuals. Strata or
#' population labels are not used.

#' @param ma.stats (optional, character) The minor-allele statistic used to keep
#' a SNP. Options are: \code{"mac", "maf", "mad"}.
#' Default: \code{ma.stats = "mac"}.

#' @param filter.ma (optional, integer or double) The threshold to
#' blacklist a marker (see Details). For example, \code{ma.stats = "mac"} and
#' \code{filter.ma = 3} blacklist markers with a minor allele count strictly
#' below 3. The threshold is applied globally and independently to every SNP.
#' Default: \code{filter.ma = NULL}.


#' @param calibrate.alleles (character) Use \code{"count"} for genotype-based
#' MAF or \code{"depth"} for the allele-read fraction when depths are
#' available. The current GDS filter expects calibrated minor-allele
#' statistics, so use one of these two settings for filtering.
#' Default: \code{calibrate.alleles = "depth"}.

#' @param keep.biallelic (logical) Keep only biallelic variants (REF + 1 ALT)
#' when computing allele counts from GDS.
#' Default: \code{keep.biallelic = TRUE}.

#' @param filename (optional, character) Output filename prefix when a tidy
#' tibble is supplied. The filtered table is written as an Arrow Parquet file.
#' GDS input is updated through its marker metadata and is not duplicated by
#' this argument.
#' Default: \code{filename = NULL}.

#' @inheritParams radr_common_arguments

#' @section How MAC, MAF and MAD are calculated:
#' For a biallelic GDS marker, let \eqn{n_\mathrm{REF}}{n_REF} and
#' \eqn{n_\mathrm{ALT}}{n_ALT} be the allele counts from the active genotype
#' calls. Their sum is the observed allele number \eqn{AN}. A diploid
#' heterozygote contributes one copy of each allele, and a homozygote
#' contributes two copies of one allele. Missing alleles contribute zero
#' copies. With complete diploid calls or fully missing genotypes,
#' \eqn{AN = 2n_\mathrm{called}}{AN = 2 * n_called} for that marker.
#'
#' \itemize{
#' \item \strong{MAC} is
#' \eqn{\min(n_\mathrm{REF}, n_\mathrm{ALT})}{min(n_REF, n_ALT)}.
#' With \code{ma.stats = "mac", filter.ma = 3}, a marker must have at least
#' three observed copies of its minor allele. This calculation uses genotype
#' counts under both count and depth calibration.
#' \item \strong{Genotype MAF} is \eqn{MAC / AN} when \eqn{AN > 0}. Use
#' \code{ma.stats = "maf", calibrate.alleles = "count"} to filter on this
#' frequency. The denominator is recalculated for each marker.
#' \item \strong{MAD} is \eqn{\min(D_\mathrm{REF}, D_\mathrm{ALT})}{min(D_REF, D_ALT)},
#' where \eqn{D_\mathrm{REF}}{D_REF} and \eqn{D_\mathrm{ALT}}{D_ALT} are the
#' REF and ALT read depths summed across active samples. MAD filtering
#' requires \code{calibrate.alleles = "depth"} and allele depths. With
#' \code{ma.stats = "maf"} and the default \code{calibrate.alleles = "depth"},
#' the filter uses
#' \eqn{MAD / (D_\mathrm{REF} + D_\mathrm{ALT})}{MAD / (D_REF + D_ALT)}
#' when allele depths are available. Otherwise, it uses genotype MAF.
#' }
#'
#' Markers at the cutoff pass the minor-allele criterion. Use
#' \code{\link{filter_genotyping}} to set a separate missingness limit.
#' Recalculate these statistics after sample removal or genotype masking.
#'
#' @section Why is the statistic computed globally?:
#' Applying a separate threshold within each stratum makes marker retention
#' depend on stratum sample size, missingness, and allele-frequency differences.
#' It can preferentially remove variants that are rare in one population but
#' common in another, erase locally informative alleles, or enrich the retained
#' data for particular patterns of differentiation. These effects can bias
#' downstream comparisons among populations.
#'
#' For this reason, \code{filter_ma()} applies one criterion to each marker using
#' all active individuals. Global filtering changes the
#' allele-frequency spectrum, and a globally retained allele may occur mostly
#' in one stratum. The appropriate threshold therefore depends on the data and
#' the intended analysis.
#'
#' @section How missing calls affect the cutoff:
#' A fixed MAC cutoff sets the same minimum observed count for every marker.
#' A fixed genotype MAF cutoff sets a proportion of the allele copies
#' observed at each marker. In RADseq data, allele dropout, read depth,
#' library effects and genotype calling can change the denominator from
#' marker to marker.
#'
#' Consider a panel of 36 diploid individuals in which each of these SNPs
#' has three observed copies of the minor allele.
#'
#' \itemize{
#' \item SNP1 has 36 called individuals and MAF = 3/72 = 0.0417.
#' \item SNP2 has 30 called individuals and MAF = 3/60 = 0.0500.
#' \item SNP3 has 24 called individuals and MAF = 3/48 = 0.0625.
#' }
#'
#' All three markers pass MAC of at least 3. At a genotype MAF cutoff of
#' 0.05, SNP1 is excluded and SNP2 and SNP3 pass.

#' @section Choosing and auditing a cutoff:
#' In stickleback RADseq data, Roesti et al. (2012) found that abundant rare
#' variants could lower estimated background differentiation and change the
#' prominence of peaks in genome scans. Their example used a minimum of four
#' minor allele copies pooled across samples. Choose cutoffs for the analysis
#' at hand. Rare variants can carry information about demography or private
#' alleles, and both MAC and MAF filters alter the retained frequency spectrum.
#' Linck and Battey (2019) show that MAF thresholds can also change inferred
#' population structure.
#'
#' Inspect \file{ma.global.tsv} for \code{MAC_GLOBAL_CORR} and
#' \code{MAF_GLOBAL_COUNT_CORR}, and for \code{MAD_GLOBAL_CORR} and
#' \code{MAF_GLOBAL_DEPTH_CORR} when available. The MAF column in
#' \file{mac.helper.table.tsv} gives a complete-call equivalent using the
#' active sample size. GDS filtering uses the intersection of the current
#' selection and saved whitelists. Statistics
#' and identifier audit files describe that selection, and variants outside
#' it keep their existing blacklist status. Filter history counts describe
#' the saved panel and record the evaluated sample and marker counts separately.
#' Resolve technical replicates first if each biological individual should
#' contribute only one sample record.

#' @section Advanced mode:
#'
#' \emph{dots-dots-dots ...} allows to pass several arguments for fine-tuning the function:
#' \enumerate{
#' \item \code{filter.common.markers} (optional, logical).
#' Default: \code{filter.common.markers = FALSE},
#' Documented in \code{\link{filter_common_markers}}.
#' \item \code{filter.monomorphic} (logical, optional) Should the monomorphic
#' markers present in the dataset be filtered out ?
#' Default: \code{filter.monomorphic = TRUE}.
#' Documented in \code{\link{filter_monomorphic}}.
#' \item \code{path.folder}: to write ouput in a specific path
#' (used internally in radr).
#' Default: \code{path.folder = getwd()}.
#' If the supplied directory doesn't exist, it's created.
#' }


#' @section Interactive version:
#'
#' The interactive mode exposes the decisions made by the filter before it
#' modifies marker status. It has three steps:
#'
#' \enumerate{
#' \item Calculate the available global minor-allele statistics, write the
#' helper tables and figures, and display the distributions and consequences of
#' candidate thresholds.
#' \item Ask \code{"Choose the statistic:"}. The available answers are drawn
#' from \code{"mac"}, \code{"maf"}, and \code{"mad"}; MAD is offered only when
#' allele-depth information is available.
#' \item Ask \code{"Choose the <statistic> threshold:"}, where
#' \code{<statistic>} is the choice made in step 2. Markers with a value strictly
#' below the selected threshold are blacklisted.
#' }
#'
#' Use \code{interactive.filter = FALSE} for a reproducible scripted analysis,
#' and supply both \code{ma.stats} and \code{filter.ma} explicitly.


#' @rdname filter_ma
#' @export
#' @return The filtered data in the same representation as the input. For GDS
#' input, the function updates the \code{FILTERS} field in the marker metadata,
#' removes the newly blacklisted markers from the active selection, and returns
#' the GDS connection. The GDS
#' file on disk is therefore modified. For tidy input, it returns a filtered
#' tibble. Diagnostic tables, figures, blacklists, whitelists, and filtering
#' parameters are written to the function output folder when applicable.


#' @examples
#' \dontrun{
#' # Open a GDS created by genometranslator.
#' genome <- genometranslator::read_genome("my_genome.gds")
#'
#' # Explore the distributions and choose the statistic and threshold
#' # interactively. The questions and available diagnostics are described in
#' # the Interactive version section.
#' genome <- radr::filter_ma(data = genome)
#'
#' # Reproducible non-interactive MAC filtering. A threshold of 4 retains a
#' # marker only when at least four copies of its minor allele are observed.
#' # Four copies could be carried by four heterozygous individuals, two
#' # minor-allele homozygotes, or one minor-allele homozygote plus two
#' # heterozygotes. Consequently, at least two diploid individuals must carry
#' # the minor allele.
#'
#' genome <- radr::filter_ma(
#'   data = genome,
#'   interactive.filter = FALSE,
#'   ma.stats = "mac",
#'   filter.ma = 4
#' )
#'
#' # Alternative starting from a separate, unfiltered copy of the source GDS:
#' # use MAF when a proportional threshold is appropriate for the analysis.
#' # Here, markers with global MAF below 0.01 are blacklisted.
#' maf_genome <- genometranslator::read_genome("my_genome_for_maf.gds")
#' maf_genome <- radr::filter_ma(
#'   data = maf_genome,
#'   interactive.filter = FALSE,
#'   ma.stats = "maf",
#'   filter.ma = 0.01,
#'   calibrate.alleles = "count"
#' )
#'
#' # MAD requires allele-depth information. This example retains markers whose
#' # minor allele is supported by at least five reads across active samples.
#' mad_genome <- genometranslator::read_genome("my_genome_for_mad.gds")
#' mad_genome <- radr::filter_ma(
#'   data = mad_genome,
#'   interactive.filter = FALSE,
#'   ma.stats = "mad",
#'   filter.ma = 5
#' )
#' }



#' @references
#' Linck, E., & Battey, C. J. (2019). Minor allele frequency thresholds
#' strongly affect population structure inference with genomic data sets.
#' \emph{Molecular Ecology Resources}, 19(3), 639-647.
#' \doi{10.1111/1755-0998.12995}
#'
#' Roesti, M., Salzburger, W., & Berner, D. (2012). Uninformative
#' polymorphisms bias genome scans for signatures of selection.
#' \emph{BMC Evolutionary Biology}, 12, 94.
#' \doi{10.1186/1471-2148-12-94}
#'
#' @seealso \code{\link{filter_genotyping}}, \code{\link{summarise_genomic_data}},
#' \code{\link{filter_hwe}}, \code{\link{filter_mac_vcf}}


#' @author Thierry Gosselin \email{thierrygosselin@@icloud.com}


filter_ma <- function(
    data,
    interactive.filter = TRUE,
    ma.stats = "mac",
    filter.ma = NULL,
    calibrate.alleles = "depth",
    keep.biallelic = TRUE,
    filename = NULL,
    parallel.core = parallel::detectCores() - 1,
    verbose = TRUE,
    ...
) {

  # Force piped input before printing this function's startup banner.
  force(data)

  ## testing
  # data <- "radr_20221205@1134.gds"
  # interactive.filter = TRUE
  # ma.stats = "mac"
  # filter.ma = NULL
  # calibrate.alleles = "depth"
  # filename = NULL
  # parallel.core = parallel::detectCores() - 1
  # verbose = TRUE
  # path.folder = NULL
  # parameters <- NULL
  # internal <- FALSE
  # keep.biallelic = TRUE

  if (is.null(filter.ma) && !interactive.filter) return(data)
  if (interactive.filter) verbose <- TRUE

  # Common startup -------------------------------------------------------------
  .start <- tgbase::startup(
    package = "radr",
    f.name = "filter_ma",
    verbose = verbose
  )
  file.date <- .start$file.date
  on.exit(tgbase::teardown(.start), add = TRUE)

  # Function call and dotslist -------------------------------------------------
  rad.dots <- radr_dots(
    func.name = as.list(sys.call())[[1]],
    fd        = rlang::fn_fmls_names(),
    args.list = as.list(environment()),
    dotslist  = rlang::dots_list(..., .homonyms = "error", .check_assign = TRUE),
    keepers   = c("path.folder", "parameters", "internal"),
    verbose   = FALSE
  )

  calibrate.alleles <- match.arg(
    arg = calibrate.alleles,
    choices = c("count", "depth", "ancestral"),
    several.ok = FALSE
  )

  ma.stats <- match.arg(
    arg = ma.stats,
    choices = c("mac", "maf", "mad"),
    several.ok = FALSE
  )

  # Checking for missing and/or default arguments ------------------------------
  if (missing(data)) rlang::abort("data is missing")

  # Folders---------------------------------------------------------------------
  path.folder <- generate_folder(
    rad.folder = "filter_ma",
    path.folder = path.folder,
    internal = internal,
    file.date = file.date,
    verbose = verbose)

  # write the dots file
  tgbase::write_tgbase_tsv(
    data = rad.dots,
    path.folder = path.folder,
    filename = "radr_filter_ma_args",
    date = TRUE,
    internal = internal,
    write.message = "Function call and arguments stored in: ",
    verbose = verbose
  )

  # Message about steps taken during the process ---------------------------------
  if (interactive.filter) {
    message("Interactive mode: on")
    message("Step 1. Visualization and helper table")
    message("Step 2. Minor Allele statistic and threshold selection")
    message("Step 3. Filtering\n\n")
  }


  # Import data ---------------------------------------------------------------
  if (verbose) cli::cli_progress_step("Importing data ")

  # Detect format
  data.type <- genometranslator::detect_genomic_format(data)
  if (!data.type %in% c("tbl_df", "fst.file", "SeqVarGDSClass", "gds.file")) {
    rlang::abort("Input not supported for this function: read function documentation")
  }

  if (data.type %in% c("tbl_df", "fst.file")) {
    if (is.vector(data)) data <- genometranslator::read_genome(data, import.metadata = TRUE)
    data.type <- "tbl_df"
    n.diplo.samples <- dplyr::n_distinct(data$INDIVIDUALS) * 2
  }

  log.parameters <- filter_parameters
  audit.comments <- ""
  markers.meta <- NULL
  if (data.type %in% c("SeqVarGDSClass", "gds.file")) {
    tgbase::check_package(package = "SeqArray", cran = FALSE, bioc = TRUE)

    if (data.type == "gds.file") {
      data <- genometranslator::read_genome(data, verbose = FALSE)
      data.type <- "SeqVarGDSClass"
      completed <- FALSE
      on.exit(if (!completed) SeqArray::seqClose(data), add = TRUE)
    }

    # Read the full metadata even when a plain SeqArray GDS has no package metadata.
    active.samples <- SeqArray::seqGetData(data, "sample.id")
    active.variants <- SeqArray::seqGetData(data, "variant.id")
    SeqArray::seqFilterPush(data)
    metadata <- tryCatch({
      SeqArray::seqResetFilter(data, sample = TRUE, variant = TRUE, verbose = FALSE)
      list(
        markers = genometranslator::extract_markers_metadata(data),
        individuals = genometranslator::extract_individuals_metadata(data)
      )
    }, finally = SeqArray::seqFilterPop(data))
    markers.meta <- metadata$markers
    variant.rows <- match(active.variants, markers.meta$VARIANT_ID)
    sample.rows <- match(active.samples, metadata$individuals$INDIVIDUALS)
    if (anyNA(variant.rows) || anyDuplicated(markers.meta$VARIANT_ID) ||
        anyNA(sample.rows) || anyDuplicated(metadata$individuals$INDIVIDUALS)) {
      rlang::abort("The active GDS samples and variants must match unique metadata IDs.")
    }
    variant.rows <- variant.rows[markers.meta$FILTERS[variant.rows] %in% "whitelist"]
    sample.rows <- sample.rows[metadata$individuals$FILTERS[sample.rows] %in% "whitelist"]
    if (!length(variant.rows) || !length(sample.rows)) {
      rlang::abort("The active GDS selection contains no whitelisted samples or variants.")
    }

    active.variants <- markers.meta$VARIANT_ID[variant.rows]
    active.samples <- metadata$individuals$INDIVIDUALS[sample.rows]
    n.diplo.samples <- 2 * length(active.samples)
    original.selection <- SeqArray::seqGetFilter(data)
    keep.selection <- FALSE
    on.exit({
      if (!keep.selection) SeqArray::seqSetFilter(data,
        sample.sel = original.selection$sample.sel,
        variant.sel = original.selection$variant.sel, verbose = FALSE)
    }, add = TRUE, after = FALSE)
    SeqArray::seqSetFilter(
      data, sample.id = active.samples, variant.id = active.variants,
      action = "intersect", verbose = FALSE
    )
    audit.before <- list(
      markers = markers.meta[variant.rows, , drop = FALSE],
      marker.key = as.character(active.variants),
      active.markers = as.character(active.variants),
      individuals = metadata$individuals[sample.rows, , drop = FALSE],
      active.individuals = as.character(active.samples)
    )
    # The shared parameter writer reports saved whitelists. Write the sample
    # and marker audit below from the selection actually used for this filter.
    log.parameters <- genometranslator::genome_parameters
  }
  if (verbose) cli::cli_progress_done()

  # Filter parameter file: initiate ------------------------------------------
  filters.parameters <- log.parameters(
    generate = TRUE,
    initiate = TRUE,
    update = FALSE,
    parameter.obj = parameters,
    data = data,
    path.folder = path.folder,
    file.date = file.date,
    internal = internal,
    verbose = verbose)

  # Whitelist and blacklist --------------------------------------------------
  want <- c("VARIANT_ID", "MARKERS", "CHROM", "LOCUS", "POS")
  if (data.type == "tbl_df") {
    wl <- bl <- genometranslator::separate_markers(
      data = data,
      sep = "__",
      biallelic = genometranslator::detect_biallelic_markers(data = data),
      markers.meta.all.only = TRUE,
      parallel.core = parallel.core)
  }

  # Step 1. Visuals ----------------------------------------------------------
  if (interactive.filter) message("\nStep 1. Minor Allele Statistics visualization and helper table\n")

  # MAF calculation ----------------------------------------------------------
  mac.data <- minor_allele_stats(
    data = data,
    markers.meta = markers.meta,
    calibrate.alleles = calibrate.alleles,
    keep.biallelic = keep.biallelic,
    path.folder = path.folder,
    parallel.core = parallel.core,
    verbose = verbose
  )
  bl.multi.al <- mac.data$bl.multi.al
  bl.mono <- mac.data$bl.mono
  mac.data <- mac.data$mac.data

  readr::write_tsv(x = mac.data, file = file.path(path.folder, "ma.global.tsv"))
  if (verbose) message("File written: ma.global.tsv")

  # Select one unambiguous MAF definition for helper output and filtering.
  # Both estimates may be retained in mac.data for diagnostic comparison.
  maf.column <- "MAF_GLOBAL_COUNT_CORR"
  maf.calibration <- "count"
  if (
    calibrate.alleles == "depth" &&
    rlang::has_name(mac.data, "MAF_GLOBAL_DEPTH_CORR")
  ) {
    maf.column <- "MAF_GLOBAL_DEPTH_CORR"
    maf.calibration <- "depth"
  }

  # An active subset can contain only markers already selected for exclusion.
  if (nrow(mac.data)) {
    .ma_diagnostics(
      mac.data, maf.column, n.diplo.samples, path.folder, file.date,
      interactive.filter, verbose
    )
  }

  # Step 2. Thresholds selection ---------------------------------------------
  if (interactive.filter && nrow(mac.data)) {
    available.options <- c("mac", "maf")
    if (rlang::has_name(mac.data, "MAD_GLOBAL_CORR")) {
      available.options <- append(available.options, "mad", after = 1L)
    }

    message("\nStep 2. Minor Allele statistic selection required\n")
    message("Your available options: ", stringi::stri_join(available.options, collapse = ", "))
    ma.stats <- tgbase::question(
      x = "Choose the statistic: ", answer.opt = available.options)
  }


  if (interactive.filter && nrow(mac.data)) {
    if (ma.stats == "mad") {
      min.t <- 1L
      max.t <- max(mac.data$MAD_GLOBAL_CORR, na.rm = TRUE)
    }
    if (ma.stats == "mac") {
      min.t <- 1L
      max.t <- max(mac.data$MAC_GLOBAL_CORR, na.rm = TRUE)
    }
    if (ma.stats == "maf") {
      min.t <- 0
      max.t <- 1
    }
    # Step 3. Filtering --------------------------------------------------------
    message("\nStep 3. Filtering markers based on ", ma.stats, "\n")
    rqm <- paste0("Choose the ", ma.stats, " threshold: ")
    filter.ma <- tgbase::question(
      x = rqm, minmax = c(min.t, max.t))
  }

  if (nrow(mac.data)) {
    if (ma.stats == "mad") mac.data %<>% dplyr::filter(MAD_GLOBAL_CORR < filter.ma)
    if (ma.stats == "mac") mac.data %<>% dplyr::filter(MAC_GLOBAL_CORR < filter.ma)
    if (ma.stats == "maf") {
      mac.data %<>% dplyr::filter(.data[[maf.column]] < filter.ma)
      if (verbose) {
        cli::cli_alert_info("MAF filtering used {maf.calibration}-calibrated allele frequencies")
      }
    }
  }

  # Filtering ----------------------------------------------------------------
  if (data.type == "tbl_df") {# Whitelist and Blacklist of markers
    bl %<>%
      dplyr::filter(MARKERS %in% mac.data$MARKERS) %>%
      dplyr::mutate(FILTERS = "filter.ma")
    wl %<>% dplyr::filter(!MARKERS %in% mac.data$MARKERS)
    data %<>% dplyr::filter(MARKERS %in% wl$MARKERS)
  }

  if (data.type == "SeqVarGDSClass") {
    # Apply permanent labels only to variants evaluated in this run.
    labels <- dplyr::case_when(
      active.variants %in% bl.multi.al$VARIANT_ID ~ "filter.multi.allelic",
      active.variants %in% bl.mono$VARIANT_ID ~ "filter.monomorphic",
      active.variants %in% mac.data$VARIANT_ID ~ "filter.ma",
      .default = "whitelist"
    )
    removed <- labels != "whitelist"
    if (any(removed)) {
      markers.meta$FILTERS <- as.character(markers.meta$FILTERS)
      markers.meta$FILTERS[variant.rows[removed]] <- labels[removed]
      genometranslator::update_genome_gds(
        gds = data, node.name = "markers.meta", value = markers.meta, sync = FALSE
      )
      SeqArray::seqSetFilter(
        data, variant.id = active.variants[!removed], action = "intersect", verbose = FALSE
      )
    }
    keep.selection <- TRUE

    bl <- markers.meta[variant.rows[labels == "filter.ma"], , drop = FALSE]
    wl <- markers.meta[variant.rows[!removed], , drop = FALSE]
    audit.after <- audit.before
    audit.after$markers <- markers.meta[variant.rows, , drop = FALSE]
    audit.after$active.markers <- as.character(active.variants[!removed])
    audit.comments <- paste0(
      "Selection: ", length(active.samples), " samples; ",
      length(active.variants), " markers before and ", nrow(wl), " after."
    )
  }

  #blacklist

  if (nrow(bl) > 0L) {
    tgbase::write_tgbase_tsv(
      data = bl,
      path.folder = path.folder,
      filename = "blacklist.markers.ma",
      date = TRUE,
      internal = internal,
      write.message = "standard",
      verbose = verbose
    )
  }

  # whitelist
  if (nrow(wl) > 0L) {
    tgbase::write_tgbase_tsv(
      data = wl,
      path.folder = path.folder,
      filename = "whitelist.markers.ma",
      date = TRUE,
      internal = internal,
      write.message = "standard",
      verbose = verbose
    )
  }

  if (!is.null(filename) && data.type == "tbl_df") {
    genometranslator::write_genome(
      data = data,
      filename = file.path(path.folder, stringi::stri_join(filename, ".arrow.parquet")),
      verbose = verbose
    )
  }

  # Update parameters --------------------------------------------------------
  parameter.name <- "filter.ma & ma.stats"
  parameter.value <- paste0(c(filter.ma, ma.stats), collapse = ", ")
  filters.parameters <- log.parameters(
    generate = FALSE,
    initiate = FALSE,
    update = TRUE,
    parameter.obj = filters.parameters,
    data = data,
    filter.name = "Filter MA",
    param.name = parameter.name,
    values = parameter.value,
    comments = audit.comments,
    path.folder = path.folder,
    file.date = file.date,
    internal = internal,
    verbose = verbose
  )

  if (!is.null(filters.parameters) && data.type == "SeqVarGDSClass") {
    .write_filter_audit(
      before = audit.before, after = audit.after, path.folder = path.folder,
      filter.name = "Filter MA", param.name = parameter.name, values = parameter.value,
      verbose = verbose
    )
  }

  # Results --------------------------------------------------------------------
  if (verbose && data.type == "SeqVarGDSClass" && !internal) {
    message("Filter ma stats: ", parameter.value, ". ", audit.comments)
  } else if (verbose && data.type == "tbl_df") {
    radr_results_message(
      rad.message = paste0("Filter ma stats: ", parameter.value),
      filters.parameters, internal, verbose
    )
  }
  if (!is.null(bl.mono) && verbose) {
    cli::cli_alert_info("Blacklisted marker counts above include monomorphic markers")
  }
  if (!is.null(bl.multi.al) && verbose && keep.biallelic) {
    cli::cli_alert_info("Blacklisted marker counts above include multiallelic markers")
  }
  completed <- TRUE
  return(data)
}#End filter_ma


# Minor-allele summaries and threshold previews -----------------------------
.ma_diagnostics <- function(mac.data, maf.column, n.diplo.samples,
                            path.folder, file.date, interactive.filter, verbose) {
  n.markers <- nrow(mac.data)
  # Stats
  want <- c("MAC_GLOBAL", "MAC_GLOBAL_CORR", "MAD_GLOBAL", "MAD_GLOBAL_CORR", "MAF_GLOBAL", "MAF_GLOBAL_COUNT_CORR", "MAF_GLOBAL_DEPTH_CORR")
  have <- names(mac.data)
  have <- purrr::keep(.x = have, .p = have %in% want)
  mac.stats <- purrr::map2_dfr(
    .x = mac.data[have],
    .y = have,
    .f = tgbase::tibble_stats
  ) %>%
    dplyr::mutate(GROUP = factor(x = GROUP, levels = have)) %>%
    dplyr::arrange(GROUP)

  readr::write_tsv(x = mac.stats, file = file.path(path.folder, "ma.summary.stats.tsv"))
  if (verbose) message("File written: ma.summary.stats.tsv")



  # Figures --------------------------------------------------------------------
  if (verbose) cli::cli_progress_step("Generating MAC helper tables and plots", spinner = TRUE)
  q25 <- mac.stats$Q25[mac.stats$GROUP == "MAC_GLOBAL_CORR"]

  # boxplot
  bp.title <- stringi::stri_join("Minor Allele Stats (Global)\nQ25 = ", q25)
  mac.fig <- tgbase::boxplot_stats(
    data = mac.stats,
    title = bp.title,
    x.axis.title = NULL,
    y.axis.title = "Minor Allele Stats (Global)",
    flip = TRUE,
    scale.log = TRUE,
    scientific.format = FALSE,
    bp.filename = stringi::stri_join("ma.boxplot_", file.date, ".pdf"),
    path.folder = path.folder,
    facet.columns = TRUE
  )
  if (interactive.filter) suppressWarnings(print(mac.fig))

  if (verbose) cli::cli_progress_update()
  # Histo
  histo.mac.global <- plot_histogram(
    data = mac.data, variable = "MAC_GLOBAL_CORR",
    x.axis.title =  "Minor Allele Count corrected\n(MAC global)",
    y.axis.title = "Number of SNPs"
  )
  if (interactive.filter) print(histo.mac.global)

  # save
  ggplot2::ggsave(
    filename = file.path(path.folder, "distribution.mac.global.pdf"),
    plot = histo.mac.global,
    width = 10,
    height = 10,
    dpi = 300,
    units = "cm",
    limitsize = FALSE,
    useDingbats = FALSE
  )
  if (verbose) cli::cli_progress_update()


  if (rlang::has_name(mac.data, "MAF_GLOBAL_DEPTH_CORR")) {
    histo.maf.global <- plot_histogram(
      data = mac.data, variable = "MAF_GLOBAL_DEPTH_CORR",
      x.axis.title = "Minor Allele Frequency depth corrected\n(MAF global)",
      y.axis.title = "Number of SNPs"
    )
    if (interactive.filter) print(histo.maf.global)
    ggplot2::ggsave(
      filename = file.path(path.folder, "distribution.maf.global.pdf"),
      plot = histo.maf.global,
      width = 10,
      height = 10,
      dpi = 300,
      units = "cm",
      limitsize = FALSE,
      useDingbats = FALSE
    )
    if (verbose) cli::cli_progress_update()
  }

  mac.min <- mac.stats$MIN[mac.stats$GROUP == "MAC_GLOBAL_CORR"]
  mac.max <- mac.stats$MAX[mac.stats$GROUP == "MAC_GLOBAL_CORR"]
  maf.min <- format(round(mac.stats$MIN[mac.stats$GROUP == "MAF_GLOBAL_COUNT_CORR"], 5), scientific = FALSE)
  maf.max <- format(round(mac.stats$MAX[mac.stats$GROUP == "MAF_GLOBAL_COUNT_CORR"], 5), scientific = FALSE)

  # Helper table for global and local MAF -------------------------------------

  how_many_markers <- function(threshold, x, stats = c("MAC_GLOBAL_CORR", "MAF_GLOBAL_COUNT_CORR", "MAF_GLOBAL_DEPTH_CORR", "MAD_GLOBAL_CORR")) {
    stats <- match.arg(
      arg = stats,
      choices = c("MAC_GLOBAL_CORR", "MAF_GLOBAL_COUNT_CORR", "MAF_GLOBAL_DEPTH_CORR", "MAD_GLOBAL_CORR"),
      several.ok = FALSE
    )
    if (rlang::has_name(x, stats)) nrow(dplyr::filter(.data = x, x[[stats]] >= threshold))
  }#End how_many_markers

  thresholds <- seq_len(max(2L, ceiling(0.2 * n.diplo.samples)))


  # MAC
  mac.helper.table <- tibble::tibble(MAC = thresholds) %>%
    dplyr::mutate(
      MAF = format(round(MAC / n.diplo.samples, 4), scientific = FALSE),
      WHITELISTED_MARKERS = purrr::map_int(.x = thresholds, .f = how_many_markers, x = mac.data, stats = "MAC_GLOBAL_CORR"),
      BLACKLISTED_MARKERS = n.markers - WHITELISTED_MARKERS
    ) %>%
    readr::write_tsv(
      x = .,
      file = file.path(path.folder, "mac.helper.table.tsv")
    )
  if (verbose) cli::cli_progress_update()

  # if (verbose) message("File written: mac.helper.table.tsv")

  mac.markers.plot <- radr_helper_plot(
    data = tgbase::trans_long(
      x = utils::head(mac.helper.table, 25L)[, -2],
      cols = "MAC",
      names_to = "LIST",
      values_to = "MARKERS"
    ),
    stats = "MAC",
    x.axis.title =  "Minor Allele Count threshold (MAC)",
    x.breaks = seq(1, 25, by = 1),
    plot.filename = file.path(path.folder, "mac.markers.plot")
  )
  if (interactive.filter) print(mac.markers.plot)
  if (verbose) cli::cli_progress_update()

  # MAF
  if (any(is.finite(mac.data[[maf.column]]))) {

    max.maf <- max(0.2, max(mac.data[[maf.column]], na.rm = TRUE))
    maf.seq <- unique(signif(seq(0, max.maf, length.out = 101L), digits = 2))

    maf.helper.table <- tibble::tibble(MAF = maf.seq) %>%
      dplyr::mutate(
        WHITELISTED_MARKERS = purrr::map_int(
          .x = maf.seq,
          .f = how_many_markers,
          x = mac.data,
          stats = maf.column
        ),
        BLACKLISTED_MARKERS = n.markers - WHITELISTED_MARKERS
      ) %>%
      readr::write_tsv(
        x = .,
        file = file.path(path.folder, "maf.helper.table.tsv"))

    # if (verbose) message("File written: maf.helper.table.tsv")


    maf.markers.plot <- radr_helper_plot(
      data = tgbase::trans_long(
        x = utils::head(maf.helper.table, 25L),
        cols = "MAF",
        names_to = "LIST",
        values_to = "MARKERS"
      ),
      stats = "MAF",
      x.axis.title =  "Minor Allele Frequency threshold (MAF)",
      plot.filename = file.path(path.folder, "maf.markers.plot")
    )
    if (interactive.filter) print(maf.markers.plot)
    if (verbose) cli::cli_progress_update()
  }

  # MAD
  if (rlang::has_name(mac.data, "MAD_GLOBAL_CORR")) {
    mad.helper.table <- tibble::tibble(MAD = thresholds) %>%
      dplyr::mutate(
        WHITELISTED_MARKERS = purrr::map_int(.x = thresholds, .f = how_many_markers, x = mac.data, stats = "MAD_GLOBAL_CORR"),
        BLACKLISTED_MARKERS = n.markers - WHITELISTED_MARKERS
      ) %>%
      readr::write_tsv(
        x = .,
        file = file.path(path.folder, "mad.helper.table.tsv"))

    # if (verbose) message("File written: mad.helper.table.tsv")


    mad.markers.plot <- radr_helper_plot(
      data = tgbase::trans_long(
        x = utils::head(mad.helper.table, 25L),
        cols = "MAD",
        names_to = "LIST",
        values_to = "MARKERS"
      ),
      stats = "MAD",
      x.axis.title =  "Minor Allele Depth threshold (MAD)",
      x.breaks = seq(1, 25, by = 1),
      plot.filename = file.path(path.folder, "mad.markers.plot")
    )
    if (interactive.filter) print(mad.markers.plot)
    if (verbose) cli::cli_progress_update()
  }
  if (verbose) cli::cli_progress_done()


  if (verbose) message("MAC range (calibrated with count): [", mac.min, " - ", mac.max, "]")
  if (verbose) message("MAF range (calibrated with count): [", maf.min, " - ", maf.max, "]")

  if (rlang::has_name(mac.data, "MAF_GLOBAL_DEPTH_CORR")) {
    maf.min <- format(round(mac.stats$MIN[mac.stats$GROUP == "MAF_GLOBAL_DEPTH_CORR"], 5), scientific = FALSE)
    maf.max <- format(round(mac.stats$MAX[mac.stats$GROUP == "MAF_GLOBAL_DEPTH_CORR"], 5), scientific = FALSE)
    if (verbose) message("MAF range (calibrated with depth): [", maf.min, " - ", maf.max, "]")
  }
}

#' @title compute_maf
#' @description Compute MAF
#' @rdname compute_maf
#' @keywords internal
#' @export
compute_maf <- carrier::crate(function(x, biallelic) {
  `%>%` <- magrittr::`%>%`
  `%<>%` <- magrittr::`%<>%`

  if (rlang::has_name(x, "ALT_DOSAGE") && biallelic) {
    x %<>%
      dplyr::group_by(MARKERS, POP_ID) %>%
      dplyr::summarise(
        NN = as.numeric(2 * n()),
        PP = as.numeric(2 * length(ALT_DOSAGE[ALT_DOSAGE == 0])),
        PQ = as.numeric(length(ALT_DOSAGE[ALT_DOSAGE == 1])),
        QQ = as.numeric(2 * length(ALT_DOSAGE[ALT_DOSAGE == 2]))
      ) %>%
      # need this step because seen cases where the minor allele is not minor
      dplyr::mutate(
        PP = PP + PQ,
        QQ = QQ + PQ,
        PQ = NULL) %>%
      dplyr::group_by(MARKERS) %>%
      dplyr::mutate(
        NN_G = sum(NN),
        PP_G = sum(PP),
        QQ_G = sum(QQ)) %>%
      dplyr::group_by(MARKERS, POP_ID) %>%
      dplyr::mutate(
        ALT = dplyr::if_else(PP_G < QQ_G, PP, QQ),
        MAF_LOCAL = (ALT / NN),
        PP = NULL,
        # QQ = NULL,
        NN = NULL) %>%
      dplyr::group_by(MARKERS) %>%
      dplyr::mutate(
        ALT = dplyr::if_else(PP_G < QQ_G, PP_G, QQ_G),
        MAF_GLOBAL = (ALT / NN_G),
        ALT = NULL,
        PP_G = NULL,
        # QQ_G = NULL,
        NN_G = NULL) %>%
      dplyr::ungroup(.) %>%
      dplyr::rename(ALT_LOCAL = QQ, ALT_GLOBAL = QQ_G)
  } else {
    if (!rlang::has_name(x, "GT_VCF_NUC")) {
      x %<>%
        dplyr::select(MARKERS,POP_ID, INDIVIDUALS, GT) %>%
        dplyr::mutate(
          A1 = stringi::stri_sub(GT, 1, 3),
          A2 = stringi::stri_sub(GT, 4,6),
          GT = NULL
        ) %>%
        tgbase::trans_long(
          x = .,
          cols = c("POP_ID", "INDIVIDUALS", "MARKERS"),
          names_to = "ALLELES",
          values_to = "GT"
        )

      maf.local <- x %>%
        dplyr::group_by(MARKERS, POP_ID, GT) %>%
        dplyr::tally(.) %>%
        dplyr::ungroup(.) %>%
        tidyr::complete(data = ., POP_ID, tidyr::nesting(MARKERS, GT), fill = list(n = 0)) %>%
        dplyr::group_by(MARKERS, POP_ID) %>%
        dplyr::mutate(n.al.tot = sum(n)) %>%
        dplyr::filter(n == min(n)) %>%
        dplyr::distinct(MARKERS, .keep_all = TRUE) %>%
        dplyr::summarise(MAF_LOCAL = n / n.al.tot, ALT_LOCAL = n, .groups = "drop") %>%
        dplyr::select(MARKERS, POP_ID, MAF_LOCAL, ALT_LOCAL)

      x %<>%
        dplyr::group_by(MARKERS, GT) %>%
        dplyr::tally(.) %>%
        dplyr::group_by(MARKERS) %>%
        dplyr::mutate(n.al.tot = sum(n)) %>%
        dplyr::filter(n == min(n)) %>%
        dplyr::distinct(MARKERS, .keep_all = TRUE) %>%
        dplyr::summarise(MAF_GLOBAL = n / n.al.tot, ALT_GLOBAL = n, .groups = "drop") %>%
        dplyr::select(MARKERS, MAF_GLOBAL, ALT_GLOBAL) %>%
        dplyr::left_join(maf.local, by = c("MARKERS")) %>%
        dplyr::select(MARKERS, POP_ID, MAF_LOCAL, ALT_LOCAL, MAF_GLOBAL, ALT_GLOBAL)
      maf.local <- NULL
    } else {
      x %<>%
        dplyr::select(MARKERS, POP_ID, INDIVIDUALS, GT_VCF_NUC) %>%
        tidyr::separate(
          data = .,
          col = GT_VCF_NUC, into = c("A1", "A2"),
          sep = "/",
          extra = "drop", remove = TRUE
        ) %>%
        tgbase::trans_long(
          x = .,
          cols = tidyselect::any_of(c("MARKERS", "INDIVIDUALS", "POP_ID")),
          names_to = "ALLELE_GROUP",
          values_to = "HAPLOTYPES"
        ) %>%
        dplyr::select(-ALLELE_GROUP) %>%
        dplyr::group_by(MARKERS, HAPLOTYPES, POP_ID) %>%
        dplyr::tally(.) %>%
        dplyr::ungroup(.) %>%
        tidyr::complete(data = ., POP_ID, tidyr::nesting(MARKERS, HAPLOTYPES), fill = list(n = 0)) %>%
        dplyr::group_by(MARKERS, POP_ID) %>%
        dplyr::mutate(N_LOCAL = sum(n)) %>%
        dplyr::group_by(MARKERS) %>%
        dplyr::mutate(N_GLOBAL = sum(n)) %>%
        dplyr::arrange(MARKERS, POP_ID) %>%
        dplyr::group_by(MARKERS, POP_ID, HAPLOTYPES) %>%
        dplyr::mutate(MAF_LOCAL = n / N_LOCAL) %>%
        dplyr::group_by(MARKERS, HAPLOTYPES) %>%
        dplyr::mutate(
          ALT_GLOBAL = sum(n),
          MAF_GLOBAL = ALT_GLOBAL / N_GLOBAL,
          N_LOCAL = NULL,
          N_GLOBAL = NULL
        ) %>%
        dplyr::rename(ALT_LOCAL = n) %>%
        dplyr::ungroup(.)

      ref.info <- dplyr::distinct(x, MARKERS, HAPLOTYPES, MAF_GLOBAL) %>%
        dplyr::group_by(MARKERS) %>%
        dplyr::filter(MAF_GLOBAL == max(MAF_GLOBAL)) %>%
        dplyr::distinct(MARKERS, .keep_all = TRUE) %>%
        dplyr::ungroup(.) %>%
        dplyr::mutate(REF = rep("REF", n()), MAF_GLOBAL = NULL) %>%
        dplyr::bind_rows(
          dplyr::distinct(x, MARKERS, HAPLOTYPES, MAF_GLOBAL) %>%
            dplyr::group_by(MARKERS) %>%
            dplyr::filter(MAF_GLOBAL == min(MAF_GLOBAL)) %>%
            dplyr::distinct(MARKERS, .keep_all = TRUE) %>%
            dplyr::ungroup(.) %>%
            dplyr::mutate(REF = rep("MAF", n()), MAF_GLOBAL = NULL)
        )

      x %<>% dplyr::left_join(ref.info, by = c("MARKERS", "HAPLOTYPES")) %>%
        dplyr::mutate(REF = stringi::stri_replace_na(REF, replacement = "ALT"))
      ref.info <- NULL
    }
  }
  return(x)
})#End compute_maf

#' @title minor_allele_stats
#' @description Generate Minor Allele necessary statistics
#' @rdname minor_allele_stats
#' @export
#' @keywords internal
minor_allele_stats <- function(
    data,
    calibrate.alleles = c("count", "depth", "ancestral"),
    keep.biallelic = TRUE,
    blacklist.markers = NULL,
    markers.meta = NULL,
    path.folder = NULL,
    parallel.core = parallel::detectCores() - 1,
    verbose = TRUE
) {
  if (verbose) cli::cli_progress_step("Calculating Minor Allele statistics", spinner = TRUE)
  n.inversion.count <- NULL
  n.inversion.depth <- NULL

  data.type <- genometranslator::detect_genomic_format(data) # gds or tbl_df

  # required stuff -------------------------------------------------------------
  if (data.type == "tbl_df") {
    if (rlang::has_name(data, "ALT_DOSAGE")) {
      data %<>% dplyr::filter(!is.na(ALT_DOSAGE))
    } else {
      data %<>% dplyr::filter(GT != "000000")
    }

    markers.meta <- dplyr::distinct(data, MARKERS)
    if (!is.null(blacklist.markers)) {
      markers.meta %<>% dplyr::filter(!MARKERS %in% blacklist.markers$MARKERS)
    }
    n.markers <- nrow(markers.meta)
    markers.meta <- NULL

    if (n.markers > 30000) {
      mac.data <- tgbase::parallel_map(
        .x = data,
        .f = ma_one,
        flat.future = "dfr",
        split.vec = TRUE,
        split.with = "MARKERS",
        split.chunks = 10L,
        parallel.core = parallel.core,
        forking = TRUE
      )
    } else {
      mac.data <- ma_one(x = data)
    }
    mac.data %<>% dplyr::arrange(MARKERS)
  }# End tibble

  # GDS
  if (data.type == "SeqVarGDSClass") {

    if (is.null(markers.meta)) {
      markers.meta <- genometranslator::extract_markers_metadata(
        gds = data, markers.meta.select = c("VARIANT_ID", "MARKERS"),
        whitelist = TRUE
      )
    }
    if (rlang::has_name(markers.meta, "FILTERS")) {
      markers.meta <- dplyr::filter(markers.meta, FILTERS == "whitelist")
    }
    variant.id <- SeqArray::seqGetData(data, "variant.id")
    row.id <- match(variant.id, markers.meta$VARIANT_ID)
    if (anyNA(row.id) || anyDuplicated(markers.meta$VARIANT_ID)) {
      rlang::abort("The active GDS variants must match unique marker metadata IDs.")
    }
    mac.data <- markers.meta[row.id, intersect(c("VARIANT_ID", "MARKERS"),
                                              names(markers.meta)), drop = FALSE]
    if (!is.null(blacklist.markers)) {
      mac.data <- dplyr::filter(mac.data, !MARKERS %in% blacklist.markers$MARKERS)
      SeqArray::seqSetFilter(
        data, variant.id = mac.data$VARIANT_ID, action = "intersect", verbose = FALSE
      )
    }
    # keep the numbers of markers
    n.markers <- nrow(mac.data)
    if (verbose) cli::cli_progress_update()

    # calibration of alleles ---------------------------------------------------
    if (verbose) cli::cli_progress_update(status = "calibration of alleles")
    ad <- NULL

    if (calibrate.alleles == "depth") {
      # check if AD is available...
      ad <- genometranslator::check_coverage(
        gds = data,
        stacks.haplo.check = TRUE,
        genotypes.metadata.check = TRUE,
        dart.check = TRUE
      )
      if ("AD" %in% ad) {
        # get the read depth for each alleles
        calibrate.alleles <- "depth"
        ad <- genometranslator::extract_coverage(
          gds = data,
          individuals = FALSE,
          markers = TRUE,
          coverage = FALSE,
          allele.coverage = TRUE,
          coverage.stats = "sum",
          subsample.info = 1,
          verbose = FALSE,
          parallel.core = parallel.core
        ) %$%
          m.info
      } else {
        calibrate.alleles <- "count"
        if (verbose) cli::cli_progress_update(status = "depth info not available, switching to count")
        # cli::cli_alert_info("depth info not available, switching to count")
      }
    }
    if (verbose) cli::cli_progress_update()

    # extract the allele count from GDS
    ac <- SeqArray::seqAlleleCount(
      gdsfile = data,
      ref.allele = NULL,
      parallel = parallel.core)

    if (verbose) cli::cli_progress_update()

    # Both SeqArray results follow the selected variant order.
    if (length(ac) != nrow(mac.data) ||
        (!is.null(ad) && nrow(ad) != nrow(mac.data))) {
      rlang::abort("Allele counts or depths did not match the active GDS variants.")
    }

    # number of alleles per variant
    n.alleles <- purrr::map_int(.x = ac, .f = length)

    # check the number of alt alleles
    n.al.max <- max(n.alleles, na.rm = TRUE)

    # max number of ALT
    n.col.ac <- n.al.max - 1L

    alt.col.names <- paste0("ALT_COUNT_", seq_len(n.col.ac))

    # longer and superseded
    # mac.data %<>%
    #   dplyr::bind_cols(
    #     tibble::as_tibble_col(x = n.alleles, column_name = "ALT_N"),
    #     purrr::map(.x = ac, .f = tibble::as_tibble_row, .name_repair = "universal_quiet") %>%
    #       purrr::list_rbind() %>%
    #       dplyr::rename_with(~ c("REF_COUNT", alt.col.names))
    #   ) %>%
    #   dplyr::mutate(
    #     ALT_COUNT = sum(dplyr::across(dplyr::all_of(alt.col.names)), na.rm = TRUE),
    #     .by = VARIANT_ID,
    #     .after = "REF_COUNT"
    #   )

    pad_ac <- function(x, n) {
      length(x) <- n
      x
    }

    ac %<>%
      lapply(X = ., FUN = pad_ac, n = n.al.max) %>%
      unlist(x = ., use.names = FALSE) %>%
      matrix(
        data = .,
        ncol = n.al.max,
        byrow = TRUE
      ) %>%
      tibble::as_tibble(.name_repair = "universal_quiet") %>%
      dplyr::rename_with(~ c("REF_COUNT", alt.col.names))
    if (verbose) cli::cli_progress_update()


    mac.data %<>%
      dplyr::bind_cols(
        tibble::as_tibble_col(x = n.alleles, column_name = "ALT_N"),
        ac
      ) %>%
      dplyr::mutate(
        ALT_COUNT = sum(dplyr::across(dplyr::all_of(alt.col.names)), na.rm = TRUE),
        .by = VARIANT_ID,
        .after = "REF_COUNT"
      )

    n.alleles <- ac <- n.col.ac <- alt.col.names <- pad_ac <- NULL
    if (verbose) cli::cli_progress_update()

    # Add depth info
    if (calibrate.alleles == "depth") {
      mac.data %<>% dplyr::bind_cols(ad)
      ad <- NULL
    }

    # when more than 2 alternate alleles...

    bl.multi.al <- NULL # default
    if (n.al.max > 2) {
      # wanted.info <- c("VARIANT_ID", "CHROM", "LOCUS", "POS", "MARKERS", "REF", "ALT", "N_ALLELES")

      bl.multi.al <- mac.data %>%
        dplyr::filter(ALT_N > 2L) %>%
        dplyr::mutate(FILTERS = "filter.ma")

      multi.al.alert <- "Caution: more than 2 alleles detected and kept in {nrow(bl.multi.al)} SNP"
      if (keep.biallelic) {
        mac.data %<>%
          dplyr::filter(ALT_N <= 2L) %>%
          dplyr::select(-dplyr::starts_with("ALT_COUNT_"))
        multi.al.alert <- "Note: {nrow(bl.multi.al)} multi-allelic SNPs were blacklisted from dataset"
      }
      if (verbose) cli::cli_progress_update()
    }


    # calibrate ----------------------------------------------------------------
    # monomorphic marker check
    bl.mono <- dplyr::filter(.data = mac.data, REF_COUNT == 0) %>%
      dplyr::mutate(FILTERS = "filter.ma")

    if (nrow(bl.mono) > 0) {
      mac.data %<>% dplyr::filter(REF_COUNT != 0)
      mono.alert <- "Number of monomorphic markers detected: {nrow(bl.mono)}"
    } else {
      bl.mono <- NULL
    }


    if (calibrate.alleles == "ancestral") {
      mac.data %<>%
        dplyr::mutate(
          TOTAL_COUNT = ALT_COUNT + REF_COUNT,
          MAF_GLOBAL = ALT_COUNT / TOTAL_COUNT,
          TOTAL_COUNT = NULL,
          REF_COUNT = NULL
        ) %>%
        dplyr::rename(MAC_GLOBAL = ALT_COUNT)
      if (verbose) cli::cli_progress_update()
    }

    if (calibrate.alleles != "ancestral") {
      # Report number of inversion based on count
      n.inversion.count <- dplyr::select(mac.data, ALT_COUNT, REF_COUNT) %>%
        dplyr::filter(ALT_COUNT >= REF_COUNT) %>%
        nrow()

      if (calibrate.alleles == "depth") {
        n.inversion.depth <- dplyr::select(mac.data, ALT_DEPTH_TOTAL, REF_DEPTH_TOTAL) %>%
          dplyr::filter(ALT_DEPTH_TOTAL >= REF_DEPTH_TOTAL) %>%
          nrow()
      }

      # NOTE: report tibble of mac based on original mac / maf ?
      mac.data %<>%
        dplyr::mutate(
          INVERSION = NULL,
          MAC_GLOBAL_CORR = dplyr::if_else(ALT_COUNT < REF_COUNT, ALT_COUNT, REF_COUNT),
          TOTAL_COUNT = ALT_COUNT + REF_COUNT, # doesnt change
          MAF_GLOBAL = ALT_COUNT / TOTAL_COUNT,
          MAF_GLOBAL_COUNT_CORR = MAC_GLOBAL_CORR / TOTAL_COUNT,
          TOTAL_COUNT = NULL,
          REF_COUNT = NULL
        ) %>%
        dplyr::rename(MAC_GLOBAL = ALT_COUNT)

      if (calibrate.alleles == "depth") {
        mac.data %<>%
          dplyr::mutate(
            MAD_GLOBAL_CORR = dplyr::if_else(ALT_DEPTH_TOTAL < REF_DEPTH_TOTAL, ALT_DEPTH_TOTAL, REF_DEPTH_TOTAL),
            MAF_GLOBAL_DEPTH_CORR = MAD_GLOBAL_CORR / (ALT_DEPTH_TOTAL + REF_DEPTH_TOTAL),
            REF_DEPTH_TOTAL = NULL
          ) %>%
          dplyr::rename(MAD_GLOBAL = ALT_DEPTH_TOTAL) %>%
          dplyr::relocate(MAC_GLOBAL, MAC_GLOBAL_CORR, MAD_GLOBAL, MAD_GLOBAL_CORR, MAF_GLOBAL, MAF_GLOBAL_COUNT_CORR, MAF_GLOBAL_DEPTH_CORR, .after = tidyselect::last_col())
        if (verbose) cli::cli_progress_update()
      }
    }
  } # END GDS

  if (verbose) cli::cli_progress_done()

  # alert:
  if (!is.null(bl.mono)) {
    if (verbose) cli::cli_alert_info(mono.alert)
    tgbase::write_tgbase_tsv(
      data = bl.mono,
      path.folder = path.folder,
      filename = "blacklist_monomorphic_markers",
      date = TRUE,
      internal = FALSE,
      write.message = "standard",
      verbose = verbose
    )
  }
  if (!is.null(bl.multi.al)) {
    if (verbose) cli::cli_alert_info(multi.al.alert)
    tgbase::write_tgbase_tsv(
      data = bl.multi.al,
      path.folder = path.folder,
      filename = "blacklist_markers_multi_allelic",
      date = TRUE,
      internal = FALSE,
      write.message = "standard",
      verbose = verbose
    )
  }

  # Report number of inversion based on depth
  if (!is.null(n.inversion.count) && n.inversion.count > 0) {
    if (verbose) message("Calibration information")
    if (verbose) message("Number of REF/ALT inversions based on count: ", n.inversion.count)
  }
  if (!is.null(n.inversion.depth) && n.inversion.depth > 0) {
    if (verbose) message("Number of REF/ALT inversions based on read depth: ", n.inversion.depth)
  }

  return(res = list(n.markers = n.markers, mac.data = mac.data, bl.multi.al = bl.multi.al, bl.mono = bl.mono))
}#End minor_allele_stats

#' @title ma_one
#' @description mac without parallel
#' @rdname ma_one
#' @keywords internal
#' @export
ma_one <- carrier::crate(function(x) {
  `%>%` <- magrittr::`%>%`
  `%<>%` <- magrittr::`%<>%`

  skip <- FALSE

  # ALT_DOSAGE
  if (rlang::has_name(x, "ALT_DOSAGE")) {
    mac.data <- x %>%
      dplyr::select(MARKERS, INDIVIDUALS, ALT_DOSAGE) %>%
      dplyr::group_by(MARKERS) %>%
      dplyr::summarise(
        PP = as.numeric(2 * length(ALT_DOSAGE[ALT_DOSAGE == 0])),
        PQ = as.numeric(length(ALT_DOSAGE[ALT_DOSAGE == 1])),
        QQ = as.numeric(2 * length(ALT_DOSAGE[ALT_DOSAGE == 2])),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        PP = PP + PQ,
        QQ = QQ + PQ,
        PQ = NULL,
        MAC_GLOBAL = dplyr::if_else(PP < QQ, PP, QQ),
        PP = NULL, QQ = NULL)
    skip <- TRUE
  }

  # GT
  if (skip && rlang::has_name(x, "GT")) {
    mac.data <- x %>%
      dplyr::select(MARKERS, INDIVIDUALS, GT) %>%
      genometranslator::separate_gt(x = ., gt = "GT", gather = TRUE, exclude = c("MARKERS", "INDIVIDUALS"), split.chunks = 1L) %>%
      dplyr::count(MARKERS, ALLELES) %>%
      dplyr::group_by(MARKERS) %>%
      dplyr::filter(n == min(n)) %>%
      dplyr::distinct(MARKERS, .keep_all = TRUE) %>%
      dplyr::summarise(MAC_GLOBAL = n, .groups = "drop") %>%
      dplyr::select(MARKERS, MAC_GLOBAL)
  }
  mac.data$MAC_GLOBAL %<>% as.integer(.)
  return(mac.data)
})#End ma_one
