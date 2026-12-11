#' Estimate nucleotide diversity
#'
#' Estimate nucleotide diversity (\eqn{\pi}{pi}), the mean number of nucleotide
#' differences per site between two chromosome copies sampled from the same
#' group. Estimates are calculated within each stratum and in the pooled sample,
#' across the active genomic data structure (GDS) selection, linkage groups,
#' or fixed genomic windows.
#'
#' @details
#' **Within-group comparisons**
#'
#' For one group at site \eqn{s}, let \eqn{r_s}{r[s]} and \eqn{a_s}{a[s]} be
#' the reference and alternate allele counts, and let \eqn{n_s = r_s + a_s}{
#' n[s] = r[s] + a[s]} be the number of called chromosome copies. A called
#' diploid genotype contributes two copies. If its genotype is missing,
#' both copies are omitted. The counts of differing and comparable unordered
#' pairs are
#' \deqn{D_s = r_s a_s,\qquad C_s = \frac{n_s(n_s - 1)}{2}.}{
#'   D[s] = r[s] * a[s] and C[s] = n[s] * (n[s] - 1) / 2.}
#' When \eqn{C_s > 0}{C[s] > 0}, the site estimate is
#' \deqn{\hat{\pi}_s = \frac{D_s}{C_s}
#'   = \frac{n_s}{n_s - 1}\,2p_s(1 - p_s), \qquad p_s = \frac{a_s}{n_s}.}{
#'   pi_hat[s] = D[s] / C[s] = (n[s] / (n[s] - 1)) * 2 * p[s] * (1 - p[s]),
#'   where p[s] = a[s] / n[s].}
#' The factor \eqn{n_s/(n_s - 1)}{n[s] / (n[s] - 1)} accounts for drawing
#' two distinct chromosome copies (Nei, 1987, equation 10.5).
#'
#' **All-sites estimate (`all.sites = TRUE`)**
#'
#' For a set of sites \eqn{W}, the function combines pair counts as in pixy
#' (Korunes and Samuk, 2021, and the 2022 corrigendum).
#' \deqn{\hat{\pi}_W = \frac{\sum_{s \in W} D_s}{\sum_{s \in W} C_s}.}{
#'   pi_hat[W] = sum(D[s]) / sum(C[s]) over sites s in W.}
#' Sites with more observed chromosome pairs carry more weight. An explicit
#' callable invariant site adds zero differences and a positive number of
#' comparisons. A window with zero comparisons returns `NA`. Keep rare
#' variants and callable invariant sites in the analysis selection.
#'
#' **Variant-panel and supplied-denominator estimates**
#'
#' With `all.sites = FALSE`, the default `scale = "per_variant"` gives each
#' retained marker record with calls in the group equal weight. For that set of
#' marker records \eqn{V}, the estimate is
#' \deqn{\hat{\pi}_{\mathrm{panel}} = \frac{\sum_{s \in V}\hat{\pi}_s}{|V|}.}{
#'   pi_hat_panel = sum(pi_hat[s]) / number of called marker records in V.}
#' With `scale = "per_base"` and a supplied `callable.bases`, the legacy
#' estimator divides this same sum by the independently established number of
#' callable bases on the matching target. The marker-panel calculations apply
#' the finite-sample correction to expected heterozygosity from
#' [summarise_genomic_data()].
#'
#' Physical windows start at position 1 and have inclusive endpoints. Empty
#' windows are retained. The final window ends at the declared contig length
#' when available, or at the last active site. Contig lengths define window
#' geometry only. With reduced-representation data the estimate is per callable
#' base within the retained loci.
#'
#' @param data A genomic data structure (GDS) filepath or open
#'   `SeqVarGDSClass` object.
#' @param strata Optional metadata containing `INDIVIDUALS` and `group.column`.
#' @param group.column Metadata column defining strata.
#' @param scale Either `"per_variant"` (default) or `"per_base"`.
#'   Enabling `all.sites` selects `"per_base"` when `scale` is omitted.
#' @param callable.bases Positive callable-base denominator for a legacy
#'   `"per_base"` analysis. A scalar applies to all groups. A named vector
#'   can provide group-specific denominators, including the pooled group
#'   `OVERALL`. With `all.sites = TRUE`, the denominator is counted directly.
#' @param chunk.size Number of site records read at a time.
#' @param write.files Write result tables and a plot.
#' @param verbose Display progress and summary messages.
#' @param all.sites Use observed chromosome-pair counts from diploid biallelic
#'   single-nucleotide variants and explicit invariant nucleotide records.
#'   Requires invariant records in the active selection and one record per
#'   genomic position. Default: `FALSE`.
#' @param linkage.group Return a summary by chromosome or linkage group.
#'   Enabled automatically when `window.size` is supplied. Default: `FALSE`.
#' @param window.size Width in base pairs for fixed, non-overlapping windows.
#'   Default: `NULL`. For per-base window or linkage-group estimates, use
#'   `all.sites = TRUE`.
#' @param ... Common arguments: `path.folder` and `internal`.
#' @return A `pi` object containing `marker.statistics`,
#' `population.statistics`, `individual.statistics`, `plot`, and output
#' information. Spatial summaries are returned in `linkage.group.statistics`
#' and `window.statistics` when requested. In all-sites mode
#' `COUNT_DIFFERENCES` and `COUNT_COMPARISONS` are the raw pair counts,
#' `N_CALLABLE_BASES` counts sites with at least one comparison, and
#' `N_VARIABLE_SITES` counts sites with an observed difference within the group.
#' Individual heterozygosity is the fraction of called records that are
#' heterozygous in the corresponding input mode.
#' @references Nei M, Li WH (1979). Mathematical model for studying genetic
#' variation in terms of restriction endonucleases.
#' *Proceedings of the National Academy of Sciences*, 76, 5269-5273.
#' \doi{10.1073/pnas.76.10.5269}.
#'
#' Nei M (1987). *Molecular Evolutionary Genetics*.
#' Columbia University Press. Equation 10.5.
#'
#' Korunes KL, Samuk K (2021). pixy: Unbiased estimation of nucleotide
#' diversity and divergence in the presence of missing data.
#' *Molecular Ecology Resources*, 21, 1359-1368.
#' \doi{10.1111/1755-0998.13326}.
#'
#' Corrigendum (2022). *Molecular Ecology Resources*, 22, 1228-1229.
#' \doi{10.1111/1755-0998.13571}.
#' @author Thierry Gosselin \email{thierrygosselin@@icloud.com}
#' @export
#' @examples
#' \dontrun{
#' diversity <- radr::pi("study.gds", strata = "sample_metadata.tsv")
#'
#' gds <- genometranslator::read_vcf(
#'   "populations.all.vcf", all.sites = TRUE, filter.haplotype.format = FALSE
#' )
#' diversity <- radr::pi(
#'   gds, strata = "sample_metadata.tsv", all.sites = TRUE,
#'   window.size = 50000L, write.files = FALSE
#' )
#' diversity$linkage.group.statistics
#' diversity$window.statistics
#' SeqArray::seqClose(gds)
#' }
pi <- function(
    data, strata = NULL, group.column = "STRATA",
    scale = c("per_variant", "per_base"), callable.bases = NULL,
    chunk.size = 2000L, write.files = TRUE, verbose = TRUE,
    all.sites = FALSE, linkage.group = FALSE, window.size = NULL, ...
) {
  .paralog_check_flag(all.sites, "all.sites")
  .paralog_check_flag(linkage.group, "linkage.group")
  chunk.size <- .paralog_check_count(chunk.size, "chunk.size", 1L)
  if (!is.null(window.size)) {
    window.size <- .paralog_check_count(window.size, "window.size", 1L)
    linkage.group <- TRUE
  }
  scale <- if (all.sites && missing(scale)) "per_base" else match.arg(scale)
  if (all.sites && (scale != "per_base" || !is.null(callable.bases))) {
    rlang::abort(
      '`all.sites = TRUE` estimates per-base diversity directly from calls. Omit `callable.bases` and use `scale = "per_base"`.'
    )
  }
  if (!all.sites && scale == "per_base" && linkage.group) {
    rlang::abort("Per-base linkage-group or window summaries require `all.sites = TRUE`.")
  }
  if (!all.sites && scale == "per_base" &&
      (!is.numeric(callable.bases) || !length(callable.bases) ||
       any(!is.finite(callable.bases)) || any(callable.bases <= 0))) {
    rlang::abort(
      '`callable.bases` must be positive when `scale = "per_base"`.'
    )
  }
  context <- .analysis_gds_start(data, "pi", write.files, verbose, ...)
  on.exit(.analysis_gds_finish(context), add = TRUE)
  gds <- context$gds
  meta <- .analysis_metadata(gds, strata, group.column, TRUE)
  site <- if (all.sites || linkage.group) .pi_site_coordinates(gds)
  statistics <- if (all.sites) {
    .pi_all_sites(gds, site, meta, chunk.size)
  } else {
    .pi_variant_panel(gds, meta, group.column, chunk.size, context$path.folder)
  }
  marker <- statistics$marker
  if (all.sites) {
    population <- .pi_region_summary(marker, all.sites = TRUE)
  } else {
    population <- .pi_panel_summary(marker, scale, callable.bases)
  }
  spatial <- if (linkage.group) {
    .pi_spatial_summary(gds, site, marker, population, window.size, all.sites)
  }
  individual <- dplyr::left_join(
    statistics$individual,
    meta$metadata[, c("INDIVIDUALS", group.column), drop = FALSE],
    by = "INDIVIDUALS"
  )
  plot <- ggplot2::ggplot(
    dplyr::filter(population, .data$GROUP != "OVERALL"),
    ggplot2::aes(x = .data$GROUP, y = .data$PI)
  ) +
    ggplot2::geom_col(fill = "steelblue") +
    ggplot2::theme_bw() +
    ggplot2::labs(x = group.column, y = paste0("Pi (", scale, ")"))
  output.files <- character()
  if (write.files) {
    tables <- c(list(
      pi_marker_statistics = marker, pi_population_statistics = population,
      individual_heterozygosity = individual
    ), spatial)
    output.files <- file.path(context$path.folder, paste0(names(tables), ".tsv"))
    for (i in seq_along(tables)) {
      readr::write_tsv(tables[[i]], output.files[[i]], na = "NA")
    }
    plot.file <- file.path(context$path.folder, "pi_by_stratum.png")
    ggplot2::ggsave(plot.file, plot, width = 8, height = 5, dpi = 300)
    output.files <- c(output.files, plot.file)
  }
  if (verbose) .summary_message("Nucleotide diversity groups: ", nrow(population), ".")
  restored <- .analysis_gds_restore(context)
  out <- list(
    marker.statistics = marker, population.statistics = population,
    individual.statistics = individual, plot = plot,
    path.folder = context$path.folder,
    output.files = tibble::tibble(files = output.files),
    active.selection.restored = restored
  )
  if (linkage.group) {
    out$linkage.group.statistics <- spatial$pi_linkage_group_statistics
  }
  if (!is.null(window.size)) out$window.statistics <- spatial$pi_window_statistics
  structure(out, class = c("pi", "list"))
}

.pi_variant_panel <- function(gds, meta, group.column, chunk.size, path.folder) {
  summary <- summarise_genomic_data(
    gds, strata = meta$metadata, group.column = group.column,
    by.strata = TRUE, chunk.size = chunk.size, write.files = FALSE,
    verbose = FALSE, internal = TRUE, path.folder = path.folder
  )
  marker <- summary$stratum.statistics |>
    dplyr::mutate(
      PAIRWISE_DIFFERENCE = dplyr::if_else(
        .data$NUMBER_CALLED > 0,
        .data$EXPECTED_HETEROZYGOSITY *
          (2 * .data$NUMBER_CALLED) / (2 * .data$NUMBER_CALLED - 1),
        NA_real_
      )
    )
  variant.id <- SeqArray::seqGetData(gds, "variant.id")
  chunks <- split(seq_along(variant.id), ceiling(seq_along(variant.id) / chunk.size))
  individual.parts <- lapply(chunks, function(index) {
    dosage <- .sex_get_dosage(gds, variant.id[index], meta$sample.id)
    tibble::tibble(
      INDIVIDUALS = meta$sample.id,
      CALLED = rowSums(!is.na(dosage)),
      HETEROZYGOUS = rowSums(dosage == 1, na.rm = TRUE)
    )
  })
  individual <- dplyr::bind_rows(individual.parts) |>
    dplyr::group_by(.data$INDIVIDUALS) |>
    dplyr::summarise(
      NUMBER_CALLED = sum(.data$CALLED),
      NUMBER_HETEROZYGOUS = sum(.data$HETEROZYGOUS),
      INDIVIDUAL_HETEROZYGOSITY = .data$NUMBER_HETEROZYGOUS /
        .data$NUMBER_CALLED,
      .groups = "drop"
    )
  list(marker = marker, individual = individual)
}

.pi_panel_summary <- function(marker, scale, callable.bases) {
  population <- marker |>
    dplyr::group_by(.data$GROUP) |>
    dplyr::summarise(
      N_SAMPLES = max(.data$N_SAMPLES),
      N_VARIANTS = dplyr::n(),
      N_CALLED_VARIANTS = sum(.data$NUMBER_CALLED > 0),
      SUM_PAIRWISE_DIFFERENCES = sum(
        .data$PAIRWISE_DIFFERENCE, na.rm = TRUE
      ),
      .groups = "drop"
    )
  if (scale == "per_variant") {
    population <- population |>
      dplyr::mutate(
        DENOMINATOR = .data$N_CALLED_VARIANTS,
        PI = .data$SUM_PAIRWISE_DIFFERENCES / .data$DENOMINATOR,
        SCALE = "per_variant"
      )
  } else {
    denominator <- .pi_denominator(callable.bases, population$GROUP)
    population <- population |>
      dplyr::mutate(
        DENOMINATOR = denominator,
        PI = .data$SUM_PAIRWISE_DIFFERENCES / .data$DENOMINATOR,
        SCALE = "per_base"
      )
  }

  population
}

.pi_denominator <- function(callable.bases, groups) {
  if (length(callable.bases) == 1L) return(rep(callable.bases, length(groups)))
  if (is.null(names(callable.bases)) || !all(groups %in% names(callable.bases))) {
    rlang::abort(
      "Group-specific `callable.bases` must be named for every output group."
    )
  }
  as.numeric(callable.bases[groups])
}

.pi_site_coordinates <- function(gds) {
  tibble::tibble(
    VARIANT_ID = SeqArray::seqGetData(gds, "variant.id"),
    CHROM = as.character(SeqArray::seqGetData(gds, "chromosome")),
    POS = as.numeric(SeqArray::seqGetData(gds, "position"))
  )
}

.pi_check_coordinates <- function(site, positions = TRUE) {
  if (anyNA(site$CHROM) || any(!nzchar(trimws(site$CHROM)))) {
    rlang::abort("The active sites need chromosome or linkage-group identifiers.")
  }
  if (positions &&
      any(!is.finite(site$POS) | site$POS < 1 | site$POS != floor(site$POS))) {
    rlang::abort("The active sites need positive, whole-number genomic positions.")
  }
}

.pi_all_sites <- function(gds, site, meta, chunk.size) {
  .pi_check_coordinates(site)
  if (!nrow(site)) rlang::abort("The active GDS selection contains no site records.")
  if (anyDuplicated(site[c("CHROM", "POS")])) {
    rlang::abort("All-sites diversity requires one record per chromosome and position.")
  }
  alleles <- sub(",[.]?$", "", SeqArray::seqGetData(gds, "allele"))
  invariant <- grepl("^[ACGT]$", alleles)
  biallelic <- grepl("^[ACGT],[ACGT]$", alleles) &
    substr(alleles, 1L, 1L) != substr(alleles, 3L, 3L)
  if (any(!invariant & !biallelic)) {
    rlang::abort(paste(
      "All-sites diversity requires invariant nucleotide records and biallelic",
      "single-nucleotide variants. Exclude indels and other unsupported records."
    ))
  }
  if (!any(invariant)) {
    rlang::abort("No invariant records in the active GDS selection. Check the all-sites input.")
  }
  end.node <- gdsfmt::index.gdsn(gds, "annotation/info/END", silent = TRUE)
  if (!is.null(end.node)) {
    ends <- SeqArray::seqGetData(gds, "annotation/info/END")
    if (length(ends) == nrow(site) && any(ends > site$POS, na.rm = TRUE)) {
      rlang::abort("All-sites diversity requires site-level records. Expand reference blocks first.")
    }
  }
  .analysis_check_diploid(gds, "All-sites diversity")
  if ("OVERALL" %in% meta$groups) {
    rlang::abort("`OVERALL` is reserved for the pooled GDS summary.")
  }

  site$SITE_TYPE <- ifelse(invariant, "INVARIANT_RECORD", "SNP")
  group.indices <- c(
    list(OVERALL = seq_along(meta$sample.id)),
    split(seq_along(meta$groups), meta$groups)
  )
  chunks <- split(seq_len(nrow(site)), ceiling(seq_len(nrow(site)) / chunk.size))
  results <- vector("list", length(chunks))
  called <- heterozygous <- numeric(length(meta$sample.id))
  for (i in seq_along(chunks)) {
    index <- chunks[[i]]
    dosage <- .sex_get_dosage(gds, site$VARIANT_ID[index], meta$sample.id)
    if (any(dosage[, invariant[index], drop = FALSE] != 0, na.rm = TRUE)) {
      rlang::abort("An invariant record contains a non-reference genotype.")
    }
    called <- called + rowSums(!is.na(dosage))
    heterozygous <- heterozygous + rowSums(dosage == 1, na.rm = TRUE)
    results[[i]] <- dplyr::bind_rows(lapply(names(group.indices), function(group) {
      x <- dosage[group.indices[[group]], , drop = FALSE]
      n.called <- colSums(!is.na(x))
      alt <- colSums(x, na.rm = TRUE)
      tibble::tibble(
        site[index, ],
        GROUP = group, N_SAMPLES = nrow(x), NUMBER_CALLED = n.called,
        REF_ALLELE_COUNT = 2 * n.called - alt, ALT_ALLELE_COUNT = alt
      )
    }))
  }
  marker <- .pi_pair_counts(dplyr::bind_rows(results))
  marker$PAIRWISE_DIFFERENCE <- ifelse(
    marker$COUNT_COMPARISONS > 0,
    marker$COUNT_DIFFERENCES / marker$COUNT_COMPARISONS, NA_real_
  )
  individual <- tibble::tibble(
    INDIVIDUALS = meta$sample.id,
    NUMBER_CALLED = called,
    NUMBER_HETEROZYGOUS = heterozygous,
    INDIVIDUAL_HETEROZYGOSITY = ifelse(
      called > 0, heterozygous / called, NA_real_
    )
  )
  list(marker = marker, individual = individual)
}

.pi_pair_counts <- function(marker) {
  n <- marker$REF_ALLELE_COUNT + marker$ALT_ALLELE_COUNT
  marker$COUNT_COMPARISONS <- n * (n - 1) / 2
  marker$COUNT_DIFFERENCES <- marker$REF_ALLELE_COUNT * marker$ALT_ALLELE_COUNT
  marker
}

.pi_region_summary <- function(marker, by = character(), all.sites) {
  summary <- marker |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(by, "GROUP")))) |>
    dplyr::summarise(
      N_SAMPLES = max(.data$N_SAMPLES),
      N_SITE_RECORDS = dplyr::n(),
      N_VARIANTS = sum(.data$SITE_TYPE == "SNP"),
      N_CALLED_VARIANTS = sum(.data$SITE_TYPE == "SNP" & .data$NUMBER_CALLED > 0),
      N_CALLABLE_BASES = sum(.data$COUNT_COMPARISONS > 0),
      N_VARIABLE_SITES = sum(.data$COUNT_DIFFERENCES > 0),
      COUNT_DIFFERENCES = sum(.data$COUNT_DIFFERENCES),
      COUNT_COMPARISONS = sum(.data$COUNT_COMPARISONS),
      SUM_PAIRWISE_DIFFERENCES = sum(.data$PAIRWISE_DIFFERENCE, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      DENOMINATOR = if (all.sites) .data$COUNT_COMPARISONS else .data$N_CALLED_VARIANTS,
      PI = dplyr::if_else(
        .data$DENOMINATOR > 0,
        (if (all.sites) .data$COUNT_DIFFERENCES else .data$SUM_PAIRWISE_DIFFERENCES) /
          .data$DENOMINATOR, NA_real_
      ),
      SCALE = if (all.sites) "per_base" else "per_variant"
    )
  if (!all.sites) summary$N_CALLABLE_BASES <- NULL
  summary
}

.pi_spatial_summary <- function(gds, site, marker, population, window.size, all.sites) {
  .pi_check_coordinates(site, positions = !is.null(window.size))
  if (any(tolower(site$CHROM) %in% c(".", "denovo", "un"))) {
    rlang::abort("Spatial diversity summaries require mapped chromosomes or linkage groups.")
  }
  if (!all.sites) {
    marker <- .pi_pair_counts(dplyr::left_join(marker, site, by = "VARIANT_ID"))
    marker$SITE_TYPE <- "SNP"
  }
  tables <- list(
    pi_linkage_group_statistics = .pi_region_summary(marker, "CHROM", all.sites)
  )
  if (is.null(window.size)) return(tables)

  lengths <- .inversion_chromosome_lengths(gds, tibble::tibble(
    chromosome = site$CHROM, position = site$POS
  ))
  windows <- dplyr::bind_rows(lapply(seq_len(nrow(lengths)), function(i) {
    end <- lengths$chromosome_length_bp[[i]]
    starts <- seq(1, end, by = window.size)
    tibble::tibble(
      CHROM = lengths$chromosome[[i]],
      WINDOW_START = starts, WINDOW_END = pmin(end, starts + window.size - 1),
      LENGTH_SOURCE = lengths$length_source[[i]]
    )
  }))
  marker$WINDOW_START <- floor((marker$POS - 1) / window.size) * window.size + 1
  summary <- .pi_region_summary(marker, c("CHROM", "WINDOW_START"), all.sites)
  index <- tidyr::expand_grid(windows, population[c("GROUP", "N_SAMPLES")])
  summary <- dplyr::select(summary, -"N_SAMPLES")
  count.columns <- setdiff(
    names(summary), c("CHROM", "WINDOW_START", "GROUP", "PI", "SCALE")
  )
  tables$pi_window_statistics <- index |>
    dplyr::left_join(summary, by = c("CHROM", "WINDOW_START", "GROUP")) |>
    dplyr::mutate(
      dplyr::across(dplyr::all_of(count.columns), ~ dplyr::coalesce(.x, 0)),
      SCALE = if (all.sites) "per_base" else "per_variant"
    )
  tables
}
