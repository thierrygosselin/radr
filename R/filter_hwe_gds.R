#' Filter Hardy-Weinberg disequilibrium
#'
#' Apply two-sided exact mid-p Hardy-Weinberg tests to diploid biallelic
#' genotypes within strata. Blacklist the whole marker when departures meet
#' the specified stratum threshold. Tests are recalculated from the current
#' GDS whitelists on each run.
#'
#' Interpret departures alongside depth, allele balance, missingness, and the
#' sampling design. Population mixture, relatives, inbreeding, selection, sex
#' linkage, null alleles, paralogy, and genotyping errors can all affect HWE.
#'
#' @param data A GDS filepath or open `SeqVarGDSClass` object.
#' @param strata Optional data frame or TSV containing unique `INDIVIDUALS`
#'   and the grouping column. By default, use GDS sample metadata. Tests use
#'   samples present in both the metadata and the active GDS sample set.
#' @param group.column Metadata column defining the strata, `"STRATA"` by
#'   default. An absent grouping column triggers a warning and uses one
#'   `"POOLED"` group. Check the groups in the output before interpreting
#'   pooled or within-stratum results.
#' @param p.threshold A test counts as a departure when its adjusted p-value
#'   (or raw mid-p if `adjustment = "none"`) is at or below this cutoff.
#'   Default: `1e-4`.
#' @param strata.threshold A count of departing strata when the value is at
#'   least 1, or a fraction of the marker's eligible strata when it is strictly
#'   between 0 and 1. The default `1L` removes markers with a departure in any
#'   eligible stratum. A value of `0.75` requires departures in at least 75% of
#'   eligible strata at that marker. Set an integer equal to the number of
#'   intended strata to require a departure in every one of them.
#' @param adjustment Multiple-testing method, `"BH"` (Benjamini-Hochberg) or
#'   `"none"`. The default adjusts valid marker tests separately within each
#'   stratum. This defines the error-rate interpretation at the stratum level.
#'   The stratum threshold combines the resulting departures at the marker
#'   level.
#' @param min.samples Minimum number of active, matched samples assigned to a
#'   stratum (default `10L`). The locus-specific number of called genotypes
#'   can be smaller.
#' @param min.call.rate Minimum proportion of called genotypes at a marker
#'   within a stratum (default `0.8`).
#' @param chunk.size Number of variants read at a time.
#' @param interactive.filter If `TRUE`, write diagnostic files before asking
#'   for the p-value and stratum thresholds. The final evidence and marker
#'   decisions use the selected thresholds.
#' @param verbose Display progress and summary messages.
#' @param internal Logical. Suppress startup messages when called from another
#'   radr function.
#' @param ... Common argument `path.folder`.
#'
#' @section Which tests contribute to removal?:
#' A marker-stratum pair must meet the stratum size and call-rate requirements
#' and have both alleles represented in called genotypes. Monomorphic and
#' entirely missing pairs are ineligible. A marker with zero eligible strata
#' is retained. A globally common SNP can be monomorphic or rare
#' within a stratum. Exact tests handle sparse genotype counts, but a
#' non-significant result can reflect limited power at low counts.
#'
#' @section Choosing the grouping and removal rule:
#' Pooling strata with different allele frequencies can produce a heterozygote
#' deficit even when each stratum is at equilibrium (the Wahlund effect).
#' Pearman et al. (2022) found that different HWE rules could change estimates
#' of population structure and differentiation. Compare a panel without HWE
#' exclusions to panels with plausible within-stratum criteria, especially
#' when the grouping itself is being investigated. Assigning samples to a
#' single stratum is a pooled test. Masking genotypes in specific strata is a
#' separate scheme that changes subsequent allele counts and call rates.
#'
#' @section Evidence files:
#' `hwe_stratum_tests.tsv` records genotype counts, eligibility, mid-p,
#' adjusted p-value, and departure for each marker and stratum.
#' `hwe_filter_evidence.tsv` summarises eligible and departing strata per
#' marker, the minimum p-value on the scale used for filtering, and whether
#' the marker is removed. `hwe_sensitivity.tsv` and `hwe_sensitivity.png`
#' show how many markers meet a grid of p-value and stratum-count cutoffs.
#'
#' @return An open GDS connection. Filtering updates marker metadata in place.
#'   Use separate writable GDS copies for comparisons from the same starting
#'   panel.
#' @seealso [filter_ma()], [filter_genotyping()], [summarise_genomic_data()]
#' @references Wigginton JE, Cutler DJ, Abecasis GR (2005). A note on exact
#' tests of Hardy-Weinberg equilibrium. *AJHG*, 76, 887-893.
#' @references Graffelman J, Moreno V (2013). The mid p-value in exact tests for
#' Hardy-Weinberg equilibrium. *SAGMB*, 12, 433-448.
#' @references Pearman WS, Urban L, Alexander A (2022). Commonly used
#' Hardy-Weinberg equilibrium filtering schemes impact population structure
#' inferences using RADseq data. *Molecular Ecology Resources*, 22, 2599-2613.
#' \doi{10.1111/1755-0998.13646}
#' @author Thierry Gosselin \email{thierrygosselin@@icloud.com}
#' @export
#' @examples
#' \dontrun{
#' # Compare with a copy of the panel without HWE exclusions.
#' genome <- radr::filter_hwe(
#'   data = "genome_for_hwe.gds",
#'   strata = "sample_metadata.tsv",
#'   p.threshold = 1e-4,
#'   strata.threshold = 2L,
#'   adjustment = "BH",
#'   interactive.filter = FALSE
#' )
#' SeqArray::seqClose(genome)
#' }
filter_hwe <- function(
    data, strata = NULL, group.column = "STRATA", p.threshold = 1e-4,
    strata.threshold = 1L, adjustment = c("BH", "none"),
    min.samples = 10L, min.call.rate = 0.8, chunk.size = 2000L,
    interactive.filter = FALSE, verbose = TRUE, internal = FALSE, ...
) {
  force(data)
  adjustment <- match.arg(adjustment)
  if (!is.logical(interactive.filter) || length(interactive.filter) != 1L ||
      is.na(interactive.filter)) {
    rlang::abort("`interactive.filter` must be TRUE or FALSE.")
  }
  .paralog_check_probability(p.threshold, "p.threshold")
  .paralog_check_probability(min.call.rate, "min.call.rate")
  min.samples <- .paralog_check_count(min.samples, "min.samples", 2L)
  if (!is.numeric(strata.threshold) || length(strata.threshold) != 1L ||
      !is.finite(strata.threshold) || strata.threshold <= 0) {
    rlang::abort("`strata.threshold` must be finite and positive.")
  }
  .start <- tgbase::startup(
    package = "radr", f.name = "filter_hwe",
    verbose = isTRUE(verbose) && !isTRUE(internal)
  )
  on.exit(tgbase::teardown(.start), add = TRUE)
  dots <- rlang::dots_list(..., .homonyms = "error", .check_assign = TRUE)
  unknown <- setdiff(names(dots), "path.folder")
  if (length(unknown)) rlang::abort(paste0("Unknown argument(s): ", paste(unknown, collapse = ", "), "."))
  path.folder <- radr_folder(
    rad.folder = "filter_hwe",
    path.folder = dots$path.folder %||% getwd(), prefix.int = TRUE
  )
  opened <- .filter_gds_open(data)
  gds <- opened$gds
  genometranslator::sync_gds(gds, verbose = FALSE)
  if (!genometranslator::detect_biallelic_markers(gds)) {
    rlang::abort("HWE filtering requires active biallelic markers.")
  }
  summary <- summarise_genomic_data(
    gds, strata = strata, group.column = group.column, by.strata = TRUE,
    chunk.size = chunk.size, write.files = FALSE, verbose = FALSE,
    internal = TRUE, path.folder = path.folder
  )$stratum.statistics |>
    dplyr::filter(.data$GROUP != "OVERALL") |>
    dplyr::mutate(
      ELIGIBLE = .data$N_SAMPLES >= min.samples &
        .data$CALL_RATE >= min.call.rate &
        .data$NUMBER_CALLED > 0L &
        .data$MINOR_ALLELE_COUNT > 0
    )
  tests <- summary |>
    dplyr::group_by(.data$GROUP) |>
    dplyr::group_modify(function(.x, .y) {
      p <- rep(NA_real_, nrow(.x))
      eligible <- which(.x$ELIGIBLE)
      if (length(eligible)) {
        counts <- as.matrix(.x[eligible, c("HOM_REF", "HET", "HOM_ALT")])
        p[eligible] <- HardyWeinberg::HWExactStats(
          X = counts, plinkcode = TRUE, midp = TRUE
        )
      }
      .x$MID_P_VALUE <- p
      .x$ADJUSTED_P_VALUE <- if (adjustment == "none") p else
        stats::p.adjust(p, method = adjustment)
      .x
    }) |>
    dplyr::ungroup()
  sensitivity <- tidyr::crossing(
    P_THRESHOLD = c(0.05, 0.01, 0.001, 1e-4, 1e-5),
    STRATA_THRESHOLD = seq_len(dplyr::n_distinct(tests$GROUP))
  )
  tests.by.variant <- split(tests, tests$VARIANT_ID)
  sensitivity$N_MARKERS <- mapply(
    FUN = function(p.value, n.strata) {
      sum(vapply(tests.by.variant, function(x) {
        sum(
          x$ELIGIBLE & !is.na(x$ADJUSTED_P_VALUE) &
            x$ADJUSTED_P_VALUE <= p.value
        ) >= n.strata
      }, logical(1)))
    },
    p.value = sensitivity$P_THRESHOLD,
    n.strata = sensitivity$STRATA_THRESHOLD
  )
  readr::write_tsv(sensitivity, file.path(path.folder, "hwe_sensitivity.tsv"), na = "NA")
  p.label <- if (adjustment == "BH") "BH-adjusted mid-p cutoff" else "Mid-p cutoff"
  sensitivity.plot <- ggplot2::ggplot(
    sensitivity,
    ggplot2::aes(
      x = .data$P_THRESHOLD, y = .data$N_MARKERS,
      colour = factor(.data$STRATA_THRESHOLD)
    )
  ) +
    ggplot2::geom_line() +
    ggplot2::scale_x_log10() +
    ggplot2::labs(
      x = p.label, y = "Markers removed",
      colour = "Strata threshold"
    ) +
    ggplot2::theme_bw()
  ggplot2::ggsave(
    filename = file.path(path.folder, "hwe_sensitivity.png"),
    plot = sensitivity.plot, width = 8, height = 5, dpi = 300
  )
  if (interactive.filter) {
    .hwe_write_evidence(tests, p.threshold, strata.threshold, path.folder)
    message("HWE summaries and sensitivity figure written to: ", path.folder)
    p.threshold <- .hwe_read_cutoff(p.label, p.threshold)
    strata.threshold <- .hwe_read_cutoff("Strata threshold", strata.threshold)
    .paralog_check_probability(p.threshold, "p.threshold")
    if (!is.finite(strata.threshold) || strata.threshold <= 0) {
      rlang::abort("`strata.threshold` must be finite and positive.")
    }
  }
  remove <- .hwe_write_evidence(tests, p.threshold, strata.threshold, path.folder)
  .filter_gds_apply_markers(
    gds, remove, "filter.hwe", path.folder, .start$file.date,
    "p / strata / adjustment",
    c(p.threshold, strata.threshold, adjustment), verbose
  )
  if (verbose) .summary_message("HWE-filtered markers: ", length(remove), ".")
  gds
}

.hwe_read_cutoff <- function(label, current) {
  answer <- readline(paste0(label, " [",
                            format(current, scientific = FALSE, trim = TRUE),
                            "]: "))
  if (nzchar(trimws(answer))) as.numeric(answer) else current
}

.hwe_write_evidence <- function(tests, p.threshold, strata.threshold, path.folder) {
  tests <- tests |>
    dplyr::mutate(
      DEPARTURE = .data$ELIGIBLE & !is.na(.data$ADJUSTED_P_VALUE) &
        .data$ADJUSTED_P_VALUE <= p.threshold
    )
  evidence <- tests |>
    dplyr::group_by(.data$VARIANT_ID) |>
    dplyr::summarise(
      N_ELIGIBLE_STRATA = sum(.data$ELIGIBLE),
      N_DEPARTING_STRATA = sum(.data$DEPARTURE),
      PROPORTION_DEPARTING = dplyr::if_else(
        .data$N_ELIGIBLE_STRATA > 0L,
        .data$N_DEPARTING_STRATA / .data$N_ELIGIBLE_STRATA, NA_real_
      ),
      MIN_P_VALUE = if (any(!is.na(.data$ADJUSTED_P_VALUE)))
        min(.data$ADJUSTED_P_VALUE, na.rm = TRUE) else NA_real_,
      .groups = "drop"
    ) |>
    dplyr::mutate(REMOVE = if (strata.threshold < 1) {
      .data$N_ELIGIBLE_STRATA > 0L &
        .data$PROPORTION_DEPARTING >= strata.threshold
    } else .data$N_DEPARTING_STRATA >= strata.threshold)
  readr::write_tsv(tests, file.path(path.folder, "hwe_stratum_tests.tsv"), na = "NA")
  readr::write_tsv(evidence, file.path(path.folder, "hwe_filter_evidence.tsv"), na = "NA")
  evidence$VARIANT_ID[evidence$REMOVE]
}
