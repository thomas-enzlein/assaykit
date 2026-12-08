# Data contracts -------------------------------------------------------------
#
# Every layer boundary in assaykit is a validated container. The containers are
# deliberately plain: a list of MALDIquant spectra plus a sample table, and
# tibble subclasses with a documented schema. Nothing downstream is allowed to
# guess a column name or a row position.

# ---- provenance ------------------------------------------------------------

#' Empty provenance table
#' @noRd
empty_provenance <- function() {
  tibble::tibble(
    step = integer(),
    fun = character(),
    n_in = integer(),
    n_out = integer(),
    time = as.POSIXct(character()),
    params = list()
  )
}

#' Append a processing step to the provenance of an object
#' @noRd
record_step <- function(x, fun, params = list(), n_in = NA_integer_) {
  prov <- x$provenance
  if (is.null(prov)) prov <- empty_provenance()
  n_out <- tryCatch(length(x$spectra), error = function(e) NA_integer_)
  step <- nrow(prov) + 1L
  prov <- dplyr::bind_rows(
    prov,
    tibble::tibble(
      step = step,
      fun = fun,
      n_in = as.integer(n_in),
      n_out = as.integer(n_out),
      time = Sys.time(),
      params = list(params)
    )
  )
  x$provenance <- prov
  x
}

#' Provenance of a processing run
#'
#' One row per processing step: the function, its parameters, and the spectra
#' counts before and after. `write_msd()` turns this table into the MSD notes.
#'
#' @param x An object, usually an `ms_spectra`.
#'
#' @return A tibble with `step`, `fun`, `params`, `n_in` and `n_out`.
#' @export
provenance <- function(x) UseMethod("provenance")

#' @export
#' @rdname provenance
provenance.default <- function(x) attr(x, "provenance")

#' @export
#' @rdname provenance
provenance.ms_spectra <- function(x) x$provenance

#' @noRd
print_provenance <- function(prov) {
  if (is.null(prov) || nrow(prov) == 0) {
    cat("provenance: none\n")
    return(invisible(NULL))
  }
  cat("provenance:", paste(prov$fun, collapse = " -> "), "\n")
  invisible(NULL)
}

# ---- ms_spectra ------------------------------------------------------------

#' Build an `ms_spectra` object
#'
#' `ms_spectra` is the container that moves through the spectra layer. It pairs
#' a list of `MALDIquant::MassSpectrum` objects with a sample table. Rows of the
#' sample table and elements of the list are always in the same order and are
#' linked by the unique `spectrum_id` column - never by list position.
#'
#' @param spectra List of `MALDIquant::MassSpectrum` objects.
#' @param samples Data frame with at least a unique `spectrum_id` column.
#' @param mode `"linear"`, `"reflector"`, `"unknown"` or `"mixed"`.
#' @param acquisition Named list of acquisition metadata.
#' @param provenance Provenance table, normally created internally.
#'
#' @return An object of class `ms_spectra`.
#' @export
#'
#' @examples
#' # see read_bruker()
new_ms_spectra <- function(spectra,
                           samples,
                           mode = "unknown",
                           acquisition = list(),
                           provenance = empty_provenance()) {
  if (!is.list(spectra) || length(spectra) == 0) {
    rlang::abort("`spectra` must be a non-empty list of MassSpectrum objects.")
  }
  ok <- vapply(spectra, MALDIquant::isMassSpectrum, logical(1))
  if (!all(ok)) {
    rlang::abort(sprintf(
      "`spectra` contains %d element(s) that are not MassSpectrum objects (first at position %d).",
      sum(!ok), which(!ok)[1]
    ))
  }
  if (!is.data.frame(samples)) {
    rlang::abort("`samples` must be a data frame.")
  }
  samples <- tibble::as_tibble(samples)
  if (!"spectrum_id" %in% names(samples)) {
    rlang::abort("`samples` must contain a `spectrum_id` column.")
  }
  if (nrow(samples) != length(spectra)) {
    rlang::abort(sprintf(
      "`samples` has %d rows but `spectra` has %d elements.",
      nrow(samples), length(spectra)
    ))
  }
  if (anyNA(samples$spectrum_id)) {
    rlang::abort("`spectrum_id` must not contain missing values.")
  }
  if (anyDuplicated(samples$spectrum_id)) {
    rlang::abort(sprintf(
      "`spectrum_id` must be unique; duplicated: %s.",
      paste(unique(samples$spectrum_id[duplicated(samples$spectrum_id)]), collapse = ", ")
    ))
  }
  ids <- samples$spectrum_id
  if (is.null(names(spectra))) {
    names(spectra) <- ids
  } else if (!identical(names(spectra), ids)) {
    rlang::abort("`names(spectra)` must equal `samples$spectrum_id`.")
  }

  mode <- mode %||% "unknown"
  if (!mode %in% c("linear", "reflector", "unknown", "mixed")) {
    rlang::abort("`mode` must be one of linear, reflector, unknown or mixed.")
  }

  structure(
    list(
      spectra = spectra,
      samples = samples,
      mode = mode,
      acquisition = acquisition,
      provenance = provenance
    ),
    class = "ms_spectra"
  )
}

#' @export
print.ms_spectra <- function(x, n = 3L, ...) {
  cat(sprintf(
    "<ms_spectra> mode: %s | %d spectrum/spectra | %d sample(s)\n",
    x$mode,
    length(x$spectra),
    length(unique(x$samples$sample_id %||% x$samples$spectrum_id))
  ))
  print(utils::head(x$samples, n))
  if (nrow(x$samples) > n) cat(sprintf("... %d more rows\n", nrow(x$samples) - n))
  print_provenance(x$provenance)
  invisible(x)
}

#' @export
names.ms_spectra <- function(x) names(x$spectra)

#' @export
length.ms_spectra <- function(x) length(x$spectra)

#' @export
`[.ms_spectra` <- function(x, i, ...) {
  spectra <- x$spectra[i]
  samples <- x$samples[i, , drop = FALSE]
  new_ms_spectra(
    spectra = spectra,
    samples = samples,
    mode = x$mode,
    acquisition = x$acquisition,
    provenance = x$provenance
  )
}

#' Access the parts of an `ms_spectra` object
#'
#' @param x An `ms_spectra` object.
#' @return `sp_spectra()` returns the list of `MassSpectrum` objects,
#'   `sp_samples()` the sample table, `sp_mode()` the acquisition mode and
#'   `sp_acquisition()` the acquisition metadata.
#' @export
sp_spectra <- function(x) {
  stopifnot(inherits(x, "ms_spectra"))
  x$spectra
}

#' @rdname sp_spectra
#' @export
sp_samples <- function(x) {
  stopifnot(inherits(x, "ms_spectra"))
  x$samples
}

#' @rdname sp_spectra
#' @export
sp_mode <- function(x) {
  stopifnot(inherits(x, "ms_spectra"))
  x$mode
}

#' @rdname sp_spectra
#' @export
sp_acquisition <- function(x) {
  stopifnot(inherits(x, "ms_spectra"))
  x$acquisition
}

# ---- ms_peaks --------------------------------------------------------------

#' Build an `ms_peaks` table
#'
#' One row per detected peak. `peak_id` is unique within `spectrum_id`; both IDs
#' are stable strings that survive subsetting, averaging and reordering.
#'
#' @param x Data frame with the required columns.
#' @return An object of class `ms_peaks` (a tibble).
#' @export
new_ms_peaks <- function(x) {
  x <- tibble::as_tibble(x)
  required <- c("spectrum_id", "sample_id", "peak_id", "mz", "intensity", "snr")
  missing <- setdiff(required, names(x))
  if (length(missing) > 0) {
    rlang::abort(sprintf("`ms_peaks` is missing column(s): %s.", paste(missing, collapse = ", ")))
  }
  if (anyNA(x$mz) || anyNA(x$intensity)) {
    rlang::abort("`mz` and `intensity` must not be missing.")
  }
  if (any(x$mz < 0, na.rm = TRUE)) {
    rlang::abort("`mz` must be positive.")
  }
  tibble::new_tibble(x, nrow = nrow(x), class = "ms_peaks")
}

#' @export
print.ms_peaks <- function(x, n = 5L, ...) {
  cat(sprintf(
    "<ms_peaks> %d peak(s) in %d spectrum/spectra\n",
    nrow(x), length(unique(x$spectrum_id))
  ))
  print(tibble::as_tibble(utils::head(x, n)))
  if (nrow(x) > n) cat(sprintf("... %d more rows\n", nrow(x) - n))
  invisible(x)
}

# ---- ms_envelopes ----------------------------------------------------------

#' Build an `ms_envelopes` table
#'
#' One row per isotope envelope. A single resolved peak is an envelope of size
#' one, so all downstream code can treat linear and reflector data uniformly.
#'
#' @param x Data frame with the required columns.
#' @return An object of class `ms_envelopes` (a tibble).
#' @export
new_ms_envelopes <- function(x) {
  x <- tibble::as_tibble(x)
  required <- c(
    "spectrum_id", "sample_id", "envelope_id", "charge", "mono_mz",
    "mono_intensity", "intensity_sum", "n_isotopes", "span_mz", "centroid_mz"
  )
  missing <- setdiff(required, names(x))
  if (length(missing) > 0) {
    rlang::abort(sprintf("`ms_envelopes` is missing column(s): %s.", paste(missing, collapse = ", ")))
  }
  if (any(x$charge < 1)) {
    rlang::abort("`charge` must be >= 1.")
  }
  if (anyNA(x$mono_mz)) {
    rlang::abort("`mono_mz` must not be missing.")
  }
  tibble::new_tibble(x, nrow = nrow(x), class = "ms_envelopes")
}

#' @export
print.ms_envelopes <- function(x, n = 5L, ...) {
  cat(sprintf(
    "<ms_envelopes> %d envelope(s) in %d spectrum/spectra\n",
    nrow(x), length(unique(x$spectrum_id))
  ))
  print(tibble::as_tibble(utils::head(x, n)))
  if (nrow(x) > n) cat(sprintf("... %d more rows\n", nrow(x) - n))
  invisible(x)
}

# ---- ms_hits ---------------------------------------------------------------

#' Build an `ms_hits` table
#'
#' Long-format candidate table: one row per (envelope, species) pair that is
#' inside the search window. The best candidate is flagged with `is_best`, and
#' `ambiguous` marks envelopes where a second candidate is within the ambiguity
#' margin. Species names are never concatenated into a single string.
#'
#' @param x Data frame with the required columns.
#' @return An object of class `ms_hits` (a tibble).
#' @export
new_ms_hits <- function(x) {
  x <- tibble::as_tibble(x)
  required <- c(
    "spectrum_id", "sample_id", "envelope_id", "species_id", "mz_obs",
    "mz_theo", "isotope_shift", "error_da", "error_ppm", "rank", "is_best"
  )
  missing <- setdiff(required, names(x))
  if (length(missing) > 0) {
    rlang::abort(sprintf("`ms_hits` is missing column(s): %s.", paste(missing, collapse = ", ")))
  }
  tibble::new_tibble(x, nrow = nrow(x), class = "ms_hits")
}

#' @export
print.ms_hits <- function(x, n = 5L, ...) {
  cat(sprintf(
    "<ms_hits> %d candidate(s) for %d envelope(s); %d assigned, %d ambiguous\n",
    nrow(x), length(unique(x$envelope_id)), sum(x$is_best), sum(x$is_best & x$ambiguous)
  ))
  print(tibble::as_tibble(utils::head(x, n)))
  if (nrow(x) > n) cat(sprintf("... %d more rows\n", nrow(x) - n))
  invisible(x)
}

# ---- species_table ---------------------------------------------------------

#' Build a `species_table`
#'
#' @param x Data frame with the columns described in [species_table()].
#' @return An object of class `species_table` (a tibble).
#' @export
new_species_table <- function(x) {
  x <- tibble::as_tibble(x)
  required <- c(
    "species_id", "substrate", "species_family", "start", "end", "sequence",
    "modification", "charge", "mz_mono", "mz_avg"
  )
  missing <- setdiff(required, names(x))
  if (length(missing) > 0) {
    rlang::abort(sprintf("`species_table` is missing column(s): %s.", paste(missing, collapse = ", ")))
  }
  if (anyNA(x$species_id) || anyDuplicated(x$species_id)) {
    rlang::abort("`species_id` must be unique and complete.")
  }
  tibble::new_tibble(x, nrow = nrow(x), class = "species_table")
}

#' @export
print.species_table <- function(x, n = 5L, ...) {
  n_sub <- if ("substrate" %in% names(x)) length(unique(x$substrate)) else NA_integer_
  fams <- if ("species_family" %in% names(x)) paste(sort(unique(x$species_family)), collapse = ", ") else ""
  cat(sprintf(
    "<species_table> %d species | %d substrate(s) | %s\n",
    nrow(x), n_sub, fams
  ))
  print(tibble::as_tibble(utils::head(x, n)))
  if (nrow(x) > n) cat(sprintf("... %d more rows\n", nrow(x) - n))
  invisible(x)
}

# ---- accuracy --------------------------------------------------------------

#' Describe an assignment tolerance
#'
#' An accuracy object replaces the loose `tol` / `tolppm` / `highMz` argument
#' triplet. It states which mass convention is used (`mono` or `avg`), how large
#' the tolerance is, and how many isotope positions may be skipped.
#'
#' @param ppm Numeric, tolerance in parts per million (used when `da` is `NULL`).
#' @param da Numeric, absolute tolerance in Dalton. Takes precedence over `ppm`.
#' @param mode `"mono"` (reflector data) or `"avg"` (linear data).
#' @param max_isotope_shift Integer, how many isotope positions may be missing
#'   at the low-mass end of an envelope (0 disables isotope-aware matching).
#' @param ambiguity Numeric, two candidates closer than this (in Da) are both
#'   reported and the assignment is flagged ambiguous.
#'
#' @return An object of class `match_window`.
#' @export
match_window <- function(ppm = 15, da = NULL, mode = c("mono", "avg"),
                     max_isotope_shift = 2L, ambiguity = 0.01) {
  mode <- match.arg(mode)
  if (!is.null(da)) {
    if (!is.numeric(da) || da <= 0) rlang::abort("`da` must be a positive number.")
    ppm <- NULL
  } else {
    if (!is.numeric(ppm) || ppm <= 0) rlang::abort("`ppm` must be a positive number.")
  }
  structure(
    list(
      ppm = ppm, da = da, mode = mode,
      max_isotope_shift = as.integer(max_isotope_shift),
      ambiguity = ambiguity
    ),
    class = "match_window"
  )
}

#' @export
print.match_window <- function(x, ...) {
  tol <- if (is.null(x$da)) sprintf("%g ppm", x$ppm) else sprintf("%g Da", x$da)
  cat(sprintf(
    "<accuracy> %s, %s masses, max isotope shift %d, ambiguity %g Da\n",
    tol, x$mode, x$max_isotope_shift, x$ambiguity
  ))
  invisible(x)
}

#' Tolerance of an accuracy object in Dalton at a given m/z
#' @noRd
match_window_da <- function(match_window, mz) {
  if (!is.null(match_window$da)) rep(match_window$da, length(mz)) else mz * match_window$ppm * 1e-6
}

# ---- utilities -------------------------------------------------------------

#' @noRd
`%||%` <- function(x, y) if (is.null(x)) y else x
