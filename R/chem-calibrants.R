# Chemistry: calibrant mix ---------------------------------------------------
#
# The calibrant masses are kept next to the substrates because they are part of
# the measurement, not of the analysis. They are monoisotopic [M+H]+ values
# computed from the sequences (the same chemistry as species_table()), which
# makes them auditable and keeps them consistent with the species they calibrate.

#' Read a calibrant mix
#'
#' Reads a calibrants CSV (the default ships with the package), the peptide mix
#' measured in the CAL spot. `mono` and `avg` are `[M+H]+` masses; the file
#' records their provenance.
#'
#' @param file Path to a calibrants CSV, or `NULL` for the shipped file.
#' @param name Optional character vector of calibrant names to keep.
#'
#' @return A tibble with `name`, `mono`, `avg` and `note`.
#' @export
read_calibrants <- function(file = NULL, name = NULL) {
  if (is.null(file)) {
    file <- system.file("extdata", "calibrants.csv", package = "assaykit")
    if (!nzchar(file)) file <- file.path("inst", "extdata", "calibrants.csv")
  }
  if (!file.exists(file)) rlang::abort(sprintf("Calibrant file not found: %s", file))
  x <- utils::read.csv(file, stringsAsFactors = FALSE)
  required <- c("name", "mono", "avg")
  missing <- setdiff(required, names(x))
  if (length(missing) > 0L) {
    rlang::abort(sprintf("Calibrant file is missing column(s): %s.",
                         paste(missing, collapse = ", ")))
  }
  x$name <- make.unique(x$name)
  x <- tibble::as_tibble(x)
  if (!is.null(name)) {
    unknown <- setdiff(name, x$name)
    if (length(unknown) > 0L) {
      rlang::abort(sprintf("Unknown calibrant(s): %s. Available: %s.",
                           paste(unknown, collapse = ", "),
                           paste(x$name, collapse = ", ")))
    }
    x <- x[x$name %in% name, , drop = FALSE]
  }
  x
}
