#' Extract the processing steps from an MSD file
#'
#' Reads the machine-readable `config:` block that [write_msd()] writes into the
#' MSD notes and returns one row per processing step with its parameters. Use it
#' to recover the workflow from an old MSD.
#'
#' @param file Path to an MSD file.
#'
#' @return A tibble with `step`, `fun` and `params` (a list of named character
#'   values). Empty when the file carries no config block.
#' @export
read_processing_from_msd <- function(file) {
  doc <- xml2::read_xml(file, options = "NOBLANKS")
  notes <- xml2::xml_text(xml2::xml_find_first(doc, "//notes"))
  lines <- strsplit(notes, "\n", fixed = TRUE)[[1]]
  steps <- grep("^\\s*step [0-9]+ ", lines, value = TRUE)
  empty <- tibble::tibble(step = integer(), fun = character(), params = list())
  if (length(steps) == 0L) return(empty)
  rows <- lapply(steps, function(l) {
    body <- sub("^\\s*step [0-9]+ ", "", l)
    toks <- tokenize_kv(body)
    fun <- toks[1]
    params <- list()
    for (t in toks[-1]) {
      eq <- regexpr("=", t, fixed = TRUE)
      if (eq < 0) next
      key <- substr(t, 1, eq - 1L)
      val <- substr(t, eq + 1L, nchar(t))
      if (startsWith(val, "'") && endsWith(val, "'")) {
        val <- substr(val, 2L, nchar(val) - 1L)
      }
      params[[key]] <- val
    }
    tibble::tibble(
      step = as.integer(sub("^\\s*step ([0-9]+).*$", "\\1", l)),
      fun = fun,
      params = list(params)
    )
  })
  dplyr::bind_rows(rows)
}

#' Split key=value tokens on spaces outside single quotes
#' @noRd
tokenize_kv <- function(s) {
  chars <- strsplit(s, "", fixed = TRUE)[[1]]
  out <- character()
  buf <- ""
  quoted <- FALSE
  for (ch in chars) {
    if (ch == "'") {
      quoted <- !quoted
      buf <- paste0(buf, ch)
      next
    }
    if (ch == " " && !quoted) {
      if (nzchar(buf)) out <- c(out, buf)
      buf <- ""
      next
    }
    buf <- paste0(buf, ch)
  }
  if (nzchar(buf)) out <- c(out, buf)
  out
}
