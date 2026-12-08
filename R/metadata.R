#' Attach sample-level metadata
#'
#' One entry point for any metadata that belongs to a spectrum or a sample:
#' a table (`info`), columns parsed from the sample name (`parse`), or literal
#' values (`...`). Columns are set or overwritten in the sample table; the
#' spectra, mode, acquisition and provenance are preserved, and one provenance
#' step records which columns were added.
#'
#' `parse` takes a template matched against `sample_id`:
#'
#' * `{name}` captures one token (no separator, e.g. `{treatment}`),
#' * `{name:regex}` captures a constrained field (e.g. `{condition:[^_]+_[^_]+}`),
#' * `[ ... ]` marks an optional segment,
#' * `*` ignores surrounding text.
#'
#' Literal characters are matched exactly, so `_n{experiment}` requires the
#' literal `_n` before the digits.
#'
#' @param x An `ms_spectra` object.
#' @param info Optional data frame joined by `key`.
#' @param parse Optional template string applied to `sample_id` or `spectrum_id`.
#' @param ... Named values: a scalar (recycled over all rows) or a vector named
#'   by `key` values. Unnamed vectors longer than one are rejected.
#' @param key Character, `"sample_id"` (default) or `"spectrum_id"`.
#' @param separator Character, token separator used by `{name}` (default `"_"`).
#'
#' @return An `ms_spectra` object with the new columns in its sample table.
#' @export
add_sample_info <- function(x, info = NULL, parse = NULL, ..., key = "sample_id",
                            separator = "_") {
  check_ms_spectra(x)
  key <- match.arg(key, c("sample_id", "spectrum_id"))
  smp <- sp_samples(x)
  if (!key %in% names(smp)) {
    rlang::abort(sprintf("`x` has no `%s` column.", key))
  }
  extra <- list(...)
  if (is.null(info) && is.null(parse) && length(extra) == 0L) {
    rlang::abort("Give `info`, `parse` or named values.")
  }
  new_cols <- list()
  sources <- character()

  if (!is.null(info)) {
    if (!is.data.frame(info)) rlang::abort("`info` must be a data frame.")
    if (!key %in% names(info)) {
      rlang::abort(sprintf("`info` must contain a `%s` column.", key))
    }
    if (anyDuplicated(info[[key]])) {
      rlang::abort(sprintf("`info` has duplicated `%s` values.", key))
    }
    idx <- match(smp[[key]], info[[key]])
    if (anyNA(idx)) {
      miss <- unique(smp[[key]][is.na(idx)])
      rlang::abort(sprintf("`info` has no row for: %s", paste(miss, collapse = ", ")))
    }
    for (nm in setdiff(names(info), key)) {
      new_cols[[nm]] <- info[[nm]][idx]
    }
    sources <- c(sources, "info")
  }

  if (!is.null(parse)) {
    if (!is.character(parse) || length(parse) != 1L) {
      rlang::abort("`parse` must be a single template string.")
    }
    parsed <- parse_names(smp[[key]], parse, separator = separator)
    for (nm in names(parsed)) new_cols[[nm]] <- parsed[[nm]]
    sources <- c(sources, "parse")
  }

  if (length(extra) > 0L) {
    for (nm in names(extra)) {
      if (is.null(nm) || !nzchar(nm)) {
        rlang::abort("All values in `...` must be named.")
      }
      v <- extra[[nm]]
      if (length(v) == 1L && is.null(names(v))) {
        new_cols[[nm]] <- rep(v, nrow(smp))
      } else if (!is.null(names(v))) {
        idx <- match(smp[[key]], names(v))
        if (anyNA(idx)) {
          rlang::abort(sprintf("`%s` has no value for: %s", nm,
                               paste(unique(smp[[key]][is.na(idx)]), collapse = ", ")))
        }
        new_cols[[nm]] <- unname(v[idx])
      } else {
        rlang::abort(sprintf(
          "Vector `%s` must be named by `%s` (unnamed vectors are ambiguous).", nm, key))
      }
    }
    sources <- c(sources, "values")
  }

  for (nm in names(new_cols)) smp[[nm]] <- new_cols[[nm]]


  x$samples <- smp
  record_step(x, "add_sample_info",
              list(source = paste(sources, collapse = "+"),
                   columns = names(new_cols)),
              n_in = length(x))
}

# --- template engine --------------------------------------------------------

# Escape literal text for a perl regex
regex_escape <- function(x) {
  gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x, perl = TRUE)
}

# Split a template into tokens: literal text, {field}, [optional], *
template_tokens <- function(template) {
  chars <- strsplit(template, "", fixed = TRUE)[[1]]
  tokens <- list()
  i <- 1L
  n <- length(chars)
  buf <- ""
  flush <- function() {
    if (nzchar(buf)) {
      tokens[[length(tokens) + 1L]] <<- list(type = "literal", value = buf)
      buf <<- ""
    }
  }
  while (i <= n) {
    ch <- chars[i]
    if (ch == "{") {
      flush()
      j <- i
      depth <- 0L
      while (j <= n) {
        if (chars[j] == "{") depth <- depth + 1L
        if (chars[j] == "}") {
          depth <- depth - 1L
          if (depth == 0L) break
        }
        j <- j + 1L
      }
      if (j > n) rlang::abort("Unclosed `{` in the template.")
      tokens[[length(tokens) + 1L]] <- list(type = "field",
                                            value = paste(chars[(i + 1L):(j - 1L)], collapse = ""))
      i <- j + 1L
      next
    }
    if (ch == "[") {
      flush()
      j <- i
      depth <- 0L
      while (j <= n) {
        if (chars[j] == "[") depth <- depth + 1L
        if (chars[j] == "]") {
          depth <- depth - 1L
          if (depth == 0L) break
        }
        j <- j + 1L
      }
      if (j > n) rlang::abort("Unclosed `[` in the template.")
      tokens[[length(tokens) + 1L]] <- list(type = "optional",
                                            value = paste(chars[(i + 1L):(j - 1L)], collapse = ""))
      i <- j + 1L
      next
    }
    if (ch == "*") {
      flush()
      tokens[[length(tokens) + 1L]] <- list(type = "wildcard", value = "*")
      i <- i + 1L
      next
    }
    buf <- paste0(buf, ch)
    i <- i + 1L
  }
  flush()
  tokens
}

# Compile a template into a regex plus the ordered group names
compile_template <- function(template, separator = "_") {
  tokens <- template_tokens(template)
  token_pattern <- sprintf("[^%s]+", regex_escape(separator))
  parts <- character()
  groups <- character()
  build <- function(tokens) {
    parts <<- character()
    groups <<- character()
    for (tok in tokens) {
      if (tok$type == "literal") {
        parts <<- c(parts, regex_escape(tok$value))
      } else if (tok$type == "wildcard") {
        parts <<- c(parts, ".*")
      } else if (tok$type == "field") {
        spec <- strsplit(tok$value, ":", fixed = TRUE)[[1]]
        name <- spec[1]
        pat <- if (length(spec) > 1L) paste(spec[-1], collapse = ":") else token_pattern
        if (!grepl("^[A-Za-z][A-Za-z0-9_.]*$", name)) {
          rlang::abort(sprintf("Invalid field name `%s`.", name))
        }
        groups <<- c(groups, name)
        parts <<- c(parts, sprintf("(?<%s>%s)", name, pat))
      } else if (tok$type == "optional") {
        inner <- compile_template(tok$value, separator = separator)
        parts <<- c(parts, sprintf("(?:%s)?", inner$regex))
        groups <<- c(groups, inner$groups)
      }
    }
  }
  build(tokens)
  list(regex = paste0("^", paste(parts, collapse = ""), "$"), groups = groups)
}

# Parse names against a template; returns a named list of vectors
parse_names <- function(ids, template, separator = "_") {
  compiled <- compile_template(template, separator = separator)
  uniq <- unique(ids)
  values <- lapply(uniq, function(id) {
    m <- regexec(compiled$regex, id, perl = TRUE)
    hit <- m[[1]]
    if (hit[1] == -1L) {
      rlang::abort(sprintf(
        "`%s` does not match the template. Expected something like `%s`.",
        id, template))
    }
    out <- vector("list", length(compiled$groups))
    for (g in seq_along(compiled$groups)) {
      start <- hit[1L + g]
      len <- attr(hit, "match.length")[1L + g]
      out[[g]] <- if (start < 0L || len <= 0L) NA_character_ else
        substr(id, start, start + len - 1L)
    }
    stats::setNames(out, compiled$groups)
  })
  cols <- lapply(seq_along(compiled$groups), function(g) {
    v <- vapply(values, function(v) v[[g]], character(1))
    v[match(ids, uniq)]
  })
  stats::setNames(cols, compiled$groups)
}
