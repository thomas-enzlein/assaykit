#' Plot a relative species profile
#'
#' Horizontal-free stacked bars, one bar per sample. Colour follows the peptide
#' length parsed from the species name (`Ab1_42Ox` -> 42), and oxidised forms are
#' shown in a lighter shade of the same colour. Percentages are printed inside
#' the segment when it is at least `label_threshold` percent.
#'
#' @param profile A quantification table as returned by [profile_species()].
#' @param sample_col Column that defines the bars (default `sample_id`).
#' @param species_col Column with the species names (default `species`).
#' @param value Column with the value to stack (default `rel_percent`).
#' @param label_threshold Numeric, minimum segment value for a printed label.
#' @param title Optional plot title.
#'
#' @return A `ggplot` object.
#' @export
plot_profile <- function(profile, sample_col = "sample_id", species_col = "species",
                         value = "rel_percent", label_threshold = 5, title = NULL) {
  df <- tibble::as_tibble(profile)
  if (!all(c(sample_col, species_col, value) %in% names(df))) {
    rlang::abort("`profile` does not contain the requested columns.")
  }
  df$sample <- if (is.factor(df[[sample_col]])) df[[sample_col]] else
    factor(df[[sample_col]], levels = unique(df[[sample_col]]))
  df$sp <- as.character(df[[species_col]])
  df$len <- suppressWarnings(as.integer(sub(".*_([0-9]+).*", "\\1", df$sp)))
  df$ox <- grepl("Ox$", df$sp)
  df$val <- df[[value]]

  lv <- unique(df[order(df$len, df$ox), c("sp", "len", "ox")])
  df$sp <- factor(df$sp, levels = lv$sp)
  pal <- profile_palette(lv)

  lab <- df[!is.na(df$val) & df$val >= label_threshold, ]
  lab$col <- ifelse(profile_lightness(pal[as.character(lab$sp)]) > 0.6, "grey10", "white")

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$sample, y = .data$val, fill = .data$sp)) +
    ggplot2::geom_col(width = 0.58, colour = "white", linewidth = 0.35) +
    ggplot2::geom_text(
      data = lab,
      ggplot2::aes(label = sprintf("%.1f%%", .data$val), colour = .data$col),
      position = ggplot2::position_stack(vjust = 0.5), size = 3.0, show.legend = FALSE
    ) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_manual(values = pal, name = "species", breaks = lv$sp) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = "% of product intensity (IS excluded)", title = title) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
  if (length(unique(df$sample)) >= 4) {
    p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  }
  p
}


# internal: colour by length, oxides lighter ---------------------------------
profile_palette <- function(lv) {
  ramp <- grDevices::colorRampPalette(c("#FDE725", "#CC4778", "#0D0887"))
  pal <- ramp(100)
  lmin <- min(lv$len, na.rm = TRUE)
  lmax <- max(lv$len, na.rm = TRUE)
  out <- vapply(seq_len(nrow(lv)), function(i) {
    idx <- if (is.na(lv$len[i]) || lmax == lmin) 50L else
      round(1 + 99 * (lv$len[i] - lmin) / (lmax - lmin))
    col <- pal[idx]
    if (isTRUE(lv$ox[i])) profile_mix_white(col, 0.35) else col
  }, character(1))
  stats::setNames(out, lv$sp)
}

profile_mix_white <- function(col, f) {
  rgb <- grDevices::col2rgb(col) / 255
  rgb <- rgb + (1 - rgb) * f
  grDevices::rgb(rgb[1], rgb[2], rgb[3])
}

profile_lightness <- function(col) {
  rgb <- grDevices::col2rgb(col) / 255
  0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]
}
