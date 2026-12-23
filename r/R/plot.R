# Shared look for every figure: one colour per language (the same in every
# figure), a light and a dark variant, PNG at 2x and SVG.
#
# Colours: the first six slots of a categorical palette checked for colour
# vision deficiency (adjacent-pair CVD Delta E >= 10 in both modes). In the
# light variant four colours are below 3:1 contrast with white, so every
# figure also names the language in text (facet titles or line-end labels).

lang_colours <- list(
  light = c(
    English = "#257de0", German = "#f47230", Russian = "#00b894",
    Spanish = "#f2a600", French = "#ee7fac", Italian = "#008a17"
  ),
  dark = c(
    English = "#338ced", German = "#e76624", Russian = "#00a888",
    Spanish = "#d28e05", French = "#e24d8b", Italian = "#0aac23"
  )
)

theme_inks <- list(
  light = list(bg = "#ffffff", text = "#191919", muted = "#666666", grid = "#e6e6e6", neutral = "#8c8c8c"),
  dark = list(bg = "#111111", text = "#efefef", muted = "#9c9c9c", grid = "#2b2b2b", neutral = "#8c8c8c")
)

theme_lang <- function(mode = c("light", "dark"), base_size = 15) {
  mode <- match.arg(mode)
  ink <- theme_inks[[mode]]
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = ink$bg, colour = NA),
      panel.background = ggplot2::element_rect(fill = ink$bg, colour = NA),
      text = ggplot2::element_text(colour = ink$text),
      axis.text = ggplot2::element_text(colour = ink$muted),
      plot.subtitle = ggplot2::element_text(colour = ink$muted),
      plot.caption = ggplot2::element_text(colour = ink$muted, hjust = 0, size = base_size * 0.7),
      panel.grid.major = ggplot2::element_line(colour = ink$grid, linewidth = 0.4),
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(colour = ink$text, face = "bold", hjust = 0),
      legend.position = "top",
      legend.justification = "left",
      plot.title.position = "plot",
      plot.caption.position = "plot",
      plot.title = ggplot2::element_text(face = "bold")
    )
}

scale_lang <- function(mode, aesthetic = "colour") {
  ggplot2::scale_colour_manual(values = lang_colours[[mode]], aesthetics = aesthetic, guide = "none")
}

#' Add a `language` factor in the fixed order used by every figure.
with_language <- function(df) {
  df |>
    dplyr::mutate(language = factor(
      languages$language[match(.data$lang, languages$lang)],
      levels = languages$language
    ))
}

#' Save a figure function in light and dark, PNG (2x) and SVG.
#'
#' @param make function(mode) returning a ggplot
#' @param name file stem inside results/figures
#' @param svg also write an SVG; off for dense point plots, whose SVGs are
#'   several times larger than the PNG
save_figure <- function(make, name, width = 7, height = 5.5, svg = TRUE) {
  dir <- results_dir("figures")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  for (mode in c("light", "dark")) {
    p <- make(mode)
    stem <- file.path(dir, sprintf("%s_%s", name, mode))
    # 2x: 140 dpi, so a 7 in figure is 980 px wide, sharp in a ~490 px column
    ggplot2::ggsave(paste0(stem, ".png"), p,
      width = width, height = height, dpi = 140, bg = theme_inks[[mode]]$bg,
      device = grDevices::png, type = "cairo" # about half the size of quartz
    )
    if (svg) {
      ggplot2::ggsave(paste0(stem, ".svg"), p, width = width, height = height, device = svglite::svglite)
    }
  }
  invisible(name)
}
