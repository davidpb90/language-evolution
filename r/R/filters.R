# Word filters and histogram aggregation, in R.
#
# The streaming stage (scripts/ngram_histogram.pl) applies the same rules in
# Perl for speed; these R versions are the reference the tests compare it to.

#' Filter variants
#'
#' * `report`: as the 2015 report describes it. The word may contain only
#'   Unicode letters (\\p{L}) and combining marks (\\p{M}); a (word, year) row
#'   counts when its match count is at least 50.
#' * `code2015`: what OriginalData/Scripts/ZipfScript.sh did. Drop words
#'   matching `[0-9!_.]`; keep a row when its *volume* count is above 50; the
#'   match count is what is analysed.
filter_variants <- c("report", "code2015")

is_report_word <- function(word) {
  stringr::str_detect(word, "^[\\p{L}\\p{M}]+$")
}

is_code2015_word <- function(word) {
  !stringr::str_detect(word, "[0-9!_.]")
}

#' Keep the (word, year) rows a filter variant accepts.
#'
#' @param rows tibble with columns word, year, match_count, volume_count
filter_rows <- function(rows, variant = c("report", "code2015"),
                        min_year = 1800) {
  variant <- match.arg(variant)
  rows <- dplyr::filter(rows, .data$year >= min_year)
  switch(variant,
    report = dplyr::filter(
      rows, is_report_word(.data$word), .data$match_count >= 50
    ),
    code2015 = dplyr::filter(
      rows, is_code2015_word(.data$word), .data$volume_count > 50
    )
  )
}

#' Count histogram per year: how many words occur exactly `count` times.
#'
#' @return tibble year, count, n_words
count_histogram <- function(rows) {
  rows |>
    dplyr::count(.data$year, count = .data$match_count, name = "n_words") |>
    dplyr::arrange(.data$year, .data$count)
}

#' Parse raw 1-gram lines in either release format into long rows.
#'
#' 2012: `ngram TAB year TAB match_count TAB volume_count`
#' 2020: `ngram TAB year,match,volumes TAB year,match,volumes ...`
parse_ngram_lines <- function(lines) {
  fields <- stringr::str_split(lines, "\t")
  purrr::map(fields, function(f) {
    if (length(f) == 4 && !stringr::str_detect(f[2], ",")) {
      cells <- list(f[2:4])
    } else {
      cells <- stringr::str_split(f[-1], ",")
    }
    m <- do.call(rbind, cells)
    tibble::tibble(
      word = f[1],
      year = as.integer(m[, 1]),
      match_count = as.numeric(m[, 2]),
      volume_count = as.numeric(m[, 3])
    )
  }) |>
    purrr::list_rbind()
}

#' Types and tokens per year from a count histogram.
histogram_totals <- function(hist) {
  hist |>
    dplyr::summarise(
      types = sum(.data$n_words),
      tokens = sum(.data$count * .data$n_words),
      .by = c(dplyr::any_of(c("corpus", "lang", "variant")), "year")
    )
}
