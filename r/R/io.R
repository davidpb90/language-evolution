# Reading the aggregated histograms written by scripts/01_stream_ngrams.sh.

languages <- tibble::tribble(
  ~lang, ~language,
  "eng", "English",
  "ger", "German",
  "rus", "Russian",
  "spa", "Spanish",
  "fre", "French",
  "ita", "Italian"
)

#' Where the aggregated data lives (outside the repository).
data_dir <- function() {
  Sys.getenv("LANGEVO_DATA", file.path(Sys.getenv("HOME"), "data", "language-evolution"))
}

#' Last year analysed per corpus: the 2012 release ends in 2008 (2009 in the
#' brief, but there are no 2009 rows), the 2020 release in 2019.
corpus_years <- list(`2012` = 1800:2008, `2020` = 1800:2019)

#' Number of source files per release: 2012 has 0-9, a-z, other, pos and
#' punctuation per language; 2020 is split into shards.
source_files_expected <- function(corpus, lang) {
  shards_2020 <- c(eng = 24, fre = 6, ger = 8, ita = 2, rus = 2, spa = 3)
  if (corpus == "2012") 39L else unname(shards_2020[[lang]])
}

#' Source files that enter a filter variant.
#'
#' The 2015 shell loop (ZipfScript.sh line 11) only read the files a-z, so the
#' `code2015` variant of the 2012 corpus leaves out 0-9, other, pos and
#' punctuation. The `report` variant uses every file.
source_used <- function(source, corpus, variant) {
  if (variant == "code2015" && corpus == "2012") {
    source %in% letters
  } else {
    rep(TRUE, length(source))
  }
}

#' Read and sum the per-source histograms of one corpus and language.
#'
#' @return tibble corpus, lang, variant, year, count, n_words
read_histograms <- function(corpus, lang, dir = data_dir()) {
  folder <- file.path(dir, "hist", corpus, lang)
  files <- list.files(folder, pattern = "\\.tsv\\.gz$", full.names = TRUE)
  done <- file.exists(paste0(files, ".done"))
  files <- files[done]
  if (length(files) == 0) {
    return(NULL)
  }
  purrr::map(files, function(f) {
    readr::read_tsv(
      f,
      col_names = c("variant", "year", "count", "n_words"),
      col_types = "cidd", progress = FALSE
    ) |>
      dplyr::mutate(source = sub("\\.tsv\\.gz$", "", basename(f)))
  }) |>
    purrr::list_rbind() |>
    dplyr::filter(
      .data$variant == "report" | source_used(.data$source, corpus, "code2015")
    ) |>
    dplyr::filter(.data$year %in% corpus_years[[corpus]]) |>
    dplyr::summarise(n_words = sum(.data$n_words), .by = c("variant", "year", "count")) |>
    dplyr::mutate(corpus = corpus, lang = lang, .before = 1) |>
    dplyr::arrange(.data$variant, .data$year, .data$count)
}

#' Expand a histogram into one count per word, in decreasing order.
expand_counts <- function(count, n_words) {
  sort(rep(count, n_words), decreasing = TRUE)
}
