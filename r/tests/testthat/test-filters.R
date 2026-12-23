test_that("report filter keeps letters and marks only, in any script", {
  words <- c(
    "the", "The", "café", "naïve", "дом", "кафе́", "Straße",
    "can't", "well-known", "word_NOUN", "x1", "U.S.", "wow!", "%", ""
  )
  expect_equal(
    is_report_word(words),
    c(
      TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE,
      FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE
    )
  )
})

test_that("code2015 filter drops only digits, !, _ and .", {
  words <- c(
    "the", "дом", "can't", "well-known", "%", "word_NOUN", "x1",
    "U.S.", "wow!"
  )
  expect_equal(
    is_code2015_word(words),
    c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)
  )
})

test_that("row thresholds: match >= 50 (report), volumes > 50 (code2015)", {
  rows <- tibble::tibble(
    word = c("a", "b", "c", "d"), year = c(1800L, 1800L, 1800L, 1799L),
    match_count = c(50, 49, 500, 500), volume_count = c(50, 51, 51, 500)
  )
  expect_equal(filter_rows(rows, "report")$word, c("a", "c"))
  expect_equal(filter_rows(rows, "code2015")$word, c("b", "c"))
})

test_that("both line formats parse to the same long rows", {
  rows <- parse_ngram_lines(c("dom\t1900,60,40\t1901,49,49", "x\t1800\t5\t3"))
  expect_equal(rows$word, c("dom", "dom", "x"))
  expect_equal(rows$year, c(1900L, 1901L, 1800L))
  expect_equal(rows$match_count, c(60, 49, 5))
  expect_equal(rows$volume_count, c(40, 49, 3))
})

run_perl <- function(fixture) {
  out <- system2("perl", filter_script, stdin = fixture, stdout = TRUE)
  readr::read_tsv(I(paste(out, collapse = "\n")),
    col_names = c("variant", "year", "count", "n_words"),
    col_types = "cidd"
  )
}

r_histograms <- function(fixture) {
  rows <- parse_ngram_lines(readLines(fixture, encoding = "UTF-8"))
  purrr::map(filter_variants, function(v) {
    filter_rows(rows, v) |>
      count_histogram() |>
      dplyr::mutate(variant = v, .before = 1)
  }) |>
    purrr::list_rbind() |>
    dplyr::arrange(variant, year, count)
}

test_that("the Perl stream filter matches the R reference on both formats", {
  skip_if(Sys.which("perl") == "")
  for (fx in c("sample-2012.tsv", "sample-2020.tsv")) {
    path <- test_path("fixtures", fx)
    perl <- run_perl(path) |> dplyr::arrange(variant, year, count)
    expect_equal(as.data.frame(perl), as.data.frame(r_histograms(path)), info = fx)
  }
})

test_that("the Perl filter handles accents, Cyrillic and POS tags", {
  skip_if(Sys.which("perl") == "")
  h <- run_perl(test_path("fixtures", "sample-2012.tsv"))
  report_1801 <- h |> dplyr::filter(variant == "report", year == 1801)
  # дом (75) and кафе́ with a combining accent (60); "the" has only 40
  expect_equal(sort(report_1801$count), c(60, 75))
  # POS-tagged forms never pass either filter
  expect_false(any(h$count %in% c(90, 5000)))
})

test_that("histogram totals give types and tokens", {
  hist <- tibble::tibble(year = 1800L, count = c(50, 100), n_words = c(3, 2))
  expect_equal(histogram_totals(hist)$types, 5)
  expect_equal(histogram_totals(hist)$tokens, 350)
})
