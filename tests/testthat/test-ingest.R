# ingcsv(): the table as read, and the record of what was read.

ing_fix <- function(lines, name = "t.csv") {
  f <- file.path(tempdir(), name)
  writeLines(lines, f)
  f
}

test_that("a table is read and carries the record of its bytes", {
  f <- test_path("fixtures", "prov", "basic.csv")
  x <- ingcsv(f)

  expect_identical(names(x), c("id", "score"))
  expect_identical(x$id, 1:3)
  expect_identical(x$score, c(0.5, 0.7, 0.2))

  p <- attr(x, "prov")
  expect_s3_class(p, "crimlab_prov")
  # sha256sum of tests/testthat/fixtures/prov/basic.csv
  expect_identical(p$sha256, paste0(
    "cf07e92b5f365572cfb62008632e513a", "ab34c0c62d5ebfe96b65f39664e12a98"
  ))
  expect_identical(p$bytes, as.integer(file.size(f)))
  expect_identical(p$parser, "clab_csv")
  expect_identical(p$rows, 3L)
  expect_identical(p$columns, c("id", "score"))
})

test_that("cols picks columns as odtab() matches them", {
  f <- test_path("fixtures", "prov", "basic.csv")
  x <- ingcsv(f, cols = c("SCORE"))
  expect_identical(names(x), "score")
  expect_identical(nrow(x), 3L)
})

test_that("a gzip file reads too", {
  f <- file.path(tempdir(), "g.csv.gz")
  con <- gzfile(f, "w")
  writeLines(c("a,b", "1,2"), con)
  close(con)

  x <- ingcsv(f)
  expect_identical(names(x), c("a", "b"))
  expect_identical(x$a, 1L)
  expect_identical(attr(x, "prov")$bytes, as.integer(file.size(f)))
})

test_that("a missing file, a bad path and a malformed line are refused", {
  expect_error(ingcsv(file.path(tempdir(), "nope.csv")),
               "not a file that exists")
  expect_error(ingcsv(NA_character_), "`path` must be one file")
  expect_error(ingcsv(c("a.csv", "b.csv")), "`path` must be one file")

  f <- ing_fix(c("a,b", "1,2,3"))
  expect_error(ingcsv(f), "^ingcsv: line 2")

  g <- ing_fix(c("a,b", "1,\"2"), "q.csv")
  expect_error(ingcsv(g), "^ingcsv: line 2")
})
