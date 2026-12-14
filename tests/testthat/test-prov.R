test_that("provenance records are deterministic and complete", {
  b <- charToRaw("a,b\n1,2\n")
  dat <- data.frame(a = 1L, b = 2L)
  p <- .prov("fixture.csv", b, dat)
  expect_s3_class(p, "crimlab_prov")
  expect_identical(p$source_uri, "fixture.csv")
  expect_identical(p$bytes, length(b))
  expect_identical(p$sha256, .odsum(b))
  expect_identical(p$parser, "clab_csv")
  expect_identical(
    p$parser_version,
    as.character(utils::packageVersion("crimlab"))
  )
  expect_identical(p$columns, names(dat))
  expect_identical(p$rows, nrow(dat))
  expect_true(.provok(p))
  expect_identical(p, .prov("fixture.csv", b, dat))
})

test_that("a custom parser is recorded", {
  p <- .prov("fixture.csv", raw(), data.frame(), parser = "test_parser")
  expect_identical(p$parser, "test_parser")
  expect_identical(p$columns, character())
  expect_identical(p$rows, 0L)
  expect_true(.provok(p))
})

test_that("provenance validation rejects malformed records", {
  p <- .prov("fixture.csv", charToRaw("a\n1\n"), data.frame(a = 1L))
  expect_false(.provok(NULL))
  incomplete <- unclass(p)
  incomplete$rows <- NULL
  expect_false(.provok(incomplete))
  bad <- p
  bad$sha256 <- "not a SHA-256 hash"
  expect_false(.provok(bad))
  bad <- p
  bad$rows <- NA_integer_
  expect_false(.provok(bad))
  bad <- p
  bad$source_uri <- c("one.csv", "two.csv")
  expect_false(.provok(bad))
})
