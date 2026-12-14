# custseal() and custchk(): what each sealing package must catch. A package
# that is not installed is skipped; the choice between them is tested with
# neither.

for (tool in names(.custools)) {
  local({
    tool <- tool
    need <- function() skip_if_not(.custhas(tool), paste(tool, "is missing"))
    case <- function(k, lines = c("id,score", "1,0.5", "2,0.7"), ...) {
      d <- tempfile("case")
      dir.create(file.path(d, "raw"), recursive = TRUE)
      f <- file.path(d, "raw", "a.csv")
      writeLines(lines, f)
      custseal(d, k, tables = ingcsv(f), ...)
      d
    }
    good <- function(...) isTRUE(attr(custchk(...), "ok"))
    off <- function(...) {
      r <- custchk(...)
      paste(r$check[!r$ok], collapse = " ")
    }

    test_that(paste(tool, "seals a folder and its check passes"), {
      need()
      k <- custkey(tool)
      expect_output(print(k), "secret not shown")
      d <- case(k)
      r <- custchk(d, k$pub)
      expect_true(attr(r, "ok"))
      expect_true(all(r$ok))
      expect_true("table:raw/a.csv" %in% r$check)
      expect_true(good(d, k))
    })

    test_that(paste(tool, "catches every change to the folder"), {
      need()
      k <- custkey(tool)
      d <- case(k)
      f <- file.path(d, "raw", "a.csv")
      was <- readLines(f)
      writeLines(sub("0.7", "0.8", was), f)
      expect_false(good(d, k))
      expect_match(off(d, k), "table:raw/a.csv")
      unlink(f)
      expect_false(good(d, k))
      writeLines(was, f)
      expect_true(good(d, k))
      writeLines("x", file.path(d, "added.txt"))
      expect_false(good(d, k))
      unlink(file.path(d, "added.txt"))
      # the record is under the seal
      r <- file.path(d, "crimlab.csv")
      rec <- readLines(r)
      writeLines(sub("a.csv", "b.csv", rec), r)
      expect_false(good(d, k))
      writeLines("nothing", r)
      expect_match(off(d, k), "record")
      unlink(r)
      expect_match(off(d, k), "record")
    })

    test_that(paste(tool, "refuses another key and a seal made again"), {
      need()
      k <- custkey(tool)
      k2 <- custkey(tool)
      d <- case(k)
      expect_false(good(d, k2$pub))
      expect_error(custseal(d, k), "has a seal already")
      # someone who can write the folder removes the seal and seals it anew
      unlink(file.path(d, c("noqtis.sig", "noqtis.json", "capsule_bundle.json",
                            "crimlab.csv")))
      writeLines(c("id,score", "1,0.9"), file.path(d, "raw", "a.csv"))
      expect_identical(custchk(d, k)$detail, "the folder has no seal")
      custseal(d, k2, tables = ingcsv(file.path(d, "raw", "a.csv")))
      expect_false(good(d, k$pub))
    })

    test_that(paste(tool, "ties a folder to those it was made from"), {
      need()
      k <- custkey(tool)
      a <- case(k)
      b <- case(k, c("id,score", "9,1"), inputs = a)
      expect_true(good(b, k, inputs = a))
      expect_match(off(b, k), "input:")
      # the input sealed again is another input
      unlink(file.path(a, c("noqtis.sig", "noqtis.json", "capsule_bundle.json",
                            "crimlab.csv")))
      custseal(a, k)
      expect_match(off(b, k, inputs = a), "input:")
      expect_error(custseal(tempdir(), k, inputs = file.path(b, "raw")),
                   "does not have one seal|has a seal already")
    })

    test_that(paste(tool, "has its check written as a page"), {
      need()
      k <- custkey(tool)
      d <- case(k)
      p <- tempfile(c("a", "b"), fileext = ".html")
      expect_true(attr(custrep(p[1L], d, k, title = "R v <A> & \"B\""), "ok"))
      custrep(p[2L], d, k$pub, title = "R v <A> & \"B\"")
      expect_identical(readBin(p[1L], "raw", 1e6), readBin(p[2L], "raw", 1e6))
      h <- paste(readLines(p[1L]), collapse = "\n")
      expect_match(h, "Every check passed.", fixed = TRUE)
      expect_match(h, "R v &lt;A&gt; &amp; &quot;B&quot;", fixed = TRUE)
      expect_error(custrep(file.path(d, "r.html"), d, k), "break the seal")
      expect_error(custrep(file.path(d, "raw", "r.html"), d, k), "break the")
      expect_error(custrep(file.path(tempfile(), "r.html"), d, k), "`path`")
      writeLines("x", file.path(d, "raw", "a.csv"))
      custrep(p[1L], d, k)
      expect_match(paste(readLines(p[1L]), collapse = ""), "checks FAILED")
    })

    test_that(paste(tool, "seals only tables whose file is in the folder"), {
      need()
      k <- custkey(tool)
      d <- tempfile("case")
      dir.create(d)
      f <- tempfile(fileext = ".csv")
      writeLines(c("a,b", "1,2"), f)
      x <- ingcsv(f)
      expect_error(custseal(d, k, tables = list(x)), "copy the file in first")
      expect_error(custseal(d, k, tables = data.frame(a = 1)), "no record")
      expect_identical(list.files(d), character(0))
      file.copy(f, file.path(d, "x.csv"))
      w <- custseal(d, k, tables = list(x))
      expect_true(all(file.exists(w)))
      expect_true(good(d, k))
    })
  })
}

test_that("the first installed package is used, and none is an error", {
  local_mocked_bindings(.custhas = function(p) p == "rmoriebricklayer")
  expect_identical(.custool(NULL, "f"), "rmoriebricklayer")
  expect_error(.custool("noqtis", "f"), "noqtis is not installed")
  local_mocked_bindings(.custhas = function(p) TRUE)
  expect_identical(.custool(NULL, "f"), "noqtis")
  expect_error(.custool("gpg", "f"), "must be")
  local_mocked_bindings(.custhas = function(p) FALSE)
  expect_error(custkey(), "neither is installed")
})

test_that("a seal is not checked by another package than its own", {
  d <- tempfile("case")
  dir.create(d)
  writeLines("x", file.path(d, "noqtis.sig"))
  local_mocked_bindings(.custhas = function(p) p == "rmoriebricklayer")
  expect_error(custchk(d, "ab"), "noqtis is not installed")
  writeLines("x", file.path(d, "capsule_bundle.json"))
  r <- custchk(d, "ab")
  expect_false(attr(r, "ok"))
  expect_match(r$detail, "two packages")
})

test_that("arguments that are no folder or key are refused", {
  expect_error(custchk(tempfile(), "ab"), "one folder that exists")
  expect_error(custchk(tempdir(), "xyz"), "public key")
  expect_error(custseal(tempdir(), "key"), "custkey\\(\\)")
})
