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

    test_that(paste(tool, "checks the whole input lineage"), {
      need()
      k <- custkey(tool)
      a <- case(k)
      b <- case(k, c("id,score", "9,1"), inputs = a)
      d <- case(k, c("id,score", "10,2"), inputs = b)
      expect_true(good(d, k, inputs = c(a, b)))
      # every generation must be supplied, not only the immediate parent
      expect_false(good(d, k, inputs = b))
      writeLines(c("id,score", "1,0.5", "2,0.9"),
                 file.path(a, "raw", "a.csv"))
      expect_false(good(d, k, inputs = c(a, b)))
    })

    test_that(paste(tool, "rejects an invalid input seal"), {
      need()
      k <- custkey(tool)
      a <- tempfile("input")
      dir.create(a)
      writeLines("evidence", file.path(a, "a.txt"))
      writeLines("not a seal", file.path(a, .custools[[tool]]))
      d <- tempfile("case")
      dir.create(d)
      writeLines("derived", file.path(d, "b.txt"))
      custseal(d, k, inputs = a)
      expect_no_error(r <- custchk(d, k, inputs = a))
      expect_false(attr(r, "ok"))
      expect_false(r$ok[r$check == paste0("input:", basename(a))])
    })

    test_that(paste(tool, "requires the parent key for every input"), {
      need()
      k <- custkey(tool)
      other <- custkey(tool)
      a <- case(other)
      d <- case(k, c("id,score", "9,1"), inputs = a)
      expect_true(good(a, other))
      expect_false(good(d, k, inputs = a))
    })

    test_that(paste(tool, "refuses a cyclic input lineage"), {
      need()
      a <- tempfile("cycle-a")
      b <- tempfile("cycle-b")
      dir.create(a)
      dir.create(b)
      seal <- .custools[[tool]]
      writeLines("a", file.path(a, seal))
      writeLines("b", file.path(b, seal))
      record <- function(d, parent) {
        sf <- file.path(parent, seal)
        line <- paste(.custq(c(
          "input", basename(parent), .odhash(sf, "custchk"), file.size(sf),
          seal, tool, ""
        )), collapse = ",")
        writeLines(c("kind,name,sha256,bytes,source,reader,rows", line),
                   file.path(d, "crimlab.csv"))
      }
      record(a, b)
      record(b, a)
      calls <- new.env(parent = emptyenv())
      calls$n <- 0L
      # Only the cryptographic verdict is stubbed: ordinary sealing cannot make
      # two seal hashes depend on each other, but the graph walk must terminate.
      local_mocked_bindings(.custverify = function(...) {
        calls$n <- calls$n + 1L
        if (calls$n > 8L) stop("recursion limit")
        list(ok = TRUE,
             rows = data.frame(check = "test", ok = TRUE, detail = ""))
      })
      expect_no_error(r <- custchk(a, "ab", inputs = c(a, b)))
      expect_false(attr(r, "ok"))
      expect_match(paste(r$detail, collapse = " "), "custody cycle",
                   fixed = TRUE)
      expect_identical(calls$n, 2L)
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
      expect_match(h, paste("informational only; it is not signed or",
                            "authenticated unless separately protected"),
                   fixed = TRUE)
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


test_that("custseal refuses a linked record and preserves its target", {
  skip_if_not(.custhas("rmoriebricklayer"), "rmoriebricklayer is missing")
  d <- tempfile("case")
  dir.create(d)
  outside <- tempfile("outside")
  writeLines("outside sentinel", outside)
  record <- file.path(d, "crimlab.csv")
  expect_true(file.symlink(outside, record))
  k <- custkey("rmoriebricklayer")
  expect_error(custseal(d, k), "symbolic link|link")
  expect_identical(readLines(outside), "outside sentinel")
  expect_true(.odlnk(record))
  expect_false(file.exists(file.path(d, "capsule_bundle.json")))
})


test_that("custchk reports a linked case entry without reading it", {
  skip_if_not(.custhas("rmoriebricklayer"), "rmoriebricklayer is missing")
  d <- tempfile("case")
  dir.create(file.path(d, "raw"), recursive = TRUE)
  f <- file.path(d, "raw", "a.csv")
  writeLines(c("id,score", "1,0.5"), f)
  k <- custkey("rmoriebricklayer")
  custseal(d, k, tables = ingcsv(f))
  outside <- tempfile("outside")
  writeLines(c("id,score", "9,9"), outside)
  expect_true(file.symlink(outside, file.path(d, "raw", "leak.csv")))
  expect_no_error(r <- custchk(d, k))
  expect_false(attr(r, "ok"))
  expect_true("tree" %in% r$check)
  expect_match(r$detail[r$check == "tree"], "symbolic link")
  expect_false("table:raw/leak.csv" %in% r$check)
  expect_identical(readLines(outside), c("id,score", "9,9"))
})


test_that("custchk turns a malformed record into a failed check", {
  skip_if_not(.custhas("rmoriebricklayer"), "rmoriebricklayer is missing")
  d <- tempfile("case")
  dir.create(d)
  writeLines("evidence", file.path(d, "a.txt"))
  k <- custkey("rmoriebricklayer")
  custseal(d, k)
  writeLines(c("kind,name,sha256,bytes,source,reader,rows", ",,,,,,"),
             file.path(d, "crimlab.csv"))
  expect_no_error(r <- custchk(d, k))
  expect_false(attr(r, "ok"))
  expect_true("record" %in% r$check)
  expect_match(r$detail[r$check == "record"], "invalid|cannot be read")
})


test_that("custchk refuses a table name that escapes the case", {
  skip_if_not(.custhas("rmoriebricklayer"), "rmoriebricklayer is missing")
  outside <- tempfile("outside", fileext = ".csv")
  writeLines(c("id,score", "1,0.5"), outside)
  d <- tempfile("case")
  dir.create(d)
  file.copy(outside, file.path(d, "a.csv"))
  k <- custkey("rmoriebricklayer")
  custseal(d, k, tables = ingcsv(file.path(d, "a.csv")))
  f <- file.path(d, "crimlab.csv")
  rec <- readLines(f)
  rec[2L] <- sub("\"a.csv\"", "\"../outside.csv\"", rec[2L], fixed = TRUE)
  writeLines(rec, f)
  expect_no_error(r <- custchk(d, k))
  expect_false(attr(r, "ok"))
  expect_match(r$detail[r$check == "record"], "invalid")
  expect_false("table:../outside.csv" %in% r$check)
  expect_identical(readLines(outside), c("id,score", "1,0.5"))
})


test_that("custchk refuses an input seal source outside its folder", {
  skip_if_not(.custhas("rmoriebricklayer"), "rmoriebricklayer is missing")
  k <- custkey("rmoriebricklayer")
  a <- tempfile("input")
  dir.create(a)
  writeLines("evidence", file.path(a, "a.txt"))
  custseal(a, k)
  b <- tempfile("case")
  dir.create(b)
  writeLines("derived", file.path(b, "b.txt"))
  custseal(b, k, inputs = a)
  expect_true(attr(custchk(b, k, inputs = a), "ok"))
  outside <- tempfile("outside-seal")
  file.copy(file.path(a, "capsule_bundle.json"), outside)
  was <- readBin(outside, "raw", file.size(outside))
  f <- file.path(b, "crimlab.csv")
  rec <- readLines(f)
  rec[2L] <- sub("\"capsule_bundle.json\"",
                 paste0("\"../", basename(outside), "\""),
                 rec[2L], fixed = TRUE)
  writeLines(rec, f)
  expect_no_error(r <- custchk(b, k, inputs = a))
  expect_false(attr(r, "ok"))
  expect_match(r$detail[r$check == "record"], "invalid")
  expect_false(paste0("input:", basename(a)) %in% r$check)
  expect_identical(readBin(outside, "raw", file.size(outside)), was)
})


test_that("custrep refuses a linked report and preserves its target", {
  skip_if_not(.custhas("rmoriebricklayer"), "rmoriebricklayer is missing")
  d <- tempfile("case")
  dir.create(d)
  f <- file.path(d, "sealed.txt")
  writeLines("sealed sentinel", f)
  k <- custkey("rmoriebricklayer")
  custseal(d, k)
  path <- tempfile("report", fileext = ".html")
  expect_true(file.symlink(f, path))
  expect_error(custrep(path, d, k), "symbolic link|link")
  expect_identical(readLines(f), "sealed sentinel")
  expect_true(.odlnk(path))
  expect_true(attr(custchk(d, k), "ok"))
})


test_that("a failed report replacement preserves the old file", {
  skip_if_not(.custhas("rmoriebricklayer"), "rmoriebricklayer is missing")
  d <- tempfile("case")
  dir.create(d)
  writeLines("evidence", file.path(d, "a.txt"))
  k <- custkey("rmoriebricklayer")
  custseal(d, k)
  path <- tempfile("report", fileext = ".html")
  writeLines("old report", path)
  before <- showConnections(all = TRUE)
  parts <- list.files(dirname(path), "^\\.crimlab-", all.files = TRUE)
  local_mocked_bindings(.custrename = function(...) FALSE)
  expect_error(custrep(path, d, k), "write|rename|replace")
  expect_identical(readLines(path), "old report")
  expect_identical(showConnections(all = TRUE), before)
  expect_identical(list.files(dirname(path), "^\\.crimlab-", all.files = TRUE),
                   parts)
})


test_that("an existing record is preserved rather than replaced", {
  skip_if_not(.custhas("rmoriebricklayer"), "rmoriebricklayer is missing")
  d <- tempfile("case")
  dir.create(d)
  f <- file.path(d, "crimlab.csv")
  writeLines("pre-existing record", f)
  k <- custkey("rmoriebricklayer")
  expect_error(custseal(d, k), "already has crimlab.csv")
  expect_identical(readLines(f), "pre-existing record")
})


test_that("a backend exception becomes a failed check", {
  skip_if_not(.custhas("rmoriebricklayer"), "rmoriebricklayer is missing")
  d <- tempfile("case")
  dir.create(d)
  writeLines("not a bundle", file.path(d, "capsule_bundle.json"))
  local_mocked_bindings(.custverify = function(...) stop("backend broke"))
  expect_no_error(r <- custchk(d, "ab"))
  expect_false(attr(r, "ok"))
  expect_match(r$detail, "backend broke")
})


test_that("custody refuses a FIFO before a key, backend, or file read", {
  skip_if(.Platform$OS.type == "windows", "FIFO test needs Unix")
  skip_if(Sys.which("mkfifo") == "", "mkfifo is missing")
  d <- tempfile("case")
  dir.create(d)
  fifo <- file.path(d, "evidence.fifo")
  expect_identical(system2("mkfifo", fifo), 0L)
  expect_error(custseal(d, "key"), "not a regular file|special file")
  expect_no_error(r <- custchk(d, "ab"))
  expect_false(attr(r, "ok"))
  expect_true("tree" %in% r$check)
  expect_match(r$detail[r$check == "tree"],
               "not a regular file|special file")
  expect_false(file.exists(file.path(d, "crimlab.csv")))
  expect_identical(list.files(d), "evidence.fifo")
})


test_that("a custody hash refuses a FIFO without opening it", {
  skip_if(.Platform$OS.type == "windows", "FIFO test needs Unix")
  skip_if(Sys.which("mkfifo") == "", "mkfifo is missing")
  d <- tempfile("case")
  dir.create(d)
  fifo <- file.path(d, "input.fifo")
  expect_identical(system2("mkfifo", fifo), 0L)
  state <- new.env(parent = emptyenv())
  state$opened <- FALSE
  local_mocked_bindings(.odhash = function(...) {
    state$opened <- TRUE
    stop("the FIFO reader was called")
  })
  expect_identical(.custhash(fifo, "custchk"), NA_character_)
  expect_false(state$opened)
  expect_identical(list.files(d), "input.fifo")
})
