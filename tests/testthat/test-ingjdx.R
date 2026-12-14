# ingjdx(): every form of the format written by an encoder of its own, and the
# files it must refuse. dev/jdxref.R compares it with the readJDX package on
# the format's published test files.

jx <- function(...) {
  f <- tempfile(fileext = ".jdx")
  writeLines(c(...), f, useBytes = TRUE)
  f
}

jxfix <- function(name) test_path("fixtures", "ingjdx", name)

# whole numbers as data lines of k ordinates in one of the forms
jxenc <- function(y, x, form, k = 7L) {
  sqz <- function(v, up, lo, zero) {
    s <- as.character(abs(v))
    d <- as.integer(substr(s, 1L, 1L))
    paste0(if (v == 0) zero else if (v > 0) up[d] else lo[d], substring(s, 2L))
  }
  at <- split(seq_along(y), (seq_along(y) - 1L) %/% k)
  out <- vapply(at, function(i) {
    w <- vapply(y[i], sqz, "", up = LETTERS[1:9], lo = letters[1:9],
                zero = "@")
    body <- switch(form,
      AFFN = paste0(" ", y[i], collapse = ""),
      PAC = paste(sprintf("%+d", as.integer(y[i])), collapse = ""),
      SQZ = paste(w, collapse = ""),
      {
        v <- y[i]
        # the line before ended in DIF form: its last ordinate comes first
        if (i[1L] > 1L) v <- c(y[i[1L] - 1L], v)
        d <- vapply(diff(v), sqz, "", up = LETTERS[10:18], lo = letters[10:18],
                    zero = "%")
        if (form == "DUP") {
          r <- rle(d)
          n <- c("", LETTERS[20:26], "s")[pmin(r$lengths, 9L)]
          d <- paste0(r$values, n)
        }
        paste(c(sqz(v[1L], LETTERS[1:9], letters[1:9], "@"), d),
               collapse = "")
      })
    j <- if (form %in% c("DIF", "DUP")) max(1L, i[1L] - 1L) else i[1L]
    paste0(x[j], body)
  }, "")
  unname(out)
}

jxhead <- function(n, first, last, ...) {
  c("##TITLE= t", "##JCAMP-DX= 4.24", "##DATA TYPE= INFRARED SPECTRUM",
    "##XUNITS= 1/CM", "##YUNITS= ABSORBANCE", paste0("##FIRSTX= ", first),
    paste0("##LASTX= ", last), paste0("##NPOINTS= ", n), ...)
}

set.seed(3)
jxy <- c(0L, 5L, 5L, 5L, 5L, -12L, -12L, 130L, 0L, 0L, 0L, 99L,
         cumsum(sample(-30:30, 41L, TRUE)))
jxx <- seq(4000, by = -2, length.out = length(jxy))

test_that("the five forms of one spectrum are read as that spectrum", {
  for (form in c("AFFN", "PAC", "SQZ", "DIF", "DUP")) {
    d <- ingjdx(jx(
      jxhead(length(jxy), 4000, jxx[length(jxx)], "##YFACTOR= 0.5"),
      "##XYDATA= (X++(Y..Y))", jxenc(jxy, jxx, form), "##END="
    ))
    expect_identical(d$y, jxy * 0.5, info = form)
    expect_identical(d$x, jxx, info = form)
  }
  expect_identical(attr(d, "units"), c(x = "1/CM", y = "ABSORBANCE"))
  expect_identical(attr(d, "title"), "t")
  expect_identical(attr(d, "type"), "INFRARED SPECTRUM")
  p <- attr(d, "prov")
  expect_identical(p$rows, length(jxy))
  expect_identical(p$parser, "clab_jdx")
  expect_identical(p$parser_version, as.character(packageVersion("crimlab")))
  expect_identical(p$columns, c("x", "y"))
})

test_that("fixed AFFN and packed fixtures agree across line boundaries", {
  y <- c(10, 11, 13, 13, 13, 12, 12, 12, 16)
  for (form in c("affn", "pac", "sqz", "dif", "dup")) {
    d <- ingjdx(jxfix(paste0("packed-", form, ".jdx")))
    expect_identical(d$x, as.numeric(10:18), info = form)
    expect_identical(d$y, y, info = form)
  }
})

test_that("the worked lines of the standard's forms are decoded by hand", {
  # J = +1, K = +2, %T = twice a difference of 0, A16 = 16 repeated as check
  d <- ingjdx(jx(jxhead(6, 1, 6), "##XYDATA= (X++(Y..Y))", "1A0JK%TL",
                 "6A6", "##END="))
  expect_identical(d$y, c(10, 11, 13, 13, 13, 16))
  # an exponent has its sign; E alone is the SQZ digit 5; ? is missing
  d <- ingjdx(jx(jxhead(5, 1, 5), "##XYDATA= (X++(Y..Y))", "1 1.5E+02 12E3 ?",
                 "5 -2", "##END="))
  expect_identical(d$y, c(150, 12, 53, NA, -2))
})

test_that("a line that fails a check of the format is refused, and named", {
  l <- jxenc(jxy, jxx, "DIF")
  h <- c(jxhead(length(jxy), 4000, jxx[length(jxx)]), "##XYDATA= (X++(Y..Y))")
  bad <- l
  bad[4L] <- sub("([J-R])", "J", bad[4L])
  skip_if(identical(bad, l))
  expect_error(ingjdx(jx(h, bad, "##END=")), "fails the check of the ordinate")
  expect_error(ingjdx(jx(h, l[-3L], "##END=")), "fails the check|declares")
  # plain numbers have no such check: the count and the abscissas are
  l <- jxenc(jxy, jxx, "AFFN")
  expect_error(ingjdx(jx(h, l[-3L], "##END=")), "declares 53 points and holds")
  expect_error(ingjdx(jx(h, l[c(1, 2, 7, 4, 5, 6, 3, 8)], "##END=")),
               "line of its data stands at")
  expect_error(ingjdx(jx(h, l)), "cut short")
  bad <- sub("130", "13x", l, fixed = TRUE)
  expect_error(ingjdx(jx(h, bad, "##END=")), "is no number of the format")
  # a letter O for a zero is a DIF form: one point too many
  bad <- sub("130", "13O", l, fixed = TRUE)
  expect_error(ingjdx(jx(h, bad, "##END=")), "holds 54")
})

test_that("the abscissa is the file's, or the file is refused", {
  y <- c("4000 1 2 3", "3997 4 5 6")
  v <- "##XYDATA= (X++(Y..Y))"
  expect_error(ingjdx(jx("##TITLE= t", "##NPOINTS= 6", v, y, "##END=")),
               "no abscissa")
  expect_error(ingjdx(jx("##TITLE= t", "##FIRSTX= 4000", "##LASTX= 3995", v, y,
                         "##END=")), "no ##NPOINTS=")
  expect_error(ingjdx(jx(jxhead(6, 400, 405), v, y, "##END=")),
               "stands at 4000, where ##FIRSTX= and ##LASTX= give 400")
  # a rounded DELTAX gives way to LASTX; alone it is used
  n <- 3601
  z <- paste(seq(4000, by = -99.97222, length.out = 37),
             vapply(split(rep(1, n), (seq_len(n) - 1) %/% 100), paste, "",
                    collapse = " "))
  d <- ingjdx(jx(jxhead(n, 4000, 400.5), "##DELTAX= -1", v, z, "##END="))
  expect_identical(d$x[n], 400.5)
  expect_equal(d$x[2L], 4000 - 3599.5 / 3600, tolerance = 1e-14)
  d <- ingjdx(jx("##TITLE= t", "##FIRSTX= 4000", "##DELTAX= -1", "##NPOINTS= 6",
                 "##XFACTOR= 1", v, y, "##END="))
  expect_identical(d$x, 4000 - 0:5)
  d <- ingjdx(jx("##TITLE= t", "##FIRSTX= 7", "##LASTX= 7", "##NPOINTS= 1", v,
                 "7 3", "##END="))
  expect_identical(c(d$x, d$y), c(7, 3))
})

test_that("line abscissas agree to the precision printed", {
  expect_error(ingjdx(jxfix("abscissa-bad.jdx")), "stands at 5")
  expect_error(ingjdx(jxfix("abscissa-deltax-bad.jdx")), "stands at 5")
  expect_error(ingjdx(jxfix("abscissa-decimal-bad.jdx")), "stands at 4.01")
  d <- ingjdx(jxfix("abscissa-rounded.jdx"))
  expect_equal(d$x, c(1.001, 2.002, 3.003, 4.004, 5.005, 6.006))
  expect_identical(d$y, c(10, 20, 30, 40, 50, 60))
})

test_that("pairs are read under each of their labels and separators", {
  for (lab in c("##PEAK TABLE=", "##PEAKTABLE=", "##XYPOINTS=", "##XY_DATA=")) {
    d <- ingjdx(jx("##TITLE= t", "##XFACTOR= 2", "##NPOINTS= 3",
                   paste(lab, "(XY..XY)"), "100,5; 101,9", "102 -1.5E+1",
                   "##END="))
    expect_identical(d$x, c(200, 202, 204), info = lab)
    expect_identical(d$y, c(5, 9, -15), info = lab)
  }
  h <- c("##TITLE= t", "##PEAK TABLE= (XY..XY)")
  expect_error(ingjdx(jx(h, "1 2 3", "##END=")), "odd number")
  expect_error(ingjdx(jx(h, "1 A2", "##END=")), "not a number")
  expect_error(ingjdx(jx(h, "##END=")), "holds no data")
})

test_that("a declared NPOINTS is a valid count even for peak pairs", {
  expect_error(ingjdx(jxfix("peak-npoints-bad.jdx")), "NPOINTS.*whole number")
})

test_that("several tables in a file are never mixed", {
  one <- function(t, first, y, f) {
    c(paste0("##TITLE= ", t), paste0("##FIRSTX= ", first),
      paste0("##LASTX= ", first + 2), "##NPOINTS= 3", paste0("##YFACTOR= ", f),
      "##XYDATA= (X++(Y..Y))", paste(first, y), "##END=")
  }
  f <- jx("##TITLE= both", "##DATA TYPE= LINK", "##BLOCKS= 2",
          one("a", 1, "10 20 30", 1), one("b", 500, "1 2 3", 100), "##END=")
  expect_error(ingjdx(f), "holds 2 tables; choose one with `block`: 1 = a")
  a <- ingjdx(f, block = 1)
  b <- ingjdx(f, block = 2)
  expect_identical(list(a$x, a$y), list(c(1, 2, 3), c(10, 20, 30)))
  expect_identical(list(b$x, b$y), list(c(500, 501, 502), c(100, 200, 300)))
  expect_identical(attr(b, "prov")$parser, "clab_jdx, table 2")
  expect_error(ingjdx(f, block = 3), "block")
  many <- jx("##TITLE= m", unlist(lapply(1:8, function(i) {
    one(letters[i], 1, "1 2 3", 1)
  })), "##END=")
  expect_error(ingjdx(many), "6 = f .*; \\.\\.\\.")
})

test_that("the pages of an NTUPLES record keep their own variables", {
  nt <- c(
    "##TITLE= n", "##NTUPLES= NMR SPECTRUM",
    "##SYMBOL= X, R, I, N", "##VAR_DIM= 4, 4, 4, 2",
    "##UNITS= HZ, ARBITRARY UNITS, ARBITRARY UNITS, ", "##FIRST= 10, 2, 30, 1",
    "##LAST= 4, 8, 60, 2", "##FACTOR= 1, 2, 10, 1",
    "##PAGE= N=1", "##DATA TABLE= (X++(R..R)), XYDATA   $$ real", "10ABCD",
    "##PAGE= N=2", "##DATA TABLE= (X++(I..I)), XYDATA", "10CDEF",
    "##END NTUPLES= NMR SPECTRUM", "##END="
  )
  f <- jx(nt)
  r <- ingjdx(f, block = 1)
  i <- ingjdx(f, block = 2)
  expect_identical(r$x, c(10, 8, 6, 4))
  expect_identical(r$y, c(2, 4, 6, 8))
  expect_identical(i$y, c(30, 40, 50, 60))
  expect_identical(attr(i, "units"), c(x = "HZ", y = "ARBITRARY UNITS"))
  bad <- sub("X, R, I, N", "X, Y, Z, N", nt, fixed = TRUE)
  expect_error(ingjdx(jx(bad), block = 1), "does not name R")
})

test_that("NTUPLES abscissa and ordinate dimensions agree", {
  expect_error(ingjdx(jxfix("ntuples-vardim-bad.jdx")),
               "VAR_DIM.*same|VAR_DIM.*equal")
  d <- ingjdx(jxfix("ntuples-valid.jdx"))
  expect_identical(d$x, c(2, 4, 6))
  expect_identical(d$y, c(30, 60, 90))
})

test_that("a header that contradicts the data is told of", {
  h <- jxhead(3, 1, 3, "##FIRSTY= 0.19")
  f <- jx(h, "##XYDATA= (X++(Y..Y))", "1 -6 5 7", "##END=")
  expect_warning({
    d <- ingjdx(f)
  }, "FIRSTY= says 0.19 and the first ordinate")
  expect_identical(d$y, c(-6, 5, 7))
})

test_that("non-finite factors, tokens and decoded values are refused", {
  for (f in c("factor-inf.jdx", "token-overflow.jdx", "peak-overflow.jdx",
              "factor-overflow.jdx", "dif-overflow.jdx")) {
    expect_error(ingjdx(jxfix(f)), "finite|factor is not a number", info = f)
  }
})

test_that("what vendors write beside the standard is read", {
  # SpectraFile's end mark, a label with no equals sign, Latin-1, a byte-order
  # mark, old Macintosh line ends
  l <- c("##TITLE= \xb5m", "##$CONTENT", "##FIRSTX= 1", "##LASTX= 4",
         "##NPOINTS= 4", "##XYDATA=(X++(Y..Y)", "1A0JKL", "4@", "##END=")
  d <- ingjdx(jx(l))
  expect_identical(d$y, c(10, 11, 13, 16))
  expect_identical(attr(d, "title"), "\u00b5m")
  f <- tempfile()
  writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)),
             charToRaw(paste(c("##TITLE= t", l[-(1:2)], ""), collapse = "\r"))),
           f)
  expect_identical(ingjdx(f)$y, d$y)
})

test_that("a file that is something else is refused", {
  expect_error(ingjdx(jx("<html>")), "no labelled record")
  expect_error(ingjdx(jx("##DATE= 1", "##END=")), "does not begin with ##TITLE")
  expect_error(ingjdx(jx("##TITLE= t", "##END=", "##X= 1")), "after its last")
  f <- jx("##TITLE= t", "##PEAK ASSIGNMENTS= (XYMA)", "(1, 2)",
          "##RADATA= (R++(A..A))", "##END=")
  expect_error(ingjdx(f), "no table of data")
  expect_error(ingjdx(jx("##TITLE= t", "##XYDATA= (XYW..XYW)", "1",
                         "##END=")), "has the form")
  f <- tempfile()
  writeBin(as.raw(c(1, 0, 2)), f)
  expect_error(ingjdx(f), "not a text file")
  expect_error(ingjdx("no such file"), "not a file that exists")
  expect_error(ingjdx(c("a", "b")), "one file")
  h <- c(jxhead(3, 1, 3), "##XYDATA= (X++(Y..Y))")
  expect_error(ingjdx(jx(h, "##END=")), "holds no data")
  expect_error(ingjdx(jx(h, "J1 2 3", "##END=")), "begin with an abscissa")
  expect_error(ingjdx(jx(h, "1J2", "##END=")), "not a whole value")
  expect_error(ingjdx(jx(h, "1A2TT", "##END=")), "repeat count")
  expect_error(ingjdx(jx(h[1L], "##YFACTOR= x", h[-1L], "1 2 3 4", "##END=")),
               "factor is not a number")
})
