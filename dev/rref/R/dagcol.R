#' Colliders of a directed acyclic graph
#'
#' `dagcol()` lists the colliders of a causal graph: every pair of causes
#' `a -> c <- b` of a common effect `c`. Conditioning on a collider (or on
#' a consequence of it), as a study of arrestees or of convicted people
#' does, opens a path between its causes and makes them associated when
#' they are not (Hernan and Robins 2020, ch. 8; see [colarr()]). A
#' collider whose causes are not adjacent is unshielded, a v-structure:
#' the v-structures and the skeleton of a graph are what the data can
#' tell apart (Verma and Pearl 1990).
#'
#' @details The graph is given by its edges, as the network functions take
#'   them ([ntdeg()]): `from[k] -> to[k]`. Repeated edges count once. The
#'   nodes are numbered in order of first appearance, each edge's `from`
#'   and then its `to`, and the colliders listed by `c` in that order and,
#'   within it, by the pair of causes in that order. The compiled kernel
#'   refuses a graph with a cycle (Kahn's algorithm), a self-loop included.
#'
#' @section Setting and notation:
#'   A directed graph \eqn{G = (V, E)}{G = (V, E)} on the nodes
#'   \eqn{V}{V} of the edges, assumed acyclic; \eqn{\mathrm{pa}(v)}{pa(v)} and
#'   \eqn{\mathrm{de}(v)}{de(v)} the parents and descendants of \eqn{v}{v}.
#'   In symbols, \eqn{(a, c, b)} with \eqn{a \ne b}{a != b} is a collider when
#'   \eqn{a \to c}{a -> c} and \eqn{b \to c}{b -> c} are edges; it is
#'   shielded when \eqn{a \to b}{a -> b} or \eqn{b \to a}{b -> a} is an
#'   edge too. Each unordered pair of causes is listed once.
#'
#'   The list is a property of the graph given, which is an assumption
#'   about causes; the data do not check it.
#'
#'   Errors: `from` and `to` not labels of one length with at least one
#'   edge, or with missing values; a cycle or a self-loop; `triple` not
#'   three labels of nodes of the graph; `x` and `y` not two different
#'   nodes; `adj` not nodes other than `x` and `y`; neither `adj` nor
#'   `find = TRUE` with `x` and `y`; `find` not `TRUE` or `FALSE`; `maxk`
#'   not a whole number from 0 to 10; more than 10000 back-door paths, or
#'   more than 100000 candidate sets.
#'
#' @section Algorithm:
#'   The edges are de-duplicated, the nodes numbered, acyclicity checked
#'   by Kahn's algorithm (\eqn{O(|V| + |E|)}{O(|V| + |E|)}), and for every
#'   node its parents' pairs listed, \eqn{O(\sum_c |\mathrm{pa}(c)|^2)}{O(sum
#'   over c of |pa(c)|^2)}, each checked for an edge between the two. The
#'   back-door part is set out below.
#'
#' @section The back-door criterion:
#'   With `x` and `y`, the function asks whether adjusting for the set
#'   \eqn{Z} = `adj` identifies the effect of `x` on `y`. By the back-door
#'   criterion (Pearl 2009), \eqn{Z} is valid when no member of \eqn{Z} is a
#'   descendant of \eqn{x} and
#'   \eqn{Z} blocks every back-door path, every path between \eqn{x} and
#'   \eqn{y} whose first edge points into \eqn{x}; then
#'   \deqn{P(y \mid do(x)) = \sum_z P(y \mid x, z) P(z).}{P(y | do(x)) =
#'   sum_z P(y | x, z) P(z).}
#'   A path is blocked by \eqn{Z} when one of its inner nodes is a
#'   non-collider on the path (not \eqn{a \to v \leftarrow b}{a -> v <- b})
#'   that is in \eqn{Z}, or a collider on the path that is not in
#'   \eqn{Z} and has no descendant in \eqn{Z} (d-separation; Pearl
#'   2009). The paths are enumerated: every simple path from
#'   \eqn{x} that starts along an edge into \eqn{x} and ends at \eqn{y},
#'   by depth-first search over the neighbours of each node in the order of
#'   `nodes`; the work grows with the number of paths, so graphs with more
#'   than 10000 back-door paths are refused. `valid` is the verdict,
#'   `open` the paths left open, written with arrows (`"Z <- R -> Y"`),
#'   and `desc` the members of \eqn{Z} that descend from \eqn{x}.
#'
#'   With `find = TRUE`, the sets of at most `maxk` nodes that are neither
#'   \eqn{x}, \eqn{y} nor descendants of \eqn{x} are tried by size and,
#'   within a size, in the order of [utils::combn()] on `nodes`; `sets`
#'   lists the valid ones that contain no smaller valid set (the minimal
#'   valid sets up to that size; the empty set when there is no back-door
#'   path). A set of more than `maxk` nodes is never tried, so an empty
#'   `sets` says only that no valid set of that size exists.
#'
#'   The criterion is one sufficient condition: an effect may be
#'   identified by other means (the front-door criterion, instruments, the
#'   general adjustment criterion) when no back-door set exists, and
#'   nothing here asks about those. The verdict concerns the graph as given.
#'
#' Barocas, Hardt and Narayanan (2023, ch. 5, Figure 5.8) give the graph of
#' gender A, department Z, state of residence R and admission Y: Z is a collider
#' of A and R, and conditioning on it opens the path `A -> Z <- R -> Y`.
#'
#' @param from,to The labels of the cause and the effect of each edge:
#'   vectors of the same length (at least one edge) with no missing values.
#' @param triple `NULL` or three labels of nodes, `a`, `c` and `b`: whether
#'   `a -> c <- b` is a collider of the graph, and whether it is shielded.
#' @param x `NULL`, or the exposure: a label of a node (for `print()`, a
#'   `dagcol` result). With `x`, `y` and `adj` all `NULL` and `find =
#'   FALSE`, the defaults, no back-door check is made.
#' @param y `NULL`, or the outcome: a label of a node.
#' @param adj `NULL`, or the adjustment set to check: labels of nodes
#'   other than `x` and `y` (`character(0)` for the empty set). With `NULL`
#'   no set is checked (`find = TRUE` is then needed).
#' @param find `TRUE` to list the minimal valid adjustment sets.
#'   Default `FALSE`.
#' @param maxk The largest set tried by `find`: a whole number from 0 to
#'   10. Default `4`.
#' @inheritParams cemtch
#' @return An object of class `dagcol`, a list: `col`, a data frame with one
#'   row per collider (`a`, `c`, `b` and `shielded`, whether `a` and `b`
#'   are adjacent); `nodes`, the labels in order; `nedge`, the edges once
#'   repeats are merged; and `query`, `NULL` or for `triple` the logical
#'   values `collider` and `shielded`. With `x`, `y` and `adj` also
#'   `valid`, `open` and `desc`; with `find`, `sets`, a list of label vectors.
#' @references Pearl, J. (2009). *Causality: Models, Reasoning, and
#'   Inference* (2nd ed.). Cambridge: Cambridge University Press.
#'   \doi{10.1017/CBO9780511803161}
#'
#'   Verma, T. and Pearl, J. (1990). Equivalence and synthesis of causal
#'   models. *Proceedings of the Sixth Conference on Uncertainty in
#'   Artificial Intelligence*, 255-270. Reprinted in *Probabilistic and
#'   Causal Inference: The Works of Judea Pearl* (2022), 221-236.
#'   \doi{10.1145/3501714.3501732}
#'
#'   Hernan, M. A. and Robins, J. M. (2020). *Causal Inference: What If*.
#'   Boca Raton: Chapman and Hall/CRC. <https://miguelhernan.org/whatifbook>
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [colarr()] for the bias of conditioning on a collider.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # offending and mental illness both raise the chance of arrest; a study
#' # of arrestees conditions on the collider "arrest"
#' g <- dagcol(c("offend", "mental", "policing", "arrest"),
#'             c("arrest", "arrest", "arrest", "record"))
#' g
#' dagcol(c("a", "b", "a"), c("c", "c", "b"), triple = c("a", "c", "b"))$query
#' # the effect of Z on Y with A -> Z, A -> Y, R -> Z, R -> Y
#' g <- dagcol(c("A", "A", "Z", "R", "R"), c("Z", "Y", "Y", "Z", "Y"),
#'             x = "Z", y = "Y", adj = "A", find = TRUE)
#' g$open
#' g$sets
#' @export
dagcol <- function(from, to, triple = NULL, x = NULL, y = NULL, adj = NULL,
                   find = FALSE, maxk = 4) {
  f <- "dagcol"
  .dgedge(from, to, f)
  from <- as.character(from)
  to <- as.character(to)
  nodes <- unique(as.vector(rbind(from, to)))
  r <- .Call(C_clab_r_dagcol, match(from, nodes) - 1L, match(to, nodes) - 1L,
             length(nodes))
  col <- data.frame(a = nodes[r$a + 1L], c = nodes[r$c + 1L],
                    b = nodes[r$b + 1L], shielded = r$sh,
                    stringsAsFactors = FALSE)
  q <- if (is.null(triple)) NULL else .dgtrip(triple, nodes, col, f)
  out <- list(col = col, nodes = nodes, nedge = r$nedge, query = q)
  if (!is.null(x) || !is.null(y) || !is.null(adj) || !isFALSE(find)) {
    out <- c(out, .dgbd(from, to, nodes, x, y, adj, find, maxk, f))
  }
  structure(out, class = "dagcol")
}

#' @rdname dagcol
#' @export
print.dagcol <- function(x, ...) {
  d <- x[["col"]]
  cat("dagcol: ", nrow(d), " colliders among ", length(x[["nodes"]]),
      " nodes, ", sum(!d$shielded), " unshielded (v-structures)\n", sep = "")
  if (nrow(d)) print(d, row.names = FALSE)
  q <- x[["query"]]
  if (!is.null(q)) {
    cat("triple: collider ", q[["collider"]], ", shielded ", q[["shielded"]],
        "\n", sep = "")
  }
  if (!is.null(x[["valid"]])) {
    cat("adjustment set: valid ", x[["valid"]], "\n", sep = "")
    for (p in x[["open"]]) cat("  open: ", p, "\n", sep = "")
    if (length(x[["desc"]])) {
      cat("  descendants of x: ", toString(x[["desc"]]), "\n",
          sep = "")
    }
  }
  if (!is.null(x[["sets"]])) {
    cat("minimal valid sets:", length(x[["sets"]]), "\n")
    for (s in x[["sets"]]) {
      cat("  {", toString(s), "}\n", sep = "")
    }
  }
  invisible(x)
}

#' The back-door check of `adj` and the minimal valid sets (`find`), by
#' enumeration of the back-door paths.
#' @noRd
.dgbd <- function(from, to, nodes, x, y, adj, find, maxk, f) {
  one <- function(v) {
    is.atomic(v) && length(v) == 1L && !is.na(v) && as.character(v) %in% nodes
  }
  if (!one(x) || !one(y) || as.character(x) == as.character(y)) {
    .ckstop(f, paste("`x` and `y` must be two different labels of nodes of",
                     "the graph"))
  }
  xi <- match(as.character(x), nodes)
  yi <- match(as.character(y), nodes)
  if (!is.null(adj)) {
    a <- if (is.atomic(adj)) as.character(adj)
    if (is.null(a) || anyNA(adj) || !all(a %in% nodes) ||
        any(a %in% nodes[c(xi, yi)])) {
      .ckstop(f, paste("`adj` must be labels of nodes of the graph other",
                       "than `x` and `y`"))
    }
  }
  if (!isTRUE(find) && !isFALSE(find)) {
    .ckstop(f, "`find` must be TRUE or FALSE")
  }
  okk <- is.numeric(maxk) && length(maxk) == 1L && !is.na(maxk) &&
    maxk == round(maxk) && maxk >= 0 && maxk <= 10
  if (!okk) .ckstop(f, "`maxk` must be a whole number from 0 to 10")
  if (is.null(adj) && !find) {
    .ckstop(f, "`x` and `y` need `adj` or `find = TRUE`")
  }
  g <- .dggraph(match(from, nodes), match(to, nodes), length(nodes))
  ps <- .dgpaths(g, xi, yi, f)
  out <- list()
  if (!is.null(adj)) {
    z <- sort(unique(match(a, nodes)))
    op <- ps[!vapply(ps, .dgblk, NA, g = g, z = z)]
    out$valid <- !any(z %in% g$de[[xi]]) && !length(op)
    out$open <- vapply(op, .dgtxt, "", g = g, nodes = nodes)
    out$desc <- nodes[intersect(z, g$de[[xi]])]
  }
  if (find) {
    out$sets <- lapply(.dgfind(g, ps, xi, yi, maxk, f), function(s) nodes[s])
  }
  out
}

#' Children, parents, neighbours (in node order) and descendants.
#' @noRd
.dggraph <- function(fi, ti, nn) {
  ch <- lapply(seq_len(nn), function(v) sort(unique(ti[fi == v])))
  pa <- lapply(seq_len(nn), function(v) sort(unique(fi[ti == v])))
  nb <- lapply(seq_len(nn), function(v) sort(unique(c(ch[[v]], pa[[v]]))))
  de <- lapply(seq_len(nn), function(v) {
    s <- integer(0)
    q <- ch[[v]]
    while (length(q)) {
      w <- q[1L]
      q <- q[-1L]
      if (!(w %in% s)) {
        s <- c(s, w)
        q <- c(q, ch[[w]])
      }
    }
    sort(s)
  })
  list(ch = ch, pa = pa, nb = nb, de = de)
}

#' The back-door paths from xi to yi, depth first, neighbours in order.
#' @noRd
.dgpaths <- function(g, xi, yi, f) {
  ps <- list()
  st <- lapply(rev(g$pa[[xi]]), function(p) c(xi, p))
  while (length(st)) {
    p <- st[[length(st)]]
    st[[length(st)]] <- NULL
    v <- p[length(p)]
    if (v == yi) {
      ps[[length(ps) + 1L]] <- p
      if (length(ps) > 10000L) {
        .ckstop(f, paste("the graph has more than 10000 back-door paths",
                         "from `x` to `y`"))
      }
      next
    }
    nx <- setdiff(g$nb[[v]], p)
    for (w in rev(nx)) st[[length(st) + 1L]] <- c(p, w)
  }
  ps
}

#' Whether the set z blocks the path p.
#' @noRd
.dgblk <- function(p, g, z) {
  for (i in seq_len(length(p) - 2L) + 1L) {
    v <- p[i]
    cl <- v %in% g$ch[[p[i - 1L]]] && v %in% g$ch[[p[i + 1L]]]
    if (cl && !(v %in% z) && !any(g$de[[v]] %in% z)) return(TRUE)
    if (!cl && v %in% z) return(TRUE)
  }
  FALSE
}

#' A path as text with its arrows.
#' @noRd
.dgtxt <- function(p, g, nodes) {
  s <- nodes[p[1L]]
  for (i in seq_len(length(p) - 1L)) {
    ar <- if (p[i + 1L] %in% g$ch[[p[i]]]) " -> " else " <- "
    s <- paste0(s, ar, nodes[p[i + 1L]])
  }
  s
}

#' The minimal valid adjustment sets of at most maxk nodes.
#' @noRd
.dgfind <- function(g, ps, xi, yi, maxk, f) {
  cand <- setdiff(seq_along(g$ch), c(xi, yi, g$de[[xi]]))
  ks <- 0:min(maxk, length(cand))
  if (sum(choose(length(cand), ks)) > 1e5) {
    .ckstop(f, "more than 100000 candidate sets: lower `maxk`")
  }
  found <- list()
  for (k in ks) {
    cs <- if (k == 0L) {
      list(integer(0))
    } else {
      lapply(utils::combn(length(cand), k, simplify = FALSE),
             function(i) cand[i])
    }
    for (s in cs) {
      sup <- any(vapply(found, function(t) all(t %in% s), NA))
      # bound to a name: an inline wrapper passed to vapply is what
      # unnecessary_lambda_linter objects to, and Negate() cannot carry the
      # arguments this closes over
      blocked <- function(p) !.dgblk(p, g, s)
      if (!sup && !any(vapply(ps, blocked, NA))) {
        found[[length(found) + 1L]] <- s
      }
    }
  }
  found
}

#' The edges: labels of the same length, at least one, none missing.
#' @noRd
.dgedge <- function(from, to, f) {
  ok <- is.atomic(from) && is.atomic(to) && length(from) == length(to) &&
    length(from) > 0L
  if (!ok) {
    .ckstop(f, paste("`from` and `to` must be labels of the same length, one",
                     "edge each, at least one edge"))
  }
  if (anyNA(from) || anyNA(to)) {
    .ckstop(f, "`from` and `to` must have no missing values")
  }
}

#' Whether the triple a, c, b is a collider among col, and shielded.
#' @noRd
.dgtrip <- function(triple, nodes, col, f) {
  t <- if (is.atomic(triple)) as.character(triple)
  if (length(t) != 3L || anyNA(triple) || !all(t %in% nodes)) {
    .ckstop(f, "`triple` must be three labels of nodes: a, c, b")
  }
  hit <- col$c == t[2L] & ((col$a == t[1L] & col$b == t[3L]) |
                             (col$a == t[3L] & col$b == t[1L]))
  c(collider = any(hit), shielded = any(col$shielded[hit]))
}
