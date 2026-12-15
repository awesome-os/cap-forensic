// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels of enfal() and the files after it in R/ (enforcement, queue and
// fitting helpers) on the svk table; included by rsfk.cpp. Sums in long
// double as R takes them.
#ifndef CLAB_EZK_H
#define CLAB_EZK_H

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <string>
#include <vector>

#include "erk.h"
#include "svk.h"

namespace svk {

// R's sum(): long double accumulation.
inline double ezsum(const std::vector<double> &v) {
  long double s = 0;
  for (double x : v) s += x;
  return static_cast<double>(s);
}

// enfal(): w, total and f (one per site), checked in R; share, exact
// and int by largest remainders, ties to the earlier site.
bool k_enfal(const Node &a, Node &out, std::string &err) {
  std::vector<double> w, f;
  double tot = 0;
  if (!getv(a, "w", w, err) || !getv(a, "f", f, err) || !getd(a, "total", tot, err, 0, HUGE_VAL)) return false;
  const std::size_t n = w.size();
  if (f.size() != n) {
    err = msg("`min` must be one number or one per site, %d", static_cast<int>(n));
    return false;
  }
  const double sw = ezsum(w), h = tot - ezsum(f);
  std::vector<double> q(n), b(n), rem(n), sh(n), ex(n), in(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    q[i] = h * w[i] / sw;
    b[i] = std::floor(q[i] + 1e-9);
    rem[i] = q[i] - b[i];
  }
  const double left = h - ezsum(b);
  std::vector<std::size_t> o(n);
  std::iota(o.begin(), o.end(), 0);
  std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) { return -rem[x] < -rem[y]; });
  for (std::size_t j = 0; left > 0 && j < n && static_cast<double>(j) < std::floor(left); ++j) in[o[j]] = 1;
  for (std::size_t i = 0; i < n; ++i) {
    sh[i] = w[i] / sw;
    ex[i] = f[i] + q[i];
    in[i] = f[i] + b[i] + in[i];
  }
  out = list();
  out.add("share", vec(sh));
  out.add("exact", vec(ex));
  out.add("int", vec(in));
  return true;
}

// erlcost(): lam mu cs cw on cmax, checked in R; the table and the first
// least cost (i from 1).
bool k_erlcost(const Node &a, Node &out, std::string &err) {
  double lam = 0, mu = 0, cs = 0, cw = 0, cmax = 0;
  std::string on;
  if (!getd(a, "lam", lam, err, 0, HUGE_VAL) || !getd(a, "mu", mu, err, 0, HUGE_VAL) ||
      !getd(a, "cs", cs, err, 0, HUGE_VAL) || !getd(a, "cw", cw, err, 0, HUGE_VAL) ||
      !getch(a, "on", {"l", "lq"}, on, err) || !getd(a, "cmax", cmax, err, 1, HUGE_VAL)) {
    return false;
  }
  const erk::Cost o = erk::erlcost(lam / mu, cmax, cs, cw, on == "lq");
  out = list();
  out.add("c", ivec(o.c));
  out.add("l", vec(o.l));
  out.add("lq", vec(o.lq));
  out.add("cost", vec(o.cost));
  out.add("i", ival(static_cast<double>(o.i + 1)));
  return true;
}

// erlmap(): lbar ra mu tgt np plen days, checked in R; per (ra, mu),
// ra fastest, the SIPP staffing on delay run through erltr(): rel,
// pdmax, pdavg, need and big (the probability at nmax).
bool k_erlmap(const Node &a, Node &out, std::string &err) {
  double lbar = 0, tgt = 0, plen = 0;
  int np = 0, days = 0;
  std::vector<double> ra, mu;
  if (!getd(a, "lbar", lbar, err, 0, HUGE_VAL) || !getv(a, "ra", ra, err) || !getv(a, "mu", mu, err) ||
      !getd(a, "tgt", tgt, err, 0, 1) || !geti(a, "np", np, err, 2) ||
      !getd(a, "plen", plen, err, 0, HUGE_VAL) || !geti(a, "days", days, err, 1)) {
    return false;
  }
  const std::size_t J = static_cast<std::size_t>(np);
  const double pi = 3.141592653589793238462643383280;
  std::vector<double> sh(J), gra, gmu, rel, pmx, pav, need, big;
  for (std::size_t j = 0; j < J; ++j) {
    const double dj = static_cast<double>(j + 1);
    sh[j] = np / (2 * pi) * (std::cos(2 * pi * (dj - 1) / np) - std::cos(2 * pi * dj / np));
  }
  for (double m : mu) {
    for (double r : ra) {
      std::vector<double> lam(J), s(J);
      long double ns = 0;
      for (std::size_t j = 0; j < J; ++j) {
        lam[j] = lbar * (1 + r * sh[j]);
        s[j] = erk::w6sipp(lam[j] / m, tgt);
        ns += s[j];
      }
      const double ml = *std::max_element(lam.begin(), lam.end()), mc = *std::max_element(s.begin(), s.end());
      const double nmax = mc + std::ceil(10 * std::sqrt(ml / m)) + 60;
      erk::Tr o;
      if (!erk::erltr(lam, m, s, plen, days, static_cast<std::size_t>(nmax), tgt, o)) {
        err = msg("the rates are too large for the transient solver.");
        return false;
      }
      gra.push_back(r);
      gmu.push_back(m);
      rel.push_back(o.rel);
      pmx.push_back(o.pdmax);
      pav.push_back(o.pdavg);
      need.push_back(static_cast<double>(ns));
      big.push_back(o.big);
    }
  }
  out = list();
  out.add("ra", vec(gra));
  out.add("mu", vec(gmu));
  out.add("rel", vec(rel));
  out.add("pdmax", vec(pmx));
  out.add("pdavg", vec(pav));
  out.add("need", vec(need));
  out.add("big", vec(big));
  return true;
}

// erlpri(): lam (one per class) mu c, checked in R; the non-preemptive
// priority M/M/c queue: sig, wq per class, pw and wfcfs.
bool k_erlpri(const Node &a, Node &out, std::string &err) {
  std::vector<double> l;
  double mu = 0, c = 0;
  if (!getv(a, "lam", l, err) || !getd(a, "mu", mu, err, 0, HUGE_VAL) || !getd(a, "c", c, err, 1, HUGE_VAL)) {
    return false;
  }
  const double sl = ezsum(l), pw = erk::erl1(sl, mu, c, 0, 0)[1];
  const std::size_t n = l.size();
  std::vector<double> sg(n), wq(n);
  long double cs = 0;
  for (std::size_t i = 0; i < n; ++i) {
    cs += l[i];
    sg[i] = static_cast<double>(cs) / (c * mu);
  }
  for (std::size_t i = 0; i < n; ++i) {
    const double s0 = i ? sg[i - 1] : 0;
    wq[i] = pw / (c * mu * (1 - s0) * (1 - sg[i]));
  }
  out = list();
  out.add("sig", vec(sg));
  out.add("wq", vec(wq));
  out.add("pw", num(pw));
  out.add("wfcfs", num(pw / (c * mu - sl)));
  return true;
}

// .erl1() of R/erlq.R: lam mu c t th; the seven values of erk::erl1().
bool k_erl1(const Node &a, Node &out, std::string &err) {
  double lam = 0, mu = 0, c = 0, t = 0, th = 0;
  if (!getd(a, "lam", lam, err, 0, HUGE_VAL) || !getd(a, "mu", mu, err, 0, HUGE_VAL) ||
      !getd(a, "c", c, err, 0, HUGE_VAL) || !getd(a, "t", t, err, 0, HUGE_VAL) ||
      !getd(a, "th", th, err, 0, HUGE_VAL)) {
    return false;
  }
  const std::array<double, 7> r = erk::erl1(lam, mu, c, t, th);
  out = vec(std::vector<double>(r.begin(), r.end()));
  return true;
}

// erlq(): lam mu c (one per period) t th (one per period, 0 for Erlang
// C), checked in R; the n x 7 matrix of erk::erl1() by period.
bool k_erlq(const Node &a, Node &out, std::string &err) {
  std::vector<double> lam, mu, c, th;
  double t = 0;
  if (!getv(a, "lam", lam, err) || !getv(a, "mu", mu, err) || !getv(a, "c", c, err) ||
      !getd(a, "t", t, err, 0, HUGE_VAL) || !getv(a, "th", th, err)) {
    return false;
  }
  const std::size_t n = lam.size();
  if (mu.size() != n || c.size() != n || th.size() != n) {
    err = msg("`mu`, `c` and `th` must have one value per period.");
    return false;
  }
  Mat m(static_cast<int>(n), 7);
  for (std::size_t i = 0; i < n; ++i) {
    const std::array<double, 7> r = erk::erl1(lam[i], mu[i], c[i], t, th[i]);
    for (int j = 0; j < 7; ++j) m(static_cast<int>(i), j) = r[static_cast<std::size_t>(j)];
  }
  out = mnode(m);
  return true;
}

// erlstf()'s search: lam mu th (one per period) t by (1 sl, 2 pw, 3 wq,
// 4 pab) tgt cmax, checked in R; per period the least servers c meeting
// the target and the n x 7 matrix of erk::erl1() there; at (from 1) the
// first period no c up to cmax meets, else 0; beta the Halfin-Whitt
// beta of tgt (by pw; bisection of 1 / (1 + b pnorm(b) / dnorm(b)) on
// [0, 40]).
bool k_erlsrch(const Node &a, Node &out, std::string &err) {
  std::vector<double> lam, mu, th;
  double t = 0, by = 0, tgt = 0, cmax = 0;
  if (!getv(a, "lam", lam, err) || !getv(a, "mu", mu, err) || !getv(a, "th", th, err) ||
      !getd(a, "t", t, err, 0, HUGE_VAL) || !getd(a, "by", by, err, 1, 4) ||
      !getd(a, "tgt", tgt, err, -HUGE_VAL, HUGE_VAL) || !getd(a, "cmax", cmax, err, 1, HUGE_VAL)) {
    return false;
  }
  const std::size_t n = lam.size();
  static const int col[] = {4, 1, 2, 5};
  const int k = static_cast<int>(by);
  std::vector<double> cs(n, NAN);
  Mat m(static_cast<int>(n), 7, NAN);
  int at = 0;
  for (std::size_t i = 0; i < n && !at; ++i) {
    std::array<double, 7> v{};
    const double hi = erk::srch(lam[i], mu[i], t, th[i], static_cast<std::size_t>(col[k - 1]), k == 1, tgt, cmax, v);
    if (hi < 0) {
      err.clear();
      return false;
    }
    if (hi == 0) {
      at = static_cast<int>(i) + 1;
      break;
    }
    cs[i] = hi;
    for (int j = 0; j < 7; ++j) m(static_cast<int>(i), j) = v[static_cast<std::size_t>(j)];
  }
  double beta = NAN;
  if (k == 2) {
    double lo = 0, hi = 40;
    while (hi - lo > 1e-12) {
      const double md = (lo + hi) / 2;
      const double f = 1 / (1 + md * pnorm(md) / dnorm(md));
      if (f > tgt) lo = md; else hi = md;
    }
    beta = (lo + hi) / 2;
  }
  out = list();
  out.add("c", vec(cs));
  out.add("r", mnode(m));
  out.add("at", ival(at));
  out.add("beta", num(beta));
  return true;
}

// .erllag(): lam mu plen lag (mean, max, mix, inf), checked in R; the
// effective arrival rates of lagged SIPP over one cycle of periods.
bool k_erllag(const Node &a, Node &out, std::string &err) {
  std::vector<double> l;
  double mu = 0, plen = 0;
  std::string lag;
  if (!getv(a, "lam", l, err) || !getd(a, "mu", mu, err, 0, HUGE_VAL) ||
      !getd(a, "plen", plen, err, 0, HUGE_VAL) || !getch(a, "lag", {"mean", "max", "mix", "inf"}, lag, err)) {
    return false;
  }
  const std::size_t n = l.size();
  const double dn = static_cast<double>(n);
  std::vector<double> o(n);
  if (lag == "inf") {
    // .erlexpl(): the mean of the infinite-server load over each period
    const double e = std::exp(-mu * plen);
    double m = 0;
    for (std::size_t i = 0; i < n; ++i) m = l[i] / mu + (m - l[i] / mu) * e;
    m = m / (1 - std::exp(-mu * dn * plen));
    for (std::size_t i = 0; i < n; ++i) {
      o[i] = mu * (l[i] / mu + (m - l[i] / mu) * (1 - e) / (mu * plen));
      m = l[i] / mu + (m - l[i] / mu) * e;
    }
  } else {
    // .erlcumf(): the integral from 0 of the cyclic step function of l
    std::vector<double> cum(n + 1, 0.0);
    long double c = 0;
    for (std::size_t i = 0; i < n; ++i) {
      c += static_cast<long double>(l[i]) * plen;
      cum[i + 1] = static_cast<double>(c);
    }
    const double tl = dn * plen;
    const auto f = [&](double x) {
      const double kk = std::floor(x / tl), r = x - kk * tl;
      const double j = std::min(std::floor(r / plen), dn - 1);
      const std::size_t ji = static_cast<std::size_t>(j);
      return kk * cum[n] + cum[ji] + (r - j * plen) * l[ji];
    };
    for (std::size_t i = 0; i < n; ++i) {
      // The pattern repeats every tl, and 1 / mu can be so large that
      // (i * plen - 1 / mu) + plen == (i * plen - 1 / mu) in double.
      // Wrap the start into one cycle first; the difference is unchanged.
      double si = std::fmod(static_cast<double>(i) * plen - 1 / mu, tl);
      if (si < 0) si += tl;
      const double mean = (f(si + plen) - f(si)) / plen;
      if (lag == "mean") {
        o[i] = mean;
        continue;
      }
      std::vector<double> v;
      const double j1 = std::ceil((si + plen) / plen) - 1;
      for (double j = std::floor(si / plen); j <= j1; j += 1) {
        double r = std::fmod(j, dn);
        if (r < 0) r += dn;
        v.push_back(l[static_cast<std::size_t>(r)]);
      }
      bool up = v.size() > 1;
      for (std::size_t q = 1; up && q < v.size(); ++q) up = v[q] - v[q - 1] > 0;
      // An empty window cannot reach max_element: with the wrapped start it
      // should not occur, but keep the interval mean as a safe fallback.
      o[i] = ((lag == "mix" && up) || v.empty())
                 ? mean
                 : *std::max_element(v.begin(), v.end());
    }
  }
  out = vec(o);
  return true;
}

// .erltv(): lam mu cs plen nstep, checked in R; P(delay) over one cycle
// of the M_t/M/c_t queue in its periodic regime (erk::erlrk() from an
// empty system until the day repeats): t, pd, and each period's pmax
// and pavg.
bool k_erltv(const Node &a, Node &out, std::string &err) {
  std::vector<double> lam, cs;
  double mu = 0, plen = 0, ns = 0;
  if (!getv(a, "lam", lam, err) || !getv(a, "cs", cs, err) || !getd(a, "mu", mu, err, 0, HUGE_VAL) ||
      !getd(a, "plen", plen, err, 0, HUGE_VAL) || !getd(a, "nstep", ns, err, 4, 1e4)) {
    return false;
  }
  const std::size_t n = lam.size(), nstep = static_cast<std::size_t>(ns);
  const double ml = *std::max_element(lam.begin(), lam.end()), mc = *std::max_element(cs.begin(), cs.end());
  const double top = std::ceil(mc + ml / mu + 10 * std::sqrt(ml / mu + 1) + 20);
  erk::Rk r;
  if (!erk::erlrk(lam, mu, cs, plen, static_cast<int>(nstep), static_cast<std::size_t>(top), {}, 0, r)) {
    err = msg("the rates are too large for the transient solver.");
    return false;
  }
  std::vector<double> tt(n * nstep), pmax(n), pavg(n);
  for (std::size_t i = 0; i < n; ++i) {
    double mx = -HUGE_VAL;
    long double s = 0;
    for (std::size_t j = 0; j < nstep; ++j) {
      tt[i * nstep + j] = static_cast<double>(i) * plen + static_cast<double>(j) * plen / ns;
      mx = std::max(mx, r.pd[i * nstep + j]);
      s += r.pd[i * nstep + j];
    }
    pmax[i] = mx;
    pavg[i] = static_cast<double>(s / nstep);
  }
  out = list();
  out.add("t", vec(tt));
  out.add("pd", vec(r.pd));
  out.add("pmax", vec(pmax));
  out.add("pavg", vec(pavg));
  return true;
}

// erltr(): lam mu c plen tgt days nmax, checked in R (tgt 0: none); the
// table columns pd lq pst ok, rel pdmax pdavg, the path pt pp pl and big.
bool k_erltr(const Node &a, Node &out, std::string &err) {
  std::vector<double> lam, c;
  double mu = 0, plen = 0, tgt = 0, nmax = 0;
  int days = 0;
  if (!getv(a, "lam", lam, err) || !getv(a, "c", c, err) || !getd(a, "mu", mu, err, 0, HUGE_VAL) ||
      !getd(a, "plen", plen, err, 0, HUGE_VAL) || !getd(a, "tgt", tgt, err, 0, 1) ||
      !geti(a, "days", days, err, 1) || !getd(a, "nmax", nmax, err, 1, HUGE_VAL)) {
    return false;
  }
  erk::Tr o;
  if (!erk::erltr(lam, mu, c, plen, days, static_cast<std::size_t>(nmax), tgt, o)) {
    err = msg("the rates are too large for the transient solver.");
    return false;
  }
  out = list();
  out.add("pd", vec(o.pd));
  out.add("lq", vec(o.lq));
  out.add("pst", vec(o.pst));
  Node ok = vec(o.ok);
  ok.k = Node::LGL;
  out.add("ok", ok);
  out.add("rel", num(o.rel));
  out.add("pdmax", num(o.pdmax));
  out.add("pdavg", num(o.pdavg));
  out.add("pt", vec(o.pt));
  out.add("pp", vec(o.pp));
  out.add("pl", vec(o.pl));
  out.add("big", num(o.big));
  return true;
}

}  // namespace svk

#endif
