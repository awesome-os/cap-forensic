// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// cnsamp() (R/cnsamp.R), ewacc() (R/ewacc.R), glsmch() (R/glsmch.R),
// adhpmi() (R/adhpmi.R), blfeat() (R/blfeat.R), gmmubm() (R/gmmubm.R) and
// dtamet() (R/dtamet.R) for clab_jrun(): the R code in C++, with its checks
// in its words. What R alone does, refused here in words that say so:
// glsmch(sim = ) (R's random streams), gmmubm() without `init` for more
// than one component (R's k-means start), dtamet(method = "ml") (R's
// optim()). bnet() and abcbf() are not here: bnet() takes arrays whose
// dimension names JSON does not carry, abcbf() R functions.
// The arithmetic of adhpmi() is adhk:: (src/adhk.h), of blfeat() frak::
// (src/frak.h).
// Included after jsar.inc (Nv, ckstop, cknum, ckarg) and jx.inc.

namespace fb {

// One number strictly between 0 and 1 (.cnopen(), and the level checks).
inline bool open01(Ctx &c, const Val &o, const char *nm, double &v) {
  Nv d;
  CK(cknum(c, o, nm, d));
  v = d[0];
  if (v <= 0 || v >= 1) return ckstop(c, "`%s` must be one number strictly between 0 and 1", nm);
  return true;
}
inline bool open01d(Ctx &c, const char *nm, double def, double &v) {
  if (!c.has(nm)) {
    v = def;
    return true;
  }
  return open01(c, c[nm], nm, v);
}
// .cknum() of a scalar with its default when left out.
inline bool numd(Ctx &c, const char *nm, double def, double &v, double mn = -HUGE_VAL, double mx = HUGE_VAL,
                 bool positive = false, bool whole = false) {
  Nv d;
  CK(cknumd(c, nm, def, d, mn, mx, positive, whole));
  v = d[0];
  return true;
}
// .ckflag() with its default.
inline bool flg(Ctx &c, const char *nm, bool def, bool &b) {
  if (!c.has(nm)) {
    b = def;
    return true;
  }
  const Val &o = c[nm];
  const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
  if (e->t != Val::BOOL) return ckstop(c, "`%s` must be TRUE or FALSE", nm);
  b = e->b;
  return true;
}
inline Val vbools(const std::vector<char> &x) {
  Val v = varr();
  for (char e : x) v.a.push_back(vbool(e != 0));
  return v;
}
inline Val nv(std::initializer_list<const char *> nm, std::initializer_list<double> x) {
  Val o = varr();
  auto p = x.begin();
  for (const char *k : nm) put(o, k, vnum(*p++));
  return o;
}
// format() of one number as R prints it with 7 significant digits.
inline std::string f7(double x) {
  char b[64];
  std::snprintf(b, sizeof b, "%.7g", x);
  return b;
}
inline double lbeta(double a, double b) { return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b); }
inline double lchoose(double n, double k) {
  return std::lgamma(n + 1) - std::lgamma(k + 1) - std::lgamma(n - k + 1);
}
inline double plogis(double x) { return 1 / (1 + std::exp(-x)); }
// dbinom(k, n, p, log = TRUE) for whole k, n.
inline double ldbinom(double k, double n, double p) {
  if (p == 0) return k == 0 ? 0 : -HUGE_VAL;
  if (p == 1) return k == n ? 0 : -HUGE_VAL;
  return lchoose(n, k) + k * std::log(p) + (n - k) * std::log1p(-p);
}

// Consignment inspection.

// .cnh2() and .cnreq() (src/frak.h), with clab's distribution functions
inline const frak::Cnf &cnf() {
  static const frak::Cnf f = {[](double x, double a, double b) { return clab_pbeta(x, a, b, 0); },
                              [](double n, double k) { return lchoose(n, k); },
                              [](double a, double b) { return lbeta(a, b); }};
  return f;
}
inline double cnh2(double z, double n, double thr, double a, double b, double nc) {
  return frak::cnh2(z, n, thr, a, b, nc, cnf());
}
inline double cnreq(double thr, double a, double b, double nc, double prob) {
  return frak::cnreq(thr, a, b, nc, prob, cnf());
}

bool cnsamp(Ctx &c, Val &out) {
  Nv d;
  CK(cknum(c, c["n"], "n", d, true, 0, HUGE_VAL, false, true));
  const double n = d[0];
  CK(cknum(c, c["z"], "z", d, true, 0, HUGE_VAL, false, true));
  const double z = d[0];
  if (z > n) return ckstop(c, "`z` must be at most `n`");
  double thr = 0, prob = 0, a = 0, b = 0;
  CK(open01d(c, "thr", 0.95, thr));
  CK(open01d(c, "prob", 0.95, prob));
  CK(numd(c, "a", 1, a, -HUGE_VAL, HUGE_VAL, true));
  CK(numd(c, "b", 1, b, -HUGE_VAL, HUGE_VAL, true));
  Nv ls;
  if (c.has("loss")) {
    CK(cknum(c, c["loss"], "loss", ls, false, -HUGE_VAL, HUGE_VAL, true));
  } else {
    ls.v = {1, 1};
  }
  if (ls.n() != 2) return ckstop(c, "`loss` must be two numbers");
  double nc = -1;
  if (c.has("nc")) {
    CK(cknum(c, c["nc"], "nc", d, true, 1, 1e6, false, true));
    nc = d[0];
    if (nc < n) return ckstop(c, "`nc` must be at least `n`");
  }
  const double p0 = cnh2(0, 0, thr, a, b, nc), p1 = cnh2(z, n, thr, a, b, nc);
  const double e0[2] = {p0 * ls[0], (1 - p0) * ls[1]}, e1[2] = {p1 * ls[0], (1 - p1) * ls[1]};
  auto dc = [](const double *e) { return e[1] < e[0] ? "d2" : "d1"; };
  put(out, "prior", nv({"h1", "h2"}, {1 - p0, p0}));
  put(out, "post", nv({"h1", "h2"}, {1 - p1, p1}));
  put(out, "el0", nv({"d1", "d2"}, {e0[0], e0[1]}));
  put(out, "el", nv({"d1", "d2"}, {e1[0], e1[1]}));
  put(out, "dec0", vstr(dc(e0)));
  put(out, "dec", vstr(dc(e1)));
  put(out, "evpi", vnum(std::min(e1[0], e1[1])));
  put(out, "vsi", vnum(std::min(e0[0], e0[1]) - std::min(e1[0], e1[1])));
  put(out, "nreq", vnum(cnreq(thr, a, b, nc, prob)));
  return true;
}

// Eyewitness accuracy.

bool ewacc(Ctx &c, Val &out) {
  bool narm = false;
  CK(flg(c, "narm", false, narm));
  double level = 0;
  if (c.has("level")) {
    Nv d;
    CK(cknum(c, c["level"], "level", d));
    level = d[0];
    if (level <= 0 || level >= 1) return ckstop(c, "`level` must be one number strictly between 0 and 1");
  } else {
    level = 0.95;
  }
  // x: TRUE/FALSE or numbers, null missing
  const Val &xo = c["x"];
  std::vector<double> x;
  bool okx = xo.t != Val::NUL && xo.t != Val::OBJ;
  const std::size_t nx = vlen(xo);
  for (std::size_t i = 0; okx && i < nx; ++i) {
    const Val &e = xo.t == Val::ARR ? xo.a[i] : xo;
    double t = 0;
    if (e.t == Val::BOOL) x.push_back(e.b ? 1 : 0);
    else if (e.t == Val::NUM) x.push_back(e.n);
    else if (e.t == Val::NUL) x.push_back(NA);
    else if (snum(e, t)) x.push_back(t);
    else okx = false;
  }
  if (!okx || x.empty()) return ckstop(c, "`x` must be TRUE or FALSE, or 1 or 0, one per witness");
  const std::size_t n = x.size();
  static const char *const pn[] = {"p1", "p2", "a1"};
  std::vector<double> v[3];
  for (int k = 0; k < 3; ++k) {
    const Val &o = c[pn[k]];
    Dv d;
    if (o.t == Val::NUL || readd(o, d) != NUM || (d.n() != 1 && d.n() != n)) {
      return ckstop(c, "`%s` must be numbers, one or one per witness (%d)", pn[k], sat<int>(n));
    }
    for (std::size_t i = 0; i < n; ++i) v[k].push_back(d.v[d.n() == 1 ? 0 : i]);
  }
  std::vector<char> keep(n, 1);
  bool miss = false;
  for (std::size_t i = 0; i < n; ++i) {
    if (std::isnan(x[i]) || std::isnan(v[0][i]) || std::isnan(v[1][i]) || std::isnan(v[2][i])) {
      keep[i] = 0;
      miss = true;
    }
  }
  if (miss && !narm) return ckstop(c, "missing values: give `narm = TRUE` to drop those witnesses");
  std::vector<double> X, P1, P2, A1;
  for (std::size_t i = 0; i < n; ++i) {
    if (!keep[i]) continue;
    X.push_back(x[i]);
    P1.push_back(v[0][i]);
    P2.push_back(v[1][i]);
    A1.push_back(v[2][i]);
  }
  if (X.empty()) return ckstop(c, "no witnesses left");
  for (double e : X) {
    if (e != 0 && e != 1) return ckstop(c, "`x` must be 1 or 0, TRUE or FALSE");
  }
  const std::vector<double> *pv[3] = {&P1, &P2, &A1};
  for (int k = 0; k < 3; ++k) {
    for (double e : *pv[k]) {
      if (!std::isfinite(e)) return ckstop(c, "`%s` must be finite, with no missing values", pn[k]);
    }
    for (double e : *pv[k]) {
      if (e < 0 || e > 1) return ckstop(c, "`%s` must be between 0 and 1", pn[k]);
    }
  }
  const std::size_t m = X.size();
  for (std::size_t i = 0; i < m; ++i) {
    if (P1[i] + P2[i] > 1 + 1e-12) return ckstop(c, "`p1 + p2` must be at most 1");
  }
  std::vector<double> a(m), b(m);
  bool allz = true;
  for (std::size_t i = 0; i < m; ++i) {
    a[i] = 1 - A1[i];
    b[i] = P1[i] + P2[i] + A1[i] - 1;
    allz = allz && b[i] == 0;
  }
  if (allz) return ckstop(c, "every witness has p1 + p2 + a1 = 1: theta is not identified");
  auto ll = [&](double t) {
    double s = 0;
    for (std::size_t i = 0; i < m; ++i) {
      const double p = a[i] + b[i] * t;
      s += X[i] == 1 ? std::log(p) : std::log1p(-p);
    }
    return s;
  };
  if (!std::isfinite(ll(0)) && !std::isfinite(ll(1)) && !std::isfinite(ll(0.5))) {
    return ckstop(c, "a witness made a choice of probability 0 for every theta");
  }
  auto sc = [&](double t) {
    double s = 0;
    for (std::size_t i = 0; i < m; ++i) {
      const double p = a[i] + b[i] * t;
      s += b[i] == 0 ? 0 : (X[i] == 1 ? b[i] / p : -b[i] / (1 - p));
    }
    return s;
  };
  double th = 0;
  if (sc(0) <= 0) {
    th = 0;
  } else if (sc(1) >= 0) {
    th = 1;
  } else {
    double lo = 0, hi = 1;
    while (hi - lo > 1e-14) {
      const double md = (lo + hi) / 2;
      if (sc(md) > 0) lo = md;
      else hi = md;
    }
    th = (lo + hi) / 2;
  }
  const double l0 = ll(th);
  double info = 0;
  for (std::size_t i = 0; i < m; ++i) {
    const double p = a[i] + b[i] * th;
    info += b[i] * b[i] * (X[i] == 1 ? 1 / (p * p) : 1 / ((1 - p) * (1 - p)));
  }
  const double se = th > 0 && th < 1 ? 1 / std::sqrt(info) : NA;
  const double q = clab_qchisq(level, 1, 1);
  auto dv = [&](double t) { return 2 * (l0 - ll(t)) - q; };
  auto end = [&](double e) {
    if (e == th) return e;
    const double de = dv(e);
    if (std::isfinite(de) && de <= 0) return e;
    // the root between th (dv < 0) and e (dv > 0), by bisection
    double lo = std::min(th, e), hi = std::max(th, e);
    const bool up = e > th;
    while (hi - lo > 1e-14) {
      const double md = (lo + hi) / 2;
      double d = dv(md);
      if (!std::isfinite(d)) d = 1e300;
      if ((d > 0) == up) hi = md;
      else lo = md;
    }
    return (lo + hi) / 2;
  };
  std::vector<double> acc(m);
  for (std::size_t i = 0; i < m; ++i) acc[i] = P1[i] * th + A1[i] * (1 - th);
  put(out, "theta", vnum(th));
  put(out, "se", vnum(se));
  put(out, "ci", nv({"lo", "hi"}, {end(0), end(1)}));
  put(out, "acc", vauto(acc));
  put(out, "loglik", vnum(l0));
  put(out, "n", vnum(static_cast<double>(m)));
  return true;
}

// Glass.

// A numeric matrix (array of rows, or data frame as an object of columns,
// or a vector: nr = 1 when asked) with its column names.
struct Mx {
  std::vector<double> v;  // column-major
  int nr = 0, nc = 0;
  std::vector<std::string> nm;
  double at(int i, int j) const { return v[sat<std::size_t>(i) + sat<std::size_t>(nr) * sat<std::size_t>(j)]; }
};
inline bool rdmat(Ctx &c, const Val &o0, const char *nm, Mx &m, bool vec) {
  m = Mx();
  if (o0.t == Val::OBJ && !o0.a.empty() && (o0.a[0].t == Val::ARR || o0.a[0].t == Val::NUM)) m.nm = o0.k;
  const Val o = asmat(o0);
  if (!isnum(o) && !(o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR)) {
    return ckstop(c, "`%s` must be finite numbers with no missing values", nm);
  }
  if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR) {
    int d[2] = {-1, -1};
    if (!shape(o, 2, d, 0)) return ckstop(c, "`%s` must be finite numbers with no missing values", nm);
    m.v.assign(sat<std::size_t>(d[0]) * sat<std::size_t>(d[1]), 0.0);
    bool bad = false;
    fill(o, 2, d, 0, 0, 1, m.v, bad, false);
    if (bad) return ckstop(c, "`%s` must be finite numbers with no missing values", nm);
    m.nr = d[0];
    m.nc = d[1];
    return true;
  }
  Dv t;
  readd(o, t);
  for (double x : t.v) {
    if (!std::isfinite(x)) return ckstop(c, "`%s` must be finite numbers with no missing values", nm);
  }
  // a vector: one row of r (matrix(r, nrow = 1)); for k not a matrix (0 rows)
  m.v = t.v;
  m.nr = vec ? 1 : 0;
  m.nc = vec ? sat<int>(t.n()) : 0;
  return true;
}

// Cholesky of a p x p column-major matrix (lower L, a = L L'); false when
// not positive definite.
inline bool chol(const std::vector<double> &a, int p, std::vector<double> &l) {
  l.assign(a.size(), 0.0);
  for (int j = 0; j < p; ++j) {
    double s = a[sat<std::size_t>(j + p * j)];
    for (int k = 0; k < j; ++k) s -= l[sat<std::size_t>(j + p * k)] * l[sat<std::size_t>(j + p * k)];
    if (!(s > 0)) return false;
    const double d = std::sqrt(s);
    l[sat<std::size_t>(j + p * j)] = d;
    for (int i = j + 1; i < p; ++i) {
      double t = a[sat<std::size_t>(i + p * j)];
      for (int k = 0; k < j; ++k) t -= l[sat<std::size_t>(i + p * k)] * l[sat<std::size_t>(j + p * k)];
      l[sat<std::size_t>(i + p * j)] = t / d;
    }
  }
  return true;
}

bool glsmch(Ctx &c, Val &out) {
  int mt = 0;
  CK(ckarg(c, "mthd", {"astm", "t", "t2"}, mt));
  double nsd = 0, rsd = 0, level = 0;
  CK(numd(c, "nsd", 4, nsd, -HUGE_VAL, HUGE_VAL, true));
  CK(numd(c, "rsd", 0.03, rsd, 0));
  if (c.has("level")) {
    CK(numd(c, "level", 0.95, level));
    if (level <= 0 || level >= 1) return ckstop(c, "`level` must be one number strictly between 0 and 1");
  } else {
    level = 0.95;
  }
  bool lg = false;
  CK(flg(c, "log", false, lg));
  Mx k, r;
  CK(rdmat(c, c["k"], "k", k, false));
  if (k.nr < 2) return ckstop(c, "`k` must be a matrix with at least two replicates (rows)");
  CK(rdmat(c, c["r"], "r", r, true));
  if (r.nc != k.nc) return ckstop(c, "`r` must have one column per element of `k` (%d)", k.nc);
  static const char *const mn[] = {"astm", "t", "t2"};
  if (mt != 0 && r.nr < 2) return ckstop(c, "`r` must hold at least two replicates for mthd = \"%s\"", mn[mt]);
  if (lg) {
    for (double x : k.v) {
      if (x <= 0) return ckstop(c, "concentrations must be positive with `log = TRUE`");
    }
    for (double x : r.v) {
      if (x <= 0) return ckstop(c, "concentrations must be positive with `log = TRUE`");
    }
    for (double &x : k.v) x = std::log(x);
    for (double &x : r.v) x = std::log(x);
  }
  if (c.has("sim")) return ckstop(c, "`sim` (simulated match rates) is computed in R only");
  const int m = k.nr, n = r.nr, p = k.nc;
  std::vector<double> xb(p), yb(p), sx(p), lo(p), hi(p);
  std::vector<char> o(p);
  for (int j = 0; j < p; ++j) {
    double s = 0;
    for (int i = 0; i < m; ++i) s += k.at(i, j);
    xb[j] = s / m;
    s = 0;
    for (int i = 0; i < n; ++i) s += r.at(i, j);
    yb[j] = s / n;
    s = 0;
    for (int i = 0; i < m; ++i) s += (k.at(i, j) - xb[j]) * (k.at(i, j) - xb[j]);
    sx[j] = std::sqrt(s / (m - 1));
  }
  Val t2;  // null unless t2
  bool match = true;
  if (mt == 0) {
    for (int j = 0; j < p; ++j) {
      const double s = std::max(lg ? rsd : rsd * std::fabs(xb[j]), sx[j]);
      lo[j] = xb[j] - nsd * s;
      hi[j] = xb[j] + nsd * s;
      o[j] = yb[j] < lo[j] || yb[j] > hi[j];
      match = match && !o[j];
    }
  } else {
    const int df = m + n - 2;
    std::vector<double> sp(sat<std::size_t>(p) * p, 0.0), dl(p);
    for (int j = 0; j < p; ++j) dl[j] = xb[j] - yb[j];
    for (int a = 0; a < p; ++a) {
      for (int b = 0; b < p; ++b) {
        double s = 0;
        for (int i = 0; i < m; ++i) s += (k.at(i, a) - xb[a]) * (k.at(i, b) - xb[b]);
        for (int i = 0; i < n; ++i) s += (r.at(i, a) - yb[a]) * (r.at(i, b) - yb[b]);
        sp[sat<std::size_t>(a + p * b)] = s / df;
      }
    }
    const double qt = clab_qt((1 + level) / 2, df, 1);
    for (int j = 0; j < p; ++j) {
      const double h = qt * std::sqrt(sp[sat<std::size_t>(j + p * j)] * (1.0 / m + 1.0 / n));
      lo[j] = dl[j] - h;
      hi[j] = dl[j] + h;
      o[j] = lo[j] > 0 || hi[j] < 0;
      match = match && !o[j];
    }
    if (mt == 2) {
      if (df < p) {
        return ckstop(c, "Hotelling's T2 needs at least %d replicates in all (elements + 2), not %d", p + 2, m + n);
      }
      std::vector<double> L;
      double mxd = 0;
      for (int j = 0; j < p; ++j) mxd = std::max(mxd, sp[sat<std::size_t>(j + p * j)]);
      bool okc = chol(sp, p, L);
      double mnd = HUGE_VAL;
      if (okc) {
        for (int j = 0; j < p; ++j) mnd = std::min(mnd, L[sat<std::size_t>(j + p * j)]);
      }
      if (!okc || mnd * mnd < 1e-12 * mxd) return ckstop(c, "the pooled covariance matrix is singular");
      // z = L^{-1} d
      std::vector<double> zz(p);
      for (int i = 0; i < p; ++i) {
        double s = dl[i];
        for (int j = 0; j < i; ++j) s -= L[sat<std::size_t>(i + p * j)] * zz[j];
        zz[i] = s / L[sat<std::size_t>(i + p * i)];
      }
      double ss = 0;
      for (double e : zz) ss += e * e;
      const double tt = static_cast<double>(m) * n / (m + n) * ss;
      const double d2 = m + n - p - 1;
      const double f = d2 / (static_cast<double>(df) * p) * tt;
      const double pv = clab_pf(f, p, d2, 0);
      match = pv > 1 - level;
      t2 = nv({"stat", "f", "df1", "df2", "p"}, {tt, f, static_cast<double>(p), d2, pv});
    }
  }
  std::vector<std::string> el = k.nm;
  if (el.size() != sat<std::size_t>(p)) {
    el.clear();
    for (int j = 0; j < p; ++j) el.push_back("V" + std::to_string(j + 1));
  }
  Val tab;
  put(tab, "elem", vstrs(el));
  put(tab, "mean", vnums(xb));
  put(tab, "sd", vnums(sx));
  put(tab, "lo", vnums(lo));
  put(tab, "hi", vnums(hi));
  put(tab, "r", vnums(yb));
  put(tab, "out", vbools(o));
  put(out, "tab", tab);
  put(out, "match", vbool(match));
  put(out, "t2", t2);
  put(out, "rate", Val());
  return true;
}

// Insect age.

bool adhpmi(Ctx &c, Val &out) {
  int me = 0;
  CK(ckarg(c, "method", {"adh", "curve"}, me));
  Nv tp;
  CK(cknum(c, c["temp"], "temp", tp, false));
  double dt = 1;
  CK(numd(c, "dt", 1, dt, -HUGE_VAL, HUGE_VAL, true));
  const std::size_t n = tp.n();
  if (me == 0) {
    if (!c.has("ldt")) return ckstop(c, "`ldt` must be given for method = \"adh\"");
    double ldt = 0;
    CK(numd(c, "ldt", 0, ldt));
    double udt = HUGE_VAL;
    if (c.has("udt")) {
      udt = val1(c["udt"]);
      if (std::isnan(udt) || udt <= ldt) return ckstop(c, "`udt` must be one number above `ldt`");
    }
    std::vector<double> rq0, bf(n);
    for (std::size_t i = 0; i < n; ++i) bf[i] = (static_cast<double>(i) + 1) * dt;
    Nv rq;
    if (c.has("req")) CK(cknum(c, c["req"], "req", rq, false, -HUGE_VAL, HUGE_VAL, true));
    const adhk::Adh ad = adhk::adh(tp.v, dt, ldt, udt, c.has("req") ? rq.v : rq0);
    const std::vector<double> &a = ad.a;
    Val tab;
    put(tab, "before", vnums(bf));
    put(tab, "adh", vnums(a));
    put(out, "adh", tab);
    put(out, "start", c.has("req") ? vauto(ad.st) : Val());
    return true;
  }
  bool post = false, pna = true;
  if (c.has("post")) {
    const Val &o = c["post"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (e->t != Val::BOOL && e->t != Val::NUL) return ckstop(c, "`post` must be TRUE, FALSE or NA");
    if (e->t == Val::BOOL) {
      pna = false;
      post = e->b;
    }
  }
  std::size_t nm = n;
  if (c.has("nmax")) {
    double v = 0;
    CK(numd(c, "nmax", 1, v, 1, HUGE_VAL, false, true));
    nm = std::min(n, static_cast<std::size_t>(v));
  }
  if (!c.has("curv") || !c.has("tc") || !c.has("tg")) {
    return ckstop(c, "`curv`, `tc` and `tg` must be given for method = \"curve\"");
  }
  Nv tc, tg, cv;
  CK(cknum(c, c["tc"], "tc", tc, false));
  CK(cknum(c, c["tg"], "tg", tg, false));
  bool inc = tg.n() >= 2;
  for (std::size_t i = 1; inc && i < tg.n(); ++i) inc = tg[i] > tg[i - 1];
  if (!inc) return ckstop(c, "`tg` must be at least two increasing times");
  for (std::size_t i = 1; i < tc.n(); ++i) {
    if (!(tc[i] > tc[i - 1])) return ckstop(c, "`tc` must be increasing");
  }
  const std::size_t K = tc.n(), G = tg.n();
  const Val &co = c["curv"];
  int cd[2] = {-1, -1};
  bool okc = co.t == Val::ARR && !co.a.empty() && co.a[0].t == Val::ARR && shape(co, 2, cd, 0);
  if (okc) {
    cv.v.assign(sat<std::size_t>(cd[0]) * sat<std::size_t>(cd[1]), 0.0);
    bool bad = false;
    fill(co, 2, cd, 0, 0, 1, cv.v, bad, true);
    for (double x : cv.v) okc = okc && !std::isnan(x);
  }
  if (!okc || sat<std::size_t>(cd[0]) != G || sat<std::size_t>(cd[1]) != K) {
    return ckstop(c, "`curv` must be a %d by %d numeric matrix (`tg` by `tc`)", sat<int>(G), sat<int>(K));
  }
  for (double t : tp.v) {
    if (t < tc[0] || t > tc[K - 1]) {
      return ckstop(c, "every temperature must lie within `tc` (%s to %s)", f7(tc[0]).c_str(),
                    f7(tc[K - 1]).c_str());
    }
  }
  Nv y;
  CK(cknum(c, c["y"], "y", y, false));
  const adhk::Crv cr = adhk::curve(tp.v, dt, cv.v, tc.v, tg.v, y.v, pna ? -1 : post ? 1 : 0, nm);
  std::vector<double> bf(nm);
  for (std::size_t j = 0; j < nm; ++j) bf[j] = static_cast<double>(j + 1) * dt;
  const double st = cr.st, ln = cr.ln;
  const std::vector<double> &len = cr.len, &crit = cr.crit;
  const std::vector<char> &fl = cr.fl, &ok = cr.ok;
  put(out, "start", vnum(st));
  put(out, "len", vnum(ln));
  Val tab;
  put(tab, "before", vnums(bf));
  put(tab, "len", vnums(len));
  put(tab, "post", vbools(fl));
  put(tab, "crit", vnums(crit));
  put(tab, "ok", vbools(ok));
  put(out, "prof", tab);
  return true;
}

// Bullets.

inline bool blvec(Ctx &c, const char *nm, std::vector<double> &v) {
  const Val &o = c[nm];
  Dv d;
  if (o.t == Val::NUL || o.t == Val::OBJ || readd(o, d) != NUM || d.n() < 1) {
    return ckstop(c, "`%s` must be numbers (missing values allowed)", nm);
  }
  for (double x : d.v) {
    if (std::isinf(x)) return ckstop(c, "`%s` must be numbers (missing values allowed)", nm);
  }
  v = d.v;
  return true;
}

bool blfeat(Ctx &c, Val &out) {
  bool any = false;
  if (c.has("a") || c.has("b")) {
    any = true;
    std::vector<double> a, b;
    CK(blvec(c, "a", a));
    CK(blvec(c, "b", b));
    const long na = sat<long>(a.size()), nb = sat<long>(b.size());
    long L = std::min(na, nb) / 2;
    if (c.has("maxlag")) {
      double v = 0;
      CK(numd(c, "maxlag", 0, v, 0, static_cast<double>(std::max(na, nb) - 1), false, true));
      L = sat<long>(v);
    }
    const frak::Bls st = frak::blsig(a, b, L);
    const std::vector<double> &lg = st.lg, &r = st.r, &cnt = st.n, &dd = st.d;
    std::size_t best = r.size();
    for (std::size_t i = 0; i < r.size(); ++i) {
      if (std::isnan(r[i])) continue;
      if (best == r.size() || r[i] > r[best] ||
          (r[i] == r[best] && (std::fabs(lg[i]) < std::fabs(lg[best]) ||
                               (std::fabs(lg[i]) == std::fabs(lg[best]) && lg[i] < lg[best])))) {
        best = i;
      }
    }
    if (best == r.size()) {
      return ckstop(c, "no shift has three overlapping present pairs with variation in both signatures");
    }
    put(out, "ccf", vnum(r[best]));
    put(out, "lag", vnum(lg[best]));
    put(out, "d", vnum(dd[best]));
    put(out, "n", vnum(cnt[best]));
    Val tab;
    put(tab, "lag", vnums(lg));
    put(tab, "ccf", vnums(r));
    put(tab, "n", vnums(cnt));
    put(out, "prof", tab);
  }
  if (c.has("scr")) {
    any = true;
    const Val &o = c["scr"];
    int d[2] = {-1, -1};
    std::vector<double> s;
    bool ok = o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR && shape(o, 2, d, 0) && d[0] == d[1] && d[0] > 0;
    if (ok) {
      s.assign(sat<std::size_t>(d[0]) * sat<std::size_t>(d[1]), 0.0);
      bool bad = false;
      fill(o, 2, d, 0, 0, 1, s, bad, true);
      for (double x : s) ok = ok && !std::isnan(x);
    }
    if (!ok) return ckstop(c, "`scr` must be a square numeric matrix with no missing values");
    const int p = d[0];
    const std::vector<double> sa = frak::blsam(s, sat<std::size_t>(p));
    std::vector<std::string> nm;
    for (int k = 0; k < p; ++k) nm.push_back(std::to_string(k));
    int km = 0;
    for (int k = 1; k < p; ++k) {
      if (sa[k] > sa[km]) km = k;
    }
    put(out, "sa", nvec(nm, sa.data()));
    put(out, "sam", vnum(sa[km]));
    put(out, "kmax", vnum(km));
  }
  if (!any) return ckstop(c, "give two signatures `a` and `b`, or `scr`");
  return true;
}

// GMM-UBM.

inline bool gumat(Ctx &c, const char *nm, int d, Mx &m) {
  m = Mx();
  const Val o = asmat(c[nm]);
  const bool mat = o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR;
  if (mat) {
    int dm[2] = {-1, -1};
    bool ok = shape(o, 2, dm, 0) && dm[0] > 0;
    if (ok) {
      m.v.assign(sat<std::size_t>(dm[0]) * sat<std::size_t>(dm[1]), 0.0);
      bool bad = false;
      fill(o, 2, dm, 0, 0, 1, m.v, bad, false);
      ok = !bad;
    }
    if (!ok) return ckstop(c, "`%s` must be a numeric matrix of finite values", nm);
    m.nr = dm[0];
    m.nc = dm[1];
  } else {
    Dv t;
    if (d != 1 || o.t == Val::NUL || readd(o, t) != NUM || t.n() < 1) {
      return ckstop(c, "`%s` must be a numeric matrix of finite values", nm);
    }
    for (double x : t.v) {
      if (!std::isfinite(x)) return ckstop(c, "`%s` must be a numeric matrix of finite values", nm);
    }
    m.v = t.v;
    m.nr = sat<int>(t.n());
    m.nc = 1;
  }
  if (d > 0 && m.nc != d) return ckstop(c, "`%s` must have the %d columns of `bg`", nm, d);
  return true;
}

struct Gm {
  std::vector<double> w, mu, v;  // g; g x d column-major
  int g = 0, d = 0;
};

// log mixture densities ll (n) and log responsibilities lr (n x g).
inline void gulp(const Mx &x, const Gm &m, std::vector<double> &ll, std::vector<double> &lr) {
  const int n = x.nr, g = m.g, d = m.d;
  ll.assign(n, 0.0);
  lr.assign(sat<std::size_t>(n) * g, 0.0);
  std::vector<double> lc(g);
  for (int k = 0; k < g; ++k) {
    double s = 0;
    for (int j = 0; j < d; ++j) s += std::log(2 * 3.141592653589793 * m.v[sat<std::size_t>(k + g * j)]);
    lc[k] = s;
  }
  for (int i = 0; i < n; ++i) {
    double mx = -HUGE_VAL;
    for (int k = 0; k < g; ++k) {
      double z = 0;
      for (int j = 0; j < d; ++j) {
        const double e = x.at(i, j) - m.mu[sat<std::size_t>(k + g * j)];
        z += e * e / m.v[sat<std::size_t>(k + g * j)];
      }
      const double lp = std::log(m.w[k]) - 0.5 * (z + lc[k]);
      lr[sat<std::size_t>(i + n * k)] = lp;
      mx = std::max(mx, lp);
    }
    double s = 0;
    for (int k = 0; k < g; ++k) s += std::exp(lr[sat<std::size_t>(i + n * k)] - mx);
    ll[i] = mx + std::log(s);
    for (int k = 0; k < g; ++k) lr[sat<std::size_t>(i + n * k)] -= ll[i];
  }
}

inline double mean(const std::vector<double> &v) {
  double s = 0;
  for (double e : v) s += e;
  return s / static_cast<double>(v.size());
}

bool gmmubm(Ctx &c, Val &out) {
  Mx bg, kn, q;
  CK(gumat(c, "bg", 0, bg));
  CK(gumat(c, "kn", bg.nc, kn));
  CK(gumat(c, "q", bg.nc, q));
  double g0 = 8, tau = 16, maxit = 200, tol = 1e-8, vfl = 1e-3;
  CK(numd(c, "g", 8, g0, 1, HUGE_VAL, false, true));
  CK(numd(c, "tau", 16, tau, 0));
  CK(numd(c, "maxit", 200, maxit, 1, HUGE_VAL, false, true));
  CK(numd(c, "tol", 1e-8, tol, -HUGE_VAL, HUGE_VAL, true));
  CK(numd(c, "vfl", 1e-3, vfl, 0, 1));
  if (vfl >= 1) return ckstop(c, "`vfl` must be below 1");
  const int n = bg.nr, d = bg.nc, g = sat<int>(g0);
  std::vector<double> v0(d), cm(d);
  for (int j = 0; j < d; ++j) {
    double s = 0;
    for (int i = 0; i < n; ++i) s += bg.at(i, j);
    cm[j] = s / n;
    double t = 0;
    for (int i = 0; i < n; ++i) t += (bg.at(i, j) - cm[j]) * (bg.at(i, j) - cm[j]);
    v0[j] = n > 1 ? t / (n - 1) * (n - 1) / n : NaN;
  }
  for (double e : v0) {
    if (!(e > 0)) return ckstop(c, "a column of `bg` has no variation");
  }
  {
    std::vector<std::vector<double>> rows(n, std::vector<double>(d));
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < d; ++j) rows[i][j] = bg.at(i, j);
    }
    std::sort(rows.begin(), rows.end());
    const int un = sat<int>(std::unique(rows.begin(), rows.end()) - rows.begin());
    if (un < g) return ckstop(c, "`bg` must have at least `g` (%d) distinct rows", g);
  }
  Gm m;
  m.g = g;
  m.d = d;
  if (c.has("init")) {
    Mx in;
    const Val &o = c["init"];
    int dm[2] = {-1, -1};
    bool ok = o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR && shape(o, 2, dm, 0) && dm[0] == g && dm[1] == d;
    if (ok) {
      m.mu.assign(sat<std::size_t>(g) * d, 0.0);
      bool bad = false;
      fill(o, 2, dm, 0, 0, 1, m.mu, bad, false);
      ok = !bad;
    }
    if (!ok) return ckstop(c, "`init` must be a %d by %d numeric matrix", g, d);
  } else if (g == 1) {
    m.mu = cm;
  } else {
    return ckstop(c, "`init` is needed outside R: R starts from k-means, give a %d by %d matrix of means", g, d);
  }
  m.w.assign(g, 1.0 / g);
  m.v.assign(sat<std::size_t>(g) * d, 0.0);
  std::vector<double> fl(d);
  for (int j = 0; j < d; ++j) {
    fl[j] = vfl * v0[j];
    for (int k = 0; k < g; ++k) m.v[sat<std::size_t>(k + g * j)] = v0[j];
  }
  double old = -HUGE_VAL, ll = 0;
  int it = 0;
  bool conv = false;
  std::vector<double> lv, lr;
  for (it = 1; it <= sat<int>(maxit); ++it) {
    gulp(bg, m, lv, lr);
    ll = mean(lv);
    if (std::fabs(ll - old) < tol * std::max(1.0, std::fabs(ll))) {
      conv = true;
      --it;
      break;
    }
    old = ll;
    std::vector<double> ng(g, 0.0);
    for (int k = 0; k < g; ++k) {
      for (int i = 0; i < n; ++i) ng[k] += std::exp(lr[sat<std::size_t>(i + n * k)]);
    }
    for (int k = 0; k < g; ++k) {
      if (!(ng[k] > 1e-10)) continue;
      for (int j = 0; j < d; ++j) {
        double s = 0;
        for (int i = 0; i < n; ++i) s += std::exp(lr[sat<std::size_t>(i + n * k)]) * bg.at(i, j);
        const double mk = s / ng[k];
        double t = 0;
        for (int i = 0; i < n; ++i) {
          const double e = bg.at(i, j) - mk;
          t += std::exp(lr[sat<std::size_t>(i + n * k)]) * e * e;
        }
        m.v[sat<std::size_t>(k + g * j)] = std::max(t / ng[k], fl[j]);
        m.mu[sat<std::size_t>(k + g * j)] = mk;
      }
    }
    for (int k = 0; k < g; ++k) m.w[k] = ng[k] / n;
  }
  if (!conv) {
    it = sat<int>(maxit);
    gulp(bg, m, lv, lr);
    ll = mean(lv);
    conv = std::fabs(ll - old) < tol * std::max(1.0, std::fabs(ll));
    if (!conv) {
      char b[128];
      std::snprintf(b, sizeof b, "gmmubm: EM did not converge in %d iterations.", sat<int>(maxit));
      c.warn.push_back(b);
    }
  }
  // adaptation of the means
  gulp(kn, m, lv, lr);
  const int nk = kn.nr;
  std::vector<double> ng(g, 0.0), al(g);
  Gm s = m;
  for (int k = 0; k < g; ++k) {
    for (int i = 0; i < nk; ++i) ng[k] += std::exp(lr[sat<std::size_t>(i + nk * k)]);
    al[k] = ng[k] / (ng[k] + tau);
    for (int j = 0; j < d; ++j) {
      double t = 0;
      for (int i = 0; i < nk; ++i) t += std::exp(lr[sat<std::size_t>(i + nk * k)]) * kn.at(i, j);
      const double em = t / std::max(ng[k], 2.2250738585072014e-308);
      s.mu[sat<std::size_t>(k + g * j)] = al[k] * em + (1 - al[k]) * m.mu[sat<std::size_t>(k + g * j)];
    }
  }
  std::vector<double> l1, l0, llr(q.nr);
  gulp(q, s, l1, lr);
  gulp(q, m, l0, lr);
  for (int i = 0; i < q.nr; ++i) llr[i] = l1[i] - l0[i];
  put(out, "score", vnum(mean(llr)));
  put(out, "llr", vauto(llr));
  Val u;
  put(u, "w", vauto(m.w));
  put(u, "mu", vmat(m.mu, g, d));
  put(u, "var", vmat(m.v, g, d));
  put(out, "ubm", u);
  put(out, "mu", vmat(s.mu, g, d));
  put(out, "alpha", vauto(al));
  put(out, "loglik", vnum(ll));
  put(out, "iter", vnum(it));
  put(out, "conv", vbool(conv));
  return true;
}

// Meta-analysis of sensitivity and specificity.

bool dtamet(Ctx &c, Val &out) {
  int me = 0;
  CK(ckarg(c, "method", {"ml", "np"}, me));
  static const char *const nm[] = {"tp", "fn", "tn", "fp"};
  Nv k[4];
  for (int j = 0; j < 4; ++j) CK(cknum(c, c[nm[j]], nm[j], k[j], false, 0, HUGE_VAL, false, true));
  const std::size_t m = k[0].n();
  for (int j = 1; j < 4; ++j) {
    if (k[j].n() != m) return ckstop(c, "`tp`, `fn`, `tn` and `fp` must have one count per study");
  }
  std::vector<double> n1(m), n0(m);
  for (std::size_t i = 0; i < m; ++i) {
    n1[i] = k[0][i] + k[1][i];
    n0[i] = k[2][i] + k[3][i];
  }
  for (std::size_t i = 0; i < m; ++i) {
    if (n1[i] == 0 || n0[i] == 0) return ckstop(c, "every study must have positive and negative cases");
  }
  double level = 0.95;
  if (c.has("level")) {
    CK(numd(c, "level", 0.95, level));
    if (level <= 0 || level >= 1) return ckstop(c, "`level` must be one number strictly between 0 and 1");
  }
  if (me == 0) {
    if (m < 3) return ckstop(c, "method = \"ml\" needs at least 3 studies");
    return ckstop(c, "method = \"ml\" is computed in R only (it maximises with R's optim()); use method = \"np\"");
  }
  if (m < 2) return ckstop(c, "method = \"np\" needs at least 2 studies");
  double s1 = 0, s0 = 0, tp = 0, tn = 0;
  for (std::size_t i = 0; i < m; ++i) {
    s1 += n1[i];
    s0 += n0[i];
    tp += k[0][i];
    tn += k[2][i];
  }
  const double se = tp / s1, sp = tn / s0, dm = static_cast<double>(m);
  double v[4] = {0, 0, 0, 0};
  for (std::size_t i = 0; i < m; ++i) {
    const double r0 = k[0][i] / s1 - n1[i] / (s1 * s1) * tp, r1 = k[2][i] / s0 - n0[i] / (s0 * s0) * tn;
    v[0] += r0 * r0;
    v[1] += r1 * r0;
    v[2] += r0 * r1;
    v[3] += r1 * r1;
  }
  for (double &e : v) e = dm * dm / (dm - 1) * e / dm;
  const double z = clab_qnorm((1 + level) / 2);
  auto ci = [&](double p, double s) {
    return nv({"est", "lo", "hi", "sterr"}, {p, std::max(0.0, p - z * s), std::min(1.0, p + z * s), s});
  };
  put(out, "se", ci(se, std::sqrt(v[0])));
  put(out, "sp", ci(sp, std::sqrt(v[3])));
  put(out, "lrpos", vnum(se / (1 - sp)));
  put(out, "lrneg", vnum((1 - se) / sp));
  // the ratios' intervals: the delta method on the log scale (.dtlr())
  const double na = std::numeric_limits<double>::quiet_NaN();
  double lr[4] = {na, na, na, na};
  // .dtlr()'s Cholesky check: positive g'Vg alone does not prove V is PD.
  bool pd = std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]) &&
            std::isfinite(v[3]) && v[1] == v[2] && v[0] > 0 && v[3] > 0;
  if (pd) {
    const double l = v[2] / std::sqrt(v[0]);
    const double d = v[3] - l * l;
    pd = std::isfinite(l) && std::isfinite(d) && d > 0;
  }
  if (pd && se > 0 && se < 1 && sp > 0 && sp < 1) {
    const double est[2] = {se / (1 - sp), (1 - se) / sp};
    const double g[2][2] = {{1 / se, 1 / (1 - sp)}, {-1 / (1 - se), -1 / sp}};
    for (int j = 0; j < 2; ++j) {
      const double q = g[j][0] * (v[0] * g[j][0] + v[2] * g[j][1]) + g[j][1] * (v[1] * g[j][0] + v[3] * g[j][1]);
      if (!(q > 0) || !std::isfinite(q)) continue;
      const double b = z * std::sqrt(q);
      const double lo = std::exp(std::log(est[j]) - b), hi = std::exp(std::log(est[j]) + b);
      if (!(lo > 0) || !(hi > 0) || !std::isfinite(lo) || !std::isfinite(hi)) continue;
      lr[2 * j] = lo;
      lr[2 * j + 1] = hi;
    }
  }
  static const char *const ln[] = {"lrposlo", "lrposhi", "lrneglo", "lrneghi"};
  for (int j = 0; j < 4; ++j) put(out, ln[j], vnum(lr[j]));
  put(out, "m", vnum(dm));
  put(out, "vcov", vmat(v, 2, 2));
  return true;
}

}  // namespace fb
