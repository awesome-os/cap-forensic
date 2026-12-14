// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// wdlng(), crcar() and gbtrj() (R/pnl.R) and ncvrt(), ncvpc(), ncvdf(),
// ncvgvf() and ncvst() (R/ncv.R) for clab_jrun(), in the order of the R
// code's floating-point operations: a sum() of R (long double) is a long
// double sum here, rowsum() and element-wise arithmetic plain doubles. ncvjn()
// is R only: the core has no join of tables; so is ncvplt(), a plot. The
// attributes R adds ("unparsed" of wdlng(), "unmatched" of ncvrt() and
// ncvpc()) are not part of a JSON result. A table is an
// object of columns; a column's type is R's: text when it holds a string,
// numbers when it holds a number, logical otherwise.
// Included after jsar.inc (ckstop, cknum, ckarg), japol.inc (rfmt7),
// jdsc.inc (flagj), jcnc.inc (cconc) and jsvy.inc (svymx).

namespace vr {

// A table of the arguments: names, values per column, rows, and each
// column's type (0 logical, 1 numbers, 2 text).
struct Ptab {
  std::vector<std::string> nm;
  std::vector<std::vector<Val>> col;
  std::vector<int> ty;
  std::size_t n = 0;
  int at(const std::string &k) const {
    for (std::size_t j = 0; j < nm.size(); ++j) {
      if (nm[j] == k) return sat<int>(j);
    }
    return -1;
  }
  const std::vector<Val> &operator[](const std::string &k) const { return col[sat<std::size_t>(at(k))]; }
  int type(const std::string &k) const { return ty[sat<std::size_t>(at(k))]; }
};

inline int pnlty(const std::vector<Val> &v) {
  int t = 0;
  for (const Val &e : v) {
    if (e.t == Val::STR) return 2;
    if (e.t == Val::NUM) t = 1;
  }
  return t;
}

// .pnldf(): a data frame, an object of columns of one length.
inline bool pnldf(Ctx &c, const Val &o, const char *what, Ptab &d) {
  d = Ptab();
  bool ok = o.t == Val::OBJ;
  for (std::size_t j = 0; ok && j < o.a.size(); ++j) {
    const Val &e = o.a[j];
    std::vector<Val> v;
    if (e.t == Val::ARR) {
      for (const Val &x : e.a) {
        ok = ok && x.t != Val::ARR && x.t != Val::OBJ;
        v.push_back(x);
      }
    } else if (e.t == Val::OBJ) {
      ok = false;
    } else {
      v.push_back(e);
    }
    if (j == 0) d.n = v.size();
    ok = ok && v.size() == d.n;
    d.nm.push_back(o.k[j]);
    d.ty.push_back(pnlty(v));
    d.col.push_back(std::move(v));
  }
  if (!ok) return ckstop(c, "`%s` must be a data frame", what);
  return true;
}

// .pnltxt(): one piece of text (def when left out and def is given).
inline bool pnltxt(Ctx &c, const char *nm, const char *def, std::string &s) {
  const Val &o = c[nm];
  if (o.t == Val::NUL && def != nullptr) {
    s = def;
    return true;
  }
  const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
  if (e->t != Val::STR) return ckstop(c, "`%s` must be one piece of text", nm);
  s = e->s;
  return true;
}

// The labels of an argument of names (as.character()); false at a null.
inline bool pnlnms(const Val &o, std::vector<std::string> &s) {
  s.clear();
  if (o.t == Val::NUL) return true;
  std::string t;
  if (o.t == Val::ARR) {
    for (const Val &e : o.a) {
      if (!lab(e, t)) return false;
      s.push_back(t);
    }
    return true;
  }
  if (!lab(o, t)) return false;
  s.push_back(t);
  return true;
}

// .pnlcol(): every name a column.
inline bool pnlcol(Ctx &c, const Ptab &d, const std::vector<std::string> &nm, bool ok = true) {
  if (!ok) return ckstop(c, "column names must be text");
  std::string miss;
  bool any = false;
  std::vector<std::string> seen;
  for (const std::string &k : nm) {
    if (d.at(k) >= 0 || std::find(seen.begin(), seen.end(), k) != seen.end()) continue;
    seen.push_back(k);
    any = true;
    miss += (miss.empty() ? "" : ", ") + k;
  }
  if (any) return ckstop(c, "no column named %s", miss.c_str());
  return true;
}

// "(k) label": true and k.
inline bool pnlisc(const std::string &s, double &k) {
  if (s.size() < 3 || s[0] != '(') return false;
  std::size_t i = 1;
  if (s[i] == '-') ++i;
  std::size_t j = i;
  while (j < s.size() && s[j] >= '0' && s[j] <= '9') ++j;
  if (j == i || j >= s.size() || s[j] != ')') return false;
  if (s.find('\n', j) != std::string::npos) return false;
  k = std::strtod(s.substr(1, j - 1).c_str(), nullptr);
  return true;
}

// .pnlcod() of one value: a number as it is, "(k) label" as k, a number
// written as text as that number, anything else NA.
inline double pcod(const Val &e) {
  if (e.t == Val::NUM) return e.n;
  if (e.t == Val::BOOL) return e.b ? 1.0 : 0.0;
  if (e.t != Val::STR) return NA;
  double k = 0;
  if (pnlisc(e.s, k)) return k;
  const std::string &s = e.s;
  std::size_t i = s.size() && s[0] == '-' ? 1 : 0, j = i;
  while (j < s.size() && s[j] >= '0' && s[j] <= '9') ++j;
  if (j == i) return NA;
  if (j < s.size()) {
    if (s[j] != '.') return NA;
    std::size_t q = j + 1;
    while (q < s.size() && s[q] >= '0' && s[q] <= '9') ++q;
    if (q == j + 1 || q != s.size()) return NA;
  }
  return std::strtod(s.c_str(), nullptr);
}

inline std::vector<double> pcods(const std::vector<Val> &v) {
  std::vector<double> r;
  for (const Val &e : v) r.push_back(pcod(e));
  return r;
}

// A column as R holds it, of type ty: text as text (a number written as
// as.character() writes it), anything else as it is.
inline Val pnlout(const std::vector<Val> &v, int ty) {
  Val o = varr();
  for (const Val &e : v) {
    if (ty == 2 && e.t == Val::NUM) o.a.push_back(vstr(rfmt(e.n)));
    else if (ty == 2 && e.t == Val::BOOL) o.a.push_back(vstr(e.b ? "TRUE" : "FALSE"));
    else o.a.push_back(e);
  }
  return o;
}

// .pnlcodes(): a text column of labelled codes (or empty values) as the
// numbers of the codes; any other column as it is.
inline Val pnlcodes(const std::vector<Val> &v, int ty, bool codes) {
  if (!codes || ty != 2) return pnlout(v, ty);
  double k = 0;
  for (const Val &e : v) {
    if (e.t == Val::NUL || (e.t == Val::STR && e.s.empty())) continue;
    if (e.t != Val::STR || !pnlisc(e.s, k)) return pnlout(v, ty);
  }
  Val o = varr();
  for (const Val &e : v) o.a.push_back(vnum(pcod(e)));
  return o;
}

// .clkey() of one value: its label, a missing value \N.
inline std::string pkey(const Val &e) {
  std::string s;
  if (!lab(e, s)) return "\\N";
  std::string r;
  for (char ch : s) {
    if (ch == '\\') r += "\\\\";
    else if (ch == '\r') r += "\\r";
    else r += ch;
  }
  return r;
}

// .pnlsplit() of one name: the item and the period token, false when the
// name does not have the pattern (the shortest item at the end; the
// longest run of digits at the start).
inline bool pnlsplit(const std::string &nm, const std::string &sep, const std::string &pre, bool end, std::string &item,
                     std::string &tok) {
  const std::string sp = end ? sep + pre : pre;
  auto digits = [](const std::string &s, std::size_t a, std::size_t b) {
    if (a >= b) return false;
    for (std::size_t i = a; i < b; ++i) {
      if (s[i] < '0' || s[i] > '9') return false;
    }
    return true;
  };
  if (end) {
    for (std::size_t L = 1; L < nm.size(); ++L) {
      if (nm.compare(L, sp.size(), sp) != 0 || !digits(nm, L + sp.size(), nm.size())) continue;
      item = nm.substr(0, L);
      tok = nm.substr(L + sp.size());
      return true;
    }
    return false;
  }
  if (nm.compare(0, pre.size(), pre) != 0) return false;
  std::size_t e = pre.size();
  while (e < nm.size() && nm[e] >= '0' && nm[e] <= '9') ++e;
  for (std::size_t q = e; q > pre.size(); --q) {
    if (nm.compare(q, sep.size(), sep) != 0 || q + sep.size() >= nm.size()) continue;
    tok = nm.substr(pre.size(), q - pre.size());
    item = nm.substr(q + sep.size());
    return true;
  }
  return false;
}

// wdlng() (R/pnl.R).

inline bool wdlwide(Ctx &c, const Ptab &d, const std::string &id, const std::string &time,
                    const std::vector<std::string> &keep, const std::string &sep, const std::string &pre, bool end,
                    Val &out) {
  CK(pnlcol(c, d, {time}));
  if (d.type(time) != 1) return ckstop(c, "`time` must name a numeric column");
  const std::vector<Val> &iv = d[id], &tv = d[time];
  std::vector<std::string> key(d.n);
  std::map<std::string, int> kt;
  for (std::size_t i = 0; i < d.n; ++i) {
    key[i] = pkey(iv[i]);
    if (!kt.emplace(key[i] + "\r" + pkey(tv[i]), 0).second) return ckstop(c, "a person has two rows for one period");
  }
  std::map<std::string, std::size_t> first;
  std::vector<std::size_t> u, at(d.n);
  for (std::size_t i = 0; i < d.n; ++i) {
    auto f = first.find(key[i]);
    if (f == first.end()) {
      f = first.emplace(key[i], u.size()).first;
      u.push_back(i);
    }
    at[i] = f->second;
  }
  std::vector<double> tm;
  for (const Val &e : tv) {
    if (e.t == Val::NUM) tm.push_back(e.n);
  }
  std::sort(tm.begin(), tm.end());
  tm.erase(std::unique(tm.begin(), tm.end()), tm.end());
  out = vobj();
  std::vector<std::string> fixed = keep;
  fixed.insert(fixed.begin(), id);
  for (const std::string &k : fixed) {
    std::vector<Val> v;
    for (std::size_t i : u) v.push_back(d[k][i]);
    put(out, k.c_str(), pnlout(v, d.type(k)));
  }
  fixed.push_back(time);
  for (std::size_t j = 0; j < d.nm.size(); ++j) {
    if (std::find(fixed.begin(), fixed.end(), d.nm[j]) != fixed.end()) continue;
    for (double s : tm) {
      std::vector<Val> v(u.size());
      for (std::size_t i = 0; i < d.n; ++i) {
        if (tv[i].t == Val::NUM && tv[i].n == s) v[at[i]] = d.col[j][i];
      }
      const std::string ts = rfmt(s);
      const std::string nm = end ? d.nm[j] + sep + pre + ts : pre + ts + sep + d.nm[j];
      put(out, nm.c_str(), pnlout(v, d.ty[j]));
    }
  }
  return true;
}

bool wdlng(Ctx &c, Val &out) {
  int pos = 0;
  CK(ckarg(c, "pos", {"end", "start"}, pos));
  bool lng = true, codes = true;
  CK(flagj(c, "long", true, lng));
  CK(flagj(c, "codes", true, codes));
  Ptab d;
  CK(pnldf(c, c["d"], "d", d));
  std::string id, sep, pre, time;
  CK(pnltxt(c, "id", nullptr, id));
  std::vector<std::string> keep, ik;
  const bool kok = pnlnms(c["keep"], keep);
  ik = keep;
  ik.insert(ik.begin(), id);
  CK(pnlcol(c, d, ik, kok));
  CK(pnltxt(c, "sep", "_", sep));
  CK(pnltxt(c, "prefix", "CY", pre));
  CK(pnltxt(c, "time", "time", time));
  if (!lng) return wdlwide(c, d, id, time, keep, sep, pre, pos == 0, out);
  std::vector<std::size_t> src;
  std::vector<std::string> item;
  std::vector<double> tk;
  for (std::size_t j = 0; j < d.nm.size(); ++j) {
    if (std::find(ik.begin(), ik.end(), d.nm[j]) != ik.end()) continue;
    std::string it, tok;
    if (!pnlsplit(d.nm[j], sep, pre, pos == 0, it, tok)) continue;
    src.push_back(j);
    item.push_back(it);
    tk.push_back(std::strtod(tok.c_str(), nullptr));
  }
  if (src.empty()) {
    const std::string f = pos == 0 ? "<item>" + sep + pre + "<period>" : pre + "<period>" + sep + "<item>";
    return ckstop(c, "no column name has the form %s", f.c_str());
  }
  for (std::size_t a = 0; a < src.size(); ++a) {
    for (std::size_t b = a + 1; b < src.size(); ++b) {
      if (item[a] == item[b] && tk[a] == tk[b]) return ckstop(c, "two columns hold one item for one period");
    }
  }
  for (const std::string &it : item) {
    if (it == id || it == time || std::find(keep.begin(), keep.end(), it) != keep.end()) {
      return ckstop(c, "an item has the name of `id`, `time` or a `keep` column");
    }
  }
  std::vector<double> tm = tk;
  std::sort(tm.begin(), tm.end());
  tm.erase(std::unique(tm.begin(), tm.end()), tm.end());
  const std::size_t n = d.n, k = tm.size();
  out = vobj();
  std::vector<Val> iv, tv;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t s = 0; s < k; ++s) {
      iv.push_back(d[id][i]);
      tv.push_back(vnum(tm[s]));
    }
  }
  put(out, id.c_str(), pnlout(iv, d.type(id)));
  put(out, time.c_str(), pnlout(tv, 1));
  for (const std::string &kc : keep) {
    std::vector<Val> v;
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t s = 0; s < k; ++s) v.push_back(d[kc][i]);
    }
    put(out, kc.c_str(), pnlcodes(v, d.type(kc), codes));
  }
  std::vector<std::string> done;
  for (std::size_t a = 0; a < src.size(); ++a) {
    if (std::find(done.begin(), done.end(), item[a]) != done.end()) continue;
    done.push_back(item[a]);
    std::vector<Val> v(n * k);
    int ty = 0;
    for (std::size_t b = a; b < src.size(); ++b) {
      if (item[b] != item[a]) continue;
      const std::size_t s = sat<std::size_t>(std::lower_bound(tm.begin(), tm.end(), tk[b]) - tm.begin());
      // .pnlcodes() of each period's column, then the merge
      // (text made numbers by it has no text left)
      const Val cv = pnlcodes(d.col[src[b]], d.ty[src[b]], codes);
      ty = std::max(ty, d.ty[src[b]] == 2 && pnlty(cv.a) != 2 ? 1 : d.ty[src[b]]);
      for (std::size_t i = 0; i < n; ++i) v[i * k + s] = cv.a[i];
    }
    put(out, item[a].c_str(), pnlout(v, ty));
  }
  return true;
}

// crcar() (R/pnl.R).

// .crcin(): the person-period rows, by person (first appearance) and
// time; idv the first id value of each person, idty its column's type.
struct Pp {
  std::vector<Val> idv;
  int idty = 0;
  std::vector<int> p;
  std::vector<double> t, y;
  int np = 0;
};

inline bool crcin(Ctx &c, Pp &a) {
  Ptab d;
  CK(pnldf(c, c["d"], "d", d));
  std::string id, y, time;
  CK(pnltxt(c, "id", nullptr, id));
  CK(pnltxt(c, "y", nullptr, y));
  CK(pnltxt(c, "time", "time", time));
  CK(pnlcol(c, d, {id, time, y}));
  const std::vector<Val> &tv = d[time], &yv = d[y], &iv = d[id];
  bool ok = d.type(time) == 1;
  for (const Val &e : tv) ok = ok && e.t == Val::NUM && std::isfinite(e.n);
  if (!ok) return ckstop(c, "`time` must name a column of numbers, none missing");
  const std::vector<double> v = pcods(yv);
  bool bad = false;
  for (std::size_t i = 0; i < d.n; ++i) {
    if (std::isnan(v[i])) {
      const Val &e = yv[i];
      bad = bad || (d.type(y) != 1 && e.t == Val::STR && !e.s.empty());
    } else {
      bad = bad || v[i] < 0 || !std::isfinite(v[i]);
    }
  }
  if (bad) return ckstop(c, "`y` must name a column of counts from 0, or NA");
  std::map<std::string, int> kt;
  std::map<std::string, int> who;
  std::vector<int> p(d.n);
  a = Pp();
  a.idty = d.type(id);
  for (std::size_t i = 0; i < d.n; ++i) {
    const std::string k = pkey(iv[i]);
    if (!kt.emplace(k + "\r" + rfmt(tv[i].n), 0).second) return ckstop(c, "a person has two rows for one period");
    auto f = who.find(k);
    if (f == who.end()) {
      f = who.emplace(k, a.np++).first;
      a.idv.push_back(iv[i]);
    }
    p[i] = f->second;
  }
  std::vector<std::size_t> o(d.n);
  for (std::size_t i = 0; i < d.n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t z) {
    return p[x] != p[z] ? p[x] < p[z] : tv[x].n < tv[z].n;
  });
  for (std::size_t i : o) {
    a.p.push_back(p[i]);
    a.t.push_back(tv[i].n);
    a.y.push_back(v[i]);
  }
  return true;
}

// R's sum(): a long double sum, rounded to a double.
inline double plsum(const std::vector<double> &x) {
  long double s = 0;
  for (double e : x) s += e;
  return static_cast<double>(s);
}

// .crc1(): the 13 measures of one person (src/gbt.h).
using gbt::crc1;

// .crcpop(): one row per period.
inline Val crcpop(const Pp &a) {
  const gbt::Cpop c = gbt::crcpop(a.p, a.t, a.y);
  const std::vector<double> &tm = c.tm, &n = c.n, &off = c.off, &prev = c.prev, &cum = c.cum, &lam = c.lam,
                            &rate = c.rate;
  Frame f;
  f.num("time", tm);
  f.num("n", n);
  f.num("off", off);
  f.num("prev", prev);
  f.num("cum", cum);
  f.num("lambda", lam);
  f.num("rate", rate);
  return f.o;
}

bool crcar(Ctx &c, Val &out) {
  Pp a;
  CK(crcin(c, a));
  for (double v : a.y) {
    if (!std::isnan(v) && v != std::floor(v)) return ckstop(c, "`y` must name a column of counts from 0, or NA");
  }
  Nv kv, cv, tp;
  CK(cknumd(c, "k", 3, kv, 1, HUGE_VAL, false, true));
  CK(cknumd(c, "chr", 5, cv, 1));
  if (c.has("top")) {
    CK(cknum(c, c["top"], "top", tp, false));
    for (double e : tp.v) {
      if (e <= 0 || e > 1) return ckstop(c, "`top` must be fractions above 0 and at most 1");
    }
  } else {
    tp.v = {0.05, 0.1, 0.2};
  }
  const double k = kv[0], chr = cv[0];
  const std::size_t np = sat<std::size_t>(a.np);
  std::vector<std::vector<double>> m(13, std::vector<double>(np));
  std::vector<std::vector<double>> pt(np), py(np);
  for (std::size_t i = 0; i < a.p.size(); ++i) {
    pt[sat<std::size_t>(a.p[i])].push_back(a.t[i]);
    py[sat<std::size_t>(a.p[i])].push_back(a.y[i]);
  }
  std::vector<double> tot, act, chs;
  double off = 0, nchr = 0;
  for (std::size_t i = 0; i < np; ++i) {
    double r[13];
    crc1(pt[i], py[i], k, chr, r);
    for (int j = 0; j < 13; ++j) m[sat<std::size_t>(j)][i] = r[j];
    if (r[0] > 0) tot.push_back(r[8]);
    if (!std::isnan(r[7])) act.push_back(r[7]);
    if (r[3] == 1) off += 1;
    if (r[11] == 1) {
      nchr += 1;
      chs.push_back(r[8]);
    }
  }
  static const char *const st[] = {"never", "desisted", "active"};
  Val ever = varr(), chron = varr(), stat = varr();
  for (std::size_t i = 0; i < np; ++i) {
    ever.a.push_back(std::isnan(m[3][i]) ? Val() : vbool(m[3][i] == 1));
    chron.a.push_back(std::isnan(m[11][i]) ? Val() : vbool(m[11][i] == 1));
    stat.a.push_back(std::isnan(m[12][i]) ? Val() : vstr(st[sat<std::size_t>(m[12][i])]));
  }
  Frame f;
  f.add("id", pnlout(a.idv, a.idty));
  static const char *const cn[] = {"nobs", "first", "last", "", "onset", "lastoff", "career",
                                   "active", "total", "lambda", "gap"};
  for (int j = 0; j < 11; ++j) {
    if (j == 3) f.add("ever", ever);
    else f.num(cn[j], m[sat<std::size_t>(j)]);
  }
  f.add("chronic", chron);
  f.add("status", stat);
  const double stot = plsum(tot);
  Val top, gini = Val();
  double gv = NA;
  if (stot > 0) {
    Val in = vobj();
    Val xa = varr(), fa = varr();
    for (double e : tot) xa.a.push_back(vnum(e));
    for (double e : tp.v) fa.a.push_back(vnum(e));
    put(in, "x", xa);
    put(in, "fracs", fa);
    put(in, "nsim", vnum(0));
    Ctx s{c.fn, &in, std::string(), {}};
    Val x;
    if (!cconc(s, x)) {
      c.err = s.err;
      return false;
    }
    for (const std::string &w : s.warn) c.warn.push_back(w);
    top = vget(x, "top");
    gv = num1(vget(vget(x, "stat"), "gini"), NA);
  }
  const double ps = static_cast<double>(tot.size());
  double sv[8] = {ps, off, off / ps, stot / plsum(act), stot / off, nchr, plsum(chs) / stot, gv};
  for (double &e : sv) {
    if (!std::isfinite(e)) e = NA;
  }
  static const char *const sn[] = {"persons", "offenders", "prev", "lambda", "mean", "chronic", "chrshare", "gini"};
  out = vobj();
  put(out, "per", f.o);
  put(out, "pop", crcpop(a));
  put(out, "top", top);
  put(out, "stat", nvec(8, sn, sv));
  put(out, "k", vnum(k));
  nana(out);
  return true;
}

// ncvrt(), ncvpc(), ncvdf(), ncvgvf() and ncvst() (R/ncv.R).

// The type-of-crime codes of BJS (.ncvtoc in R/ncv.R).
struct Toc {
  const char *nm;
  std::vector<int> cd;
};
inline const std::vector<Toc> &ncvtoc() {
  static const std::vector<Toc> t = {
      {"violent", {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20}},
      {"rsa", {1, 2, 3, 4, 15, 16, 18, 19}},
      {"robbery", {5, 6, 7, 8, 9, 10}},
      {"aggasl", {11, 12, 13}},
      {"smpasl", {14, 17, 20}},
      {"vxsa", {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 15, 16, 18, 19}},
      {"ptheft", {21, 22, 23}},
      {"personal", {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23}},
      {"property", {31, 32, 33, 40, 41, 54, 55, 56, 57, 58, 59}},
      {"burglary", {31, 32, 33}},
      {"mvt", {40, 41}},
      {"theft", {54, 55, 56, 57, 58, 59}}};
  return t;
}

// .ncvtype(): the codes of `type` and whether they are personal crimes.
inline bool ncvtype(Ctx &c, std::vector<double> &cd, bool &pers) {
  const Val &o = c["type"];
  const Val *s = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
  const std::vector<Toc> &t = ncvtoc();
  if (o.t == Val::NUL || s->t == Val::STR) {
    const std::string v = o.t == Val::NUL ? "violent" : s->s;
    int hit = -1, part = 0;
    for (std::size_t i = 0; i < t.size(); ++i) {
      if (v == t[i].nm) hit = sat<int>(i);
    }
    for (std::size_t i = 0; hit < 0 && !v.empty() && i < t.size(); ++i) {
      if (std::string(t[i].nm).compare(0, v.size(), v) == 0) ++part;
    }
    for (std::size_t i = 0; hit < 0 && part == 1 && i < t.size(); ++i) {
      if (std::string(t[i].nm).compare(0, v.size(), v) == 0) hit = sat<int>(i);
    }
    if (hit < 0) {
      std::string q;
      for (std::size_t i = 0; i < t.size(); ++i) q += std::string(i ? ", \"" : "\"") + t[i].nm + "\"";
      return ckstop(c, "`type` must be one of %s, or type-of-crime codes", q.c_str());
    }
    cd.assign(t[sat<std::size_t>(hit)].cd.begin(), t[sat<std::size_t>(hit)].cd.end());
  } else {
    Nv d;
    CK(cknum(c, o, "type", d, false, 1, HUGE_VAL, false, true));
    cd = d.v;
  }
  bool lo = true, hi = true;
  for (double e : cd) {
    lo = lo && e <= 23;
    hi = hi && e >= 31;
  }
  if (!lo && !hi) return ckstop(c, "`type` mixes personal (1 to 23) and property codes (31 on)");
  pers = lo;
  return true;
}

// .ncvtab(): a table with the columns nm.
inline bool ncvtab(Ctx &c, const char *what, const std::vector<std::string> &nm, Ptab &d) {
  CK(pnldf(c, c[what], what, d));
  std::string miss;
  bool any = false;
  std::vector<std::string> seen;
  for (const std::string &k : nm) {
    if (d.at(k) >= 0 || std::find(seen.begin(), seen.end(), k) != seen.end()) continue;
    seen.push_back(k);
    any = true;
    miss += (miss.empty() ? "" : ", ") + k;
  }
  if (any) return ckstop(c, "`%s` has no column %s", what, miss.c_str());
  return true;
}

// .ncvkey(): text keys of the columns ks (YEARQ as the number it holds).
inline std::vector<std::string> ncvkey(const Ptab &d, const std::vector<std::string> &ks) {
  std::vector<std::string> r(d.n);
  for (std::size_t q = 0; q < ks.size(); ++q) {
    const std::vector<Val> &v = d[ks[q]];
    for (std::size_t i = 0; i < d.n; ++i) {
      std::string s;
      if (ks[q] == "YEARQ") {
        const double y = pcod(v[i]);
        s = std::isnan(y) ? "\\N" : pkey(vnum(y));
      } else {
        s = pkey(v[i]);
      }
      r[i] += (q ? "\r" : "") + s;
    }
  }
  return r;
}

// The interviews of positive weight and what the estimates need
// (.ncvdat()): weight, collection year, V2117 and V2118 as given, group,
// the series-adjusted weights and counts of the victimisations of the
// type, and (with chr) the weights of those with the characteristic.
// With the prevalence (.ncvpvd()): the largest WGTVICCY wv of each
// interview's victimisations of the type, the person (or household) and year
// pk, the second half of the year h2, the time in sample tis and the
// person's being a victim pv.
struct Ncvd {
  std::vector<double> w, yr, vw, nv, va, wv, tis, iw, ic;
  std::vector<std::size_t> ii;
  std::vector<Val> st, ps;
  std::vector<std::string> g, pk;
  std::vector<int> h2, pv, m3;
  std::string tisn;
  bool by = false, pers = true, oiam = false;
};

// The options of .ncvdat() (.ncvpo()): the incident weights ie, the
// prevalence pv, the OIAM oiam (which needs `tis`), and drop, the
// victimisations without a code of chr left out (na = "drop").
struct Npo {
  bool ie = false, pv = false, oiam = false, drop = false;
};

inline bool ncvdat(Ctx &c, Ncvd &d, const std::string *chr, const std::vector<double> *val, const Npo &po = Npo()) {
  Nv capv;
  CK(cknumd(c, "cap", 10, capv, 6, HUGE_VAL, false, true));
  bool abroad = false;
  CK(flagj(c, "abroad", false, abroad));
  std::vector<double> cd;
  bool pers = true;
  CK(ncvtype(c, cd, pers));
  std::string by;
  d.by = c.has("by");
  if (d.by) CK(pnltxt(c, "by", nullptr, by));
  std::vector<std::string> in = {"IDHH", "IDPER", "YEARQ", "WGTVICCY", "V4016", "V4017", "V4018", "V4019", "V4529"};
  if (!abroad) in.push_back("V4022");
  if (chr != nullptr) in.push_back(*chr);
  Ptab inc, pop;
  CK(ncvtab(c, "inc", in, inc));
  const std::vector<std::string> ks = {pers ? "IDPER" : "IDHH", "YEARQ"};
  const std::string wn = pers ? "WGTPERCY" : "WGTHHCY";
  std::vector<std::string> pn = {ks[0], ks[1], wn, "V2117", "V2118"};
  if (d.by) pn.push_back(by);
  std::string tis;
  if (po.oiam) {
    if (!c.has("tis")) return ckstop(c, "`tis` must name the time-in-sample column of `pop` for prev = \"oiam\"");
    CK(pnltxt(c, "tis", nullptr, tis));
    pn.push_back(tis);
  }
  CK(ncvtab(c, "pop", pn, pop));
  const bool hasiw = inc.at("SERIES_IWEIGHT") >= 0;
  if (po.ie && !hasiw && pers) {
    return ckstop(c, "`inc` has no column SERIES_IWEIGHT, the incident weight of a personal crime (ICPSR 38604)");
  }
  const std::vector<double> iw = po.ie && hasiw ? pcods(inc["SERIES_IWEIGHT"]) : std::vector<double>();
  // the series count (.ncvinc())
  const double cap = capv[0];
  const std::vector<double> v16 = pcods(inc["V4016"]), v17 = pcods(inc["V4017"]), v18 = pcods(inc["V4018"]),
                            v19 = pcods(inc["V4019"]), wv = pcods(inc["WGTVICCY"]), toc = pcods(inc["V4529"]);
  const std::vector<double> loc = abroad ? std::vector<double>() : pcods(inc["V4022"]);
  const std::vector<double> ch = chr != nullptr ? pcods(inc[*chr]) : std::vector<double>();
  std::vector<double> nser(inc.n), wser(inc.n);
  std::vector<int> keep(inc.n), hit(inc.n, 0);
  for (std::size_t i = 0; i < inc.n; ++i) {
    const bool one = v17[i] == 1 || v17[i] == 8 || v18[i] == 2 || v18[i] == 8 || v19[i] == 1 || v19[i] == 8;
    double n = v16[i];
    if (n == 997 || n == 998) n = NA;
    if (!std::isnan(n)) n = std::fmin(n, cap);
    if (std::isnan(n)) n = 6;
    nser[i] = one ? 1 : n;
    wser[i] = iw.empty() ? wv[i] * nser[i] : iw[i];
    keep[i] = std::find(cd.begin(), cd.end(), toc[i]) != cd.end() && (abroad || loc[i] != 1) &&
              !(po.drop && std::isnan(ch[i]));
    if (val != nullptr) hit[i] = keep[i] && std::find(val->begin(), val->end(), ch[i]) != val->end();
  }
  const std::vector<double> w = pcods(pop[wn]), yq = pcods(pop["YEARQ"]);
  std::vector<std::size_t> pos;
  for (std::size_t i = 0; i < pop.n; ++i) {
    if (!std::isnan(w[i]) && w[i] > 0) pos.push_back(i);
  }
  if (pos.empty()) return ckstop(c, "`pop` has no interview of positive weight");
  // .ncvsum(): the incidents of each interview of positive weight
  const std::vector<std::string> ki = ncvkey(inc, ks), kp = ncvkey(pop, ks);
  std::map<std::string, std::size_t> at;
  for (std::size_t q = 0; q < pos.size(); ++q) {
    if (!at.emplace(kp[pos[q]], q).second) {
      return ckstop(c, "`pop` holds an interview twice (one %s and YEARQ)", ks[0].c_str());
    }
  }
  d.vw.assign(pos.size(), 0.0);
  d.nv.assign(pos.size(), 0.0);
  d.va.assign(pos.size(), 0.0);
  for (std::size_t i = 0; i < inc.n; ++i) {
    if (!keep[i]) continue;
    const auto f = at.find(ki[i]);
    if (f == at.end()) continue;
    d.nv[f->second] = d.nv[f->second] + nser[i];
    d.vw[f->second] = d.vw[f->second] + wser[i];
    if (hit[i]) d.va[f->second] = d.va[f->second] + wser[i];
    if (chr != nullptr) {
      d.ii.push_back(f->second);
      d.iw.push_back(wser[i]);
      d.ic.push_back(ch[i]);
    }
  }
  for (double e : d.vw) {
    if (!std::isfinite(e)) {
      return ckstop(c, "`inc$%s` has missing values in victimisations of the type",
                    iw.empty() ? "WGTVICCY" : "SERIES_IWEIGHT");
    }
  }
  for (std::size_t q : pos) {
    d.w.push_back(w[q]);
    d.yr.push_back(std::floor(yq[q]));
    d.st.push_back(pop["V2117"][q]);
    d.ps.push_back(pop["V2118"][q]);
    if (d.by) {
      std::string s;
      d.g.push_back(lab(pop[by][q], s) ? s : "(missing)");
    }
  }
  if (!po.pv) return true;
  // .ncvpvd(): what the prevalence weights need
  std::map<std::string, double> fw;
  for (std::size_t i = 0; i < inc.n; ++i) {
    if (!keep[i]) continue;
    const auto e = fw.emplace(ki[i], wv[i]);
    if (!e.second && wv[i] > e.first->second) e.first->second = wv[i];
  }
  const std::vector<double> tv = po.oiam ? pcods(pop[tis]) : std::vector<double>();
  std::map<std::string, std::size_t> pid;
  std::vector<std::size_t> u, cnt;
  for (std::size_t j = 0; j < pos.size(); ++j) {
    const std::size_t q = pos[j];
    const auto f = fw.find(kp[q]);
    d.wv.push_back(f == fw.end() ? 0.0 : f->second);
    d.h2.push_back(std::round(10 * (yq[q] - std::floor(yq[q]))) >= 3);
    d.tis.push_back(po.oiam ? tv[q] : NA);
    d.pk.push_back(pkey(pop[ks[0]][q]) + "\r" + rfmt7(d.yr[j]));
    const auto e = pid.emplace(d.pk[j], pid.size());
    if (e.second) cnt.push_back(0);
    u.push_back(e.first->second);
    cnt[e.first->second] += 1;
  }
  d.pers = pers;
  d.oiam = po.oiam;
  d.tisn = tis;
  std::vector<int> vk(cnt.size(), 0);
  for (std::size_t j = 0; j < pos.size(); ++j) vk[u[j]] = vk[u[j]] || d.nv[j] > 0;
  for (std::size_t j = 0; j < pos.size(); ++j) {
    d.pv.push_back(vk[u[j]]);
    d.m3.push_back(cnt[u[j]] > 2);
  }
  return true;
}

// .ncvpck(): the refusal of a prevalence over the interviews s when
// persons (or households) have more than two of them in a year: how many
// in the first such year, never who they are; and, with the OIAM, when
// the column of `tis` is not the time in sample, whole numbers 1 to 7.
inline bool ncvpck(Ctx &c, const Ncvd &d, const std::vector<std::size_t> &s) {
  std::vector<std::string> ks;
  double t = 0;
  for (std::size_t q : s) {
    if (!d.m3[q]) continue;
    if (ks.empty()) t = d.yr[q];
    if (d.yr[q] == t) ks.push_back(d.pk[q]);
  }
  if (!ks.empty()) {
    std::sort(ks.begin(), ks.end());
    const int k = sat<int>(std::unique(ks.begin(), ks.end()) - ks.begin());
    return ckstop(c, "%d %s%s more than two interviews in %s: prevalence counts one or two", k,
                  d.pers ? "person" : "household", k == 1 ? " has" : "s have", rfmt7(t).c_str());
  }
  for (std::size_t q : s) {
    const double e = d.tis[q];
    if (d.oiam && !(e == std::nearbyint(e) && e >= 1 && e <= 7)) {
      return ckstop(c, "column %s of `pop` (`tis`) must hold the time in sample of each interview, a whole "
                       "number 1 to 7", d.tisn.c_str());
    }
  }
  return true;
}

// .ncvva(): per interview, the weights of its victimisations whose code
// of chr is v.
inline void ncvva(Ncvd &d, double v) {
  d.va.assign(d.w.size(), 0.0);
  for (std::size_t j = 0; j < d.ii.size(); ++j) {
    if (d.ic[j] == v) d.va[d.ii[j]] = d.va[d.ii[j]] + d.iw[j];
  }
}

// The years of one estimate and its label: a year (pool false) or the
// text of .ncvlab() or of the name of the pool.
struct Nunit {
  double year = 0;
  std::string lab;
  std::vector<double> yrs;
  bool pool = false;
};

// .ncvtwo(): an estimate needs two interviews.
inline bool ncvtwo(Ctx &c, std::size_t n, const std::string &lab) {
  if (n == 0) return ckstop(c, "no interview of positive weight in %s", lab.c_str());
  if (n == 1) {
    return ckstop(c, "one interview of positive weight in %s: an estimate needs two at least", lab.c_str());
  }
  return true;
}

// .ncvlab(): "2010", "2009-2011", "2001+2011".
inline std::string ncvlab(const std::vector<double> &y) {
  bool run = y.size() > 1;
  for (std::size_t i = 1; i < y.size(); ++i) run = run && y[i] - y[i - 1] == 1;
  if (run) return rfmt7(y[0]) + "-" + rfmt7(y.back());
  std::string s;
  for (std::size_t i = 0; i < y.size(); ++i) s += (i ? "+" : "") + rfmt7(y[i]);
  return s;
}

// Whole numbers sorted, each once (sort(unique()) of .cknum()).
inline bool ncvyrs(Ctx &c, const Val &o, const char *nm, std::vector<double> &y) {
  Nv d;
  CK(cknum(c, o, nm, d, false, -HUGE_VAL, HUGE_VAL, false, true));
  y = d.v;
  std::sort(y.begin(), y.end());
  y.erase(std::unique(y.begin(), y.end()), y.end());
  return true;
}

// .ncvset(): the estimates of `year` or of `pool`. A pool is an array
// of numbers; several pools an array of arrays (or numbers) or an object.
inline bool ncvset(Ctx &c, const Ncvd &d, std::vector<Nunit> &us) {
  const Val &pl = c["pool"];
  if (pl.t == Val::NUL) {
    std::vector<double> ys;
    if (c.has("year")) {
      Nv y;
      CK(cknum(c, c["year"], "year", y, false));
      ys = y.v;
    } else {
      for (double e : d.yr) {
        if (!std::isnan(e)) ys.push_back(e);
      }
      std::sort(ys.begin(), ys.end());
      ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
    }
    for (double t : ys) {
      Nunit u;
      u.year = t;
      u.yrs = {t};
      us.push_back(u);
    }
    return true;
  }
  if (c.has("year")) return ckstop(c, "`year` and `pool` cannot both be given");
  bool list = pl.t == Val::OBJ;
  for (std::size_t i = 0; pl.t == Val::ARR && i < pl.a.size(); ++i) list = list || pl.a[i].t == Val::ARR;
  std::vector<const Val *> el;
  if (list) {
    for (const Val &e : pl.a) el.push_back(&e);
  } else {
    el.push_back(&pl);
  }
  if (el.empty()) return ckstop(c, "`pool` must hold years");
  for (std::size_t k = 0; k < el.size(); ++k) {
    Nunit u;
    u.pool = true;
    CK(ncvyrs(c, *el[k], "pool", u.yrs));
    const bool named = pl.t == Val::OBJ && !pl.k[k].empty();
    u.lab = named ? pl.k[k] : ncvlab(u.yrs);
    us.push_back(u);
  }
  return true;
}

// .ncvyg(): the Year Groups.
inline bool ncvyg(Ctx &c, std::vector<double> &yg) {
  if (!c.has("ygrp")) {
    yg = {1993, 1997, 2006, 2016, HUGE_VAL};
    return true;
  }
  // a last "Inf" (JSON has no infinity): a last group without an end
  Val o = c["ygrp"];
  const bool open = o.t == Val::ARR && o.a.size() > 1 && o.a.back().t == Val::STR && o.a.back().s == "Inf";
  if (open) o.a.pop_back();
  Nv d;
  CK(cknum(c, o, "ygrp", d, false, -HUGE_VAL, HUGE_VAL, false, true));
  yg = d.v;
  if (open) yg.push_back(HUGE_VAL);
  bool up = yg.size() >= 2;
  for (std::size_t i = 1; i < yg.size(); ++i) up = up && yg[i] - yg[i - 1] > 0;
  if (!up) return ckstop(c, "`ygrp` must be two or more increasing years");
  return true;
}

// .ncvst(): the strata of the interviews s for the years yrs.
inline bool ncvst(Ctx &c, const Ncvd &d, const std::vector<std::size_t> &s, const std::vector<double> &yrs,
                  const std::vector<double> &yg, Val &st) {
  st = varr();
  std::vector<int> k(yrs.size());
  if (yrs.size() >= 2) {
    for (std::size_t j = 0; j < yrs.size(); ++j) {
      k[j] = sat<int>(std::upper_bound(yg.begin(), yg.end(), yrs[j]) - yg.begin());
      if (k[j] < 1 || k[j] >= sat<int>(yg.size())) {
        const std::string rng = std::isfinite(yg.back()) ? rfmt7(yg[0]) + " to " + rfmt7(yg.back() - 1)
                                                         : rfmt7(yg[0]) + " on";
        return ckstop(c, "year %s is in no Year Group of `ygrp` (%s): give `ygrp` with a group that holds it, "
                         "c(1993, 1997, 2006, 2016, Inf) for the years from 2016 on as one group",
                      rfmt7(yrs[j]).c_str(), rng.c_str());
      }
    }
  }
  for (std::size_t q : s) {
    std::string l;
    if (!lab(d.st[q], l)) {
      st.a.push_back(Val());
    } else if (yrs.size() < 2) {
      st.a.push_back(vstr(l));
    } else {
      const std::size_t j = sat<std::size_t>(std::find(yrs.begin(), yrs.end(), d.yr[q]) - yrs.begin());
      st.a.push_back(vstr(std::to_string(k[j]) + ":" + l));
    }
  }
  return true;
}

// The half-samples of the interviews s (V2118 within st).
inline Val ncvps(const Ncvd &d, const std::vector<std::size_t> &s) {
  Val ps = varr();
  for (std::size_t q : s) {
    std::string l;
    ps.a.push_back(lab(d.ps[q], l) ? vstr(l) : Val());
  }
  return ps;
}

// svymx() of the interviews: y (den for a ratio) with weights w, strata
// st and first-stage units ps, by domain by (null: one), the level of the
// call when it has one.
inline bool ncvsvy(Ctx &c, const std::vector<double> &y, const std::vector<double> *den, const std::vector<double> &w,
                   const Val &st, const Val &ps, const char *stat, const std::vector<std::string> *by,
                   const char *ref, bool lvl, Val &x) {
  Val a = vobj();
  put(a, "y", vnums(y));
  put(a, "w", vnums(w));
  put(a, "strata", st);
  put(a, "psu", ps);
  put(a, "stat", vstr(stat));
  if (den != nullptr) put(a, "den", vnums(*den));
  if (by != nullptr) put(a, "by", vstrs(*by));
  if (ref != nullptr) put(a, "ref", vstr(ref));
  if (lvl && c.has("level")) put(a, "level", c["level"]);
  Ctx s{c.fn, &a, std::string(), {}};
  if (!svymx(s, x)) {
    c.err = s.err;
    return false;
  }
  for (const std::string &m : s.warn) c.warn.push_back(m);
  return true;
}

// A column of an svymx() table at row r (a table of one row holds
// single values).
inline double ncvcell(const Val &e, const char *k, std::size_t r) {
  const Val &v = vget(e, k);
  return num1(v.t == Val::ARR ? v.a[r] : v, NA);
}
inline std::vector<std::string> ncvdom(const Val &e) {
  const Val &dom = vget(e, "dom");
  std::vector<std::string> r(vlen(dom));
  for (std::size_t i = 0; i < r.size(); ++i) lab(dom.t == Val::ARR ? dom.a[i] : dom, r[i]);
  return r;
}

// .ncvbrr(): balanced repeated replication (Williams et al. 2015,
// section 2.2.3) of the totals of num (den null) or ratios num / den in
// the domains lev of g (null: one), estimates th; the half-samples of
// Sylvester's Hadamard matrix (.ncvfr()) on the strata st and units ps.
// .ncvhs(): the factors fr (ng replicates by np units) of the
// first-stage units and the unit pi of each of the n interviews: the
// half-samples of balanced repeated replication, or (jkn) the replicates
// of the stratified delete-one jackknife, replicate r without unit r and
// the other units of its stratum of n_h units at n_h / (n_h - 1), with
// its weight sc = (n_h - 1) / n_h in the variance (Wolter 2007, chapter 4).
struct Nhs {
  std::vector<double> fr, sc;
  std::vector<int> pi;
  std::size_t ng = 0, np = 0;
};
inline bool ncvhs(Ctx &c, std::size_t n, const Val &st, const Val &ps, double fay, Nhs &o, bool jkn = false) {
  std::map<std::string, int> pid, sid;
  std::vector<int> pi(n), h;
  std::vector<std::string> sk;
  std::vector<int> cnt;
  for (std::size_t i = 0; i < n; ++i) {
    const std::string sl = pkey(st.a[i]);
    const auto f = pid.emplace(sl + "\r" + pkey(ps.a[i]), sat<int>(pid.size()));
    pi[i] = f.first->second;
    if (!f.second) continue;
    const auto e = sid.emplace(sl, sat<int>(sid.size()));
    if (e.second) {
      std::string l;
      lab(st.a[i], l);
      sk.push_back(l);
      cnt.push_back(0);
    }
    h.push_back(e.first->second);
    cnt[sat<std::size_t>(e.first->second)] += 1;
  }
  if (jkn) {
    const std::size_t np = h.size();
    o = Nhs();
    o.fr.assign(np * np, 1.0);
    o.sc.resize(np);
    for (std::size_t r = 0; r < np; ++r) {
      const double m = cnt[sat<std::size_t>(h[r])];
      o.sc[r] = (m - 1) / m;
      for (std::size_t p = 0; p < np; ++p) {
        if (h[p] == h[r]) o.fr[r * np + p] = p == r ? 0.0 : m / (m - 1);
      }
    }
    o.pi = std::move(pi);
    o.ng = np;
    o.np = np;
    return true;
  }
  for (std::size_t j = 0; j < cnt.size(); ++j) {
    if (cnt[j] != 2) {
      return ckstop(c, "`var = \"brr\"` needs two first-stage units in every stratum: stratum %s has %d; "
                       "`var = \"jkn\"` takes any number from two", sk[j].c_str(), cnt[j]);
    }
  }
  const std::size_t np = h.size(), nh = sk.size();
  std::size_t ng = 2;
  while (ng < nh + 1) ng *= 2;
  std::vector<int> first(np, 0);
  {
    std::vector<int> seen(nh, 0);
    for (std::size_t p = 0; p < np; ++p) {
      first[p] = !seen[sat<std::size_t>(h[p])];
      seen[sat<std::size_t>(h[p])] = 1;
    }
  }
  std::vector<double> fr(ng * np);
  for (std::size_t r = 0; r < ng; ++r) {
    for (std::size_t p = 0; p < np; ++p) {
      int b = 0;
      for (std::size_t v = r & (sat<std::size_t>(h[p]) + 1); v; v >>= 1) b += static_cast<int>(v & 1);
      fr[r * np + p] = (b % 2 == 0) == (first[p] != 0) ? 2 - fay : fay;
    }
  }
  o.fr = std::move(fr);
  o.sc.clear();
  o.pi = std::move(pi);
  o.ng = ng;
  o.np = np;
  return true;
}

// .ncvrg(): the estimate of the domain in (one flag per interview) in
// each replicate: the total of num, or its ratio to the total of den.
inline std::vector<double> ncvrg(const std::vector<double> &num, const std::vector<double> *den,
                                 const std::vector<int> &in, const Nhs &hs) {
  const std::size_t np = hs.np;
  std::vector<double> tn(np, 0.0), td(np, 0.0), tg(hs.ng);
  for (std::size_t i = 0; i < num.size(); ++i) {
    tn[sat<std::size_t>(hs.pi[i])] += in[i] ? num[i] : 0.0;
    if (den != nullptr) td[sat<std::size_t>(hs.pi[i])] += in[i] ? (*den)[i] : 0.0;
  }
  for (std::size_t r = 0; r < hs.ng; ++r) {
    long double x = 0, y = 0;
    for (std::size_t p = 0; p < np; ++p) {
      x += static_cast<long double>(hs.fr[r * np + p]) * tn[p];
      if (den != nullptr) y += static_cast<long double>(hs.fr[r * np + p]) * td[p];
    }
    tg[r] = den != nullptr ? static_cast<double>(x) / static_cast<double>(y) : static_cast<double>(x);
  }
  return tg;
}

// .ncvrv(): the variance of the estimate th from its replicates tg, that
// of the half-samples with Fay's coefficient or the jackknife's.
inline double ncvrv(const std::vector<double> &tg, double th, const Nhs &hs, double fay) {
  long double sv = 0;
  for (std::size_t r = 0; r < hs.ng; ++r) {
    const double e = tg[r] - th;
    sv += hs.sc.empty() ? e * e : hs.sc[r] * (e * e);
  }
  if (!hs.sc.empty()) return static_cast<double>(sv);
  return static_cast<double>(sv) / (static_cast<double>(hs.ng) * ((1 - fay) * (1 - fay)));
}

inline bool ncvbrr(Ctx &c, const std::vector<double> &num, const std::vector<double> *den,
                   const std::vector<std::string> *g, const std::vector<std::string> &lev, const std::vector<double> &th,
                   const Val &st, const Val &ps, double fay, std::vector<double> &se, bool jkn = false) {
  const std::size_t n = num.size();
  Nhs hs;
  CK(ncvhs(c, n, st, ps, fay, hs, jkn));
  se.assign(lev.size(), NA);
  for (std::size_t k = 0; k < lev.size(); ++k) {
    std::vector<int> in(n);
    for (std::size_t i = 0; i < n; ++i) in[i] = g == nullptr || (*g)[i] == lev[k];
    se[k] = std::sqrt(ncvrv(ncvrg(num, den, in, hs), th[k], hs, fay));
  }
  return true;
}

// .ncvci() and .ncvlgt(): the log-transform (or Wald's) interval of an
// estimate e >= 0, and the logit-transform interval of a percentage.
inline void ncvci(double e, double s, double q, bool wald, double &lo, double &hi) {
  if (wald) {
    lo = e - q * s;
    hi = e + q * s;
    return;
  }
  const double h = q * s / e;
  lo = e == 0 ? 0 : e * std::exp(-h);
  hi = e == 0 ? 0 : e * std::exp(h);
}
inline void ncvlgt(double p, double s, double q, double &lo, double &hi) {
  const double f = p / 100, z = std::log(f / (1 - f)), h = q * (s / 100) / (f * (1 - f));
  lo = 100 / (1 + std::exp(-(z - h)));
  hi = 100 / (1 + std::exp(-(z + h)));
  if (p == 0) lo = hi = 0;
  if (p == 100) lo = hi = 100;
}
// .ncvrse(): the percent relative standard error of log(p) or log(100 - p).
inline double ncvrse(double p, double s) {
  if (p <= 50) return 100 * s / (p * std::fabs(std::log(p / 100)));
  if (p > 50) return 100 * s / ((100 - p) * std::fabs(std::log(1 - p / 100)));
  return NaN;
}
// .ncvcv(): the percent relative standard error, NA for an estimate of 0.
inline double ncvcv(double e, double s) { return e == 0 ? NA : 100 * s / std::fabs(e); }

// The rows of ncvrt() and ncvpc(), column by column.
struct Nrows {
  std::vector<double> yr, est, se, lo, hi, cv, rse, vt, sv, nv, n, pn, df, val;
  std::vector<std::string> pl, g;
  std::vector<int> fl, zr;
  void head(const Nunit &u, const std::string &dom) {
    yr.push_back(u.year);
    pl.push_back(u.lab);
    g.push_back(dom);
  }
};

// The options of ncvrt() and ncvpc() (.ncvopt() and the choices).
struct Nopt {
  double fay = 0, cvmax = 30;
  std::vector<double> yg;
  // kind: rate, total, prev, incident, pc; var: tsl, brr, jkn; prev: ovam, old, oiam
  int kind = 0, var = 0, ci = 0, prev = 0;
};
inline bool ncvopt(Ctx &c, Nopt &o) {
  Nv f, m;
  CK(cknumd(c, "fay", 0, f, 0, 1));
  if (f[0] >= 1) return ckstop(c, "`fay` must be below 1");
  CK(cknumd(c, "cvmax", 30, m, -HUGE_VAL, HUGE_VAL, true));
  o.fay = f[0];
  o.cvmax = m[0];
  return ncvyg(c, o.yg);
}

// .ncvpw1() and .ncvoia(): the prevalence weights of the interviews j
// of one year (Berzofsky, Zimmer and Krebs 2024, sections 3.1, 3.2, 5.2
// and 5.3), the weights times f.
inline double ncvrat(long double a, long double b, double z) {
  return b > 0 ? static_cast<double>(a) / static_cast<double>(b) : z;
}
inline void ncvpw1(const Ncvd &d, const std::vector<std::size_t> &j, const std::vector<double> &f, int m,
                   std::vector<double> &out) {
  const std::size_t n = j.size();
  std::vector<double> w(n), wv(n);
  for (std::size_t i = 0; i < n; ++i) {
    w[i] = d.w[j[i]] * f[i];
    wv[i] = d.wv[j[i]] * f[i];
  }
  out.assign(n, 0.0);
  if (m == 1) {
    out = w;
    return;
  }
  std::map<std::string, std::size_t> id;
  std::vector<std::size_t> u(n);
  for (std::size_t i = 0; i < n; ++i) u[i] = id.emplace(d.pk[j[i]], id.size()).first->second;
  const std::size_t K = id.size();
  std::vector<long double> sv(K, 0), swv(K, 0), snv(K, 0), s1(K, 0), s2(K, 0), sv1(K, 0), sv2(K, 0);
  std::vector<int> iv(n);
  for (std::size_t i = 0; i < n; ++i) {
    iv[i] = d.nv[j[i]] > 0;
    sv[u[i]] += iv[i];
    swv[u[i]] += static_cast<long double>(wv[i]) * iv[i];
    snv[u[i]] += d.nv[j[i]];
    s1[u[i]] += !d.h2[j[i]];
    s2[u[i]] += d.h2[j[i]] != 0;
    sv1[u[i]] += iv[i] && !d.h2[j[i]];
    sv2[u[i]] += iv[i] && d.h2[j[i]];
  }
  std::vector<int> vic(n);
  for (std::size_t i = 0; i < n; ++i) vic[i] = sv[u[i]] > 0;
  std::vector<double> p1(n);
  if (m == 0) {
    std::vector<double> p0(n);
    long double a = 0, b = 0;
    for (std::size_t i = 0; i < n; ++i) {
      p0[i] = vic[i] ? (iv[i] ? wv[i] : static_cast<double>(swv[u[i]])) / 2 : w[i];
      if (vic[i] && snv[u[i]] == 1) {
        b += p0[i];
        if (iv[i]) a += wv[i];
      }
    }
    const double f1 = ncvrat(a, b, 1);
    for (std::size_t i = 0; i < n; ++i) p1[i] = p0[i] * (vic[i] ? f1 : 1);
  } else {
    long double g5 = 0, g56 = 0, g4 = 0, g46 = 0, t1 = 0, w2 = 0, w8 = 0;
    for (std::size_t i = 0; i < n; ++i) {
      const bool a1 = s1[u[i]] > 0, a2 = s2[u[i]] > 0, v1 = sv1[u[i]] > 0, v2 = sv2[u[i]] > 0, b2 = a1 && a2;
      if (b2 && !v1 && v2) g5 += w[i];
      if (b2 && !v1) g56 += w[i];
      if (b2 && v1 && !v2) g4 += w[i];
      if (b2 && !v2) g46 += w[i];
      if (vic[i]) t1 += w[i];
      if (a1 && !a2 && !vic[i]) w2 += w[i];
      if (a2 && !a1 && !vic[i]) w8 += w[i];
    }
    const double p2 = ncvrat(g5, g56, 0), p8 = ncvrat(g4, g46, 0);
    const double tu = static_cast<double>(t1) + p2 * static_cast<double>(w2) + p8 * static_cast<double>(w8);
    const double oi = ncvrat(tu, t1, 1);
    std::vector<double> p0(n);
    for (std::size_t i = 0; i < n; ++i) p0[i] = w[i] * (vic[i] ? oi : 1);
    double r[7];
    for (int t = 1; t <= 7; ++t) {
      long double a = 0, b = 0;
      for (std::size_t i = 0; i < n; ++i) {
        if (d.tis[j[i]] != t) continue;
        b += p0[i];
        if (vic[i]) a += p0[i];
      }
      r[t - 1] = ncvrat(a, b, NA);
    }
    long double sr = 0;
    int nr = 0;
    for (int t = 1; t < 7; ++t) {
      if (std::isnan(r[t])) continue;
      sr += r[t];
      ++nr;
    }
    const double bf = nr > 0 && !std::isnan(r[0]) && r[0] > 0 ? static_cast<double>(sr) / nr / r[0] : 1;
    for (std::size_t i = 0; i < n; ++i) p1[i] = p0[i] * (vic[i] && d.tis[j[i]] == 1 ? bf : 1);
  }
  long double tw = 0, tv = 0, tn = 0;
  for (std::size_t i = 0; i < n; ++i) {
    tw += w[i];
    if (vic[i]) {
      tv += p1[i];
    } else {
      tn += p1[i];
    }
  }
  const double f2 = ncvrat(tw - tv, tn, 1);
  for (std::size_t i = 0; i < n; ++i) out[i] = vic[i] ? p1[i] : p1[i] * f2;
}

// .ncvpwy(): the prevalence weights of the interviews s, each year on its
// own, the weights times f.
inline std::vector<double> ncvpwy(const Ncvd &d, const std::vector<std::size_t> &s, int m, const std::vector<double> &f) {
  std::vector<double> out(s.size()), ys;
  for (std::size_t q : s) {
    if (std::find(ys.begin(), ys.end(), d.yr[q]) == ys.end()) ys.push_back(d.yr[q]);
  }
  for (double t : ys) {
    std::vector<std::size_t> j, at;
    std::vector<double> fj;
    for (std::size_t i = 0; i < s.size(); ++i) {
      if (d.yr[s[i]] != t) continue;
      j.push_back(s[i]);
      at.push_back(i);
      fj.push_back(f.empty() ? 1.0 : f[i]);
    }
    std::vector<double> o;
    ncvpw1(d, j, fj, m, o);
    for (std::size_t i = 0; i < at.size(); ++i) out[at[i]] = o[i];
  }
  return out;
}

// .ncvpwf(): the prevalence weights of the whole sample, or the refusal
// of a file whose victims' weights leave nothing for the non-victims.
inline bool ncvpwf(Ctx &c, const Ncvd &d, const std::vector<std::size_t> &s, int m, std::vector<double> &pw) {
  static const char *const mn[] = {"ovam", "old", "oiam"};
  pw = ncvpwy(d, s, m, std::vector<double>());
  for (std::size_t i = 0; i < s.size(); ++i) {
    if (!d.pv[s[i]] && pw[i] <= 0) {
      return ckstop(c, "the victims' prevalence weights exceed the weights of the year: the file is too small for "
                       "prev = \"%s\"", mn[m]);
    }
  }
  return true;
}

// .ncvnod(): the years of the interviews s in which V2117 or V2118 is
// missing, sorted.
inline std::vector<double> ncvnod(const Ncvd &d, const std::vector<std::size_t> &s) {
  std::vector<double> y;
  std::string l;
  for (std::size_t q : s) {
    if (!lab(d.st[q], l) || !lab(d.ps[q], l)) y.push_back(d.yr[q]);
  }
  std::sort(y.begin(), y.end());
  y.erase(std::unique(y.begin(), y.end()), y.end());
  return y;
}
// .ncvnds(): the refusal of a test or a criterion over such years.
inline bool ncvnds(Ctx &c, const Ncvd &d, const std::vector<std::size_t> &s) {
  const std::vector<double> nd = ncvnod(d, s);
  if (nd.empty()) return true;
  return ckstop(c, "V2117 or V2118 is missing in interviews of %s: no standard error can be computed for them",
                ncvlab(nd).c_str());
}

// .ncvpv1(): a prevalence of the interviews s.
inline bool ncvpv1(Ctx &c, const Ncvd &d, const std::vector<std::size_t> &s, const Val &st, const Nunit &u,
                   const Nopt &o, Nrows &r) {
  CK(ncvpck(c, d, s));
  std::vector<double> pw;
  CK(ncvpwf(c, d, s, o.prev, pw));
  std::vector<double> y;
  std::vector<std::string> g;
  for (std::size_t q : s) {
    y.push_back(d.pv[q]);
    if (d.by) g.push_back(d.g[q]);
  }
  const Val ps = ncvps(d, s);
  Val x, xt;
  CK(ncvsvy(c, y, nullptr, pw, st, ps, "mean", d.by ? &g : nullptr, nullptr, true, x));
  CK(ncvsvy(c, y, nullptr, pw, st, ps, "total", d.by ? &g : nullptr, nullptr, true, xt));
  const Val &e = vget(x, "est"), &et = vget(xt, "est");
  const std::vector<std::string> dom = ncvdom(e);
  const std::size_t nd = dom.size();
  std::vector<double> th(nd), se(nd), tv(nd), sv(nd);
  for (std::size_t k = 0; k < nd; ++k) {
    th[k] = ncvcell(e, "est", k);
    se[k] = ncvcell(e, "se", k);
    tv[k] = ncvcell(et, "est", k);
    sv[k] = ncvcell(et, "se", k);
  }
  if (o.var != 0) {
    Nhs hs;
    CK(ncvhs(c, s.size(), st, ps, o.fay, hs, o.var == 2));
    std::vector<long double> a(nd, 0), b(nd, 0);
    for (std::size_t rr = 0; rr < hs.ng; ++rr) {
      std::vector<double> f(s.size());
      for (std::size_t i = 0; i < s.size(); ++i) f[i] = hs.fr[rr * hs.np + sat<std::size_t>(hs.pi[i])];
      const std::vector<double> pr = ncvpwy(d, s, o.prev, f);
      for (std::size_t k = 0; k < nd; ++k) {
        long double t = 0, n = 0;
        for (std::size_t i = 0; i < s.size(); ++i) {
          if (d.by && g[i] != dom[k]) continue;
          t += static_cast<long double>(pr[i]) * y[i];
          n += pr[i];
        }
        const double e1 = static_cast<double>(t) / static_cast<double>(n) - th[k], e2 = static_cast<double>(t) - tv[k];
        a[k] += hs.sc.empty() ? e1 * e1 : hs.sc[rr] * (e1 * e1);
        b[k] += hs.sc.empty() ? e2 * e2 : hs.sc[rr] * (e2 * e2);
      }
    }
    const double dv = hs.sc.empty() ? static_cast<double>(hs.ng) * ((1 - o.fay) * (1 - o.fay)) : 1.0;
    for (std::size_t k = 0; k < nd; ++k) {
      se[k] = std::sqrt(static_cast<double>(a[k]) / dv);
      sv[k] = std::sqrt(static_cast<double>(b[k]) / dv);
    }
  }
  double lv = 0.95;
  if (c.has("level")) lv = num1(c["level"], 0.95);
  for (std::size_t k = 0; k < nd; ++k) {
    const double df = ncvcell(e, "df", k), p = 100 * th[k], sp = 100 * se[k], rs = ncvrse(p, sp);
    const double q = o.ci == 2 ? clab_qnorm(0.5 + lv / 2) : clab_qt(0.5 + lv / 2, df, 1);
    double lo = 0, hi = 0;
    if (o.ci >= 1) {
      ncvci(p, sp, q, true, lo, hi);
    } else {
      ncvlgt(p, sp, q, lo, hi);
    }
    std::vector<std::string> ks;
    for (std::size_t i = 0; i < s.size(); ++i) {
      if (y[i] > 0 && (!d.by || g[i] == dom[k])) ks.push_back(d.pk[s[i]]);
    }
    std::sort(ks.begin(), ks.end());
    const double nv = static_cast<double>(std::unique(ks.begin(), ks.end()) - ks.begin());
    r.head(u, dom[k]);
    r.est.push_back(p);
    r.se.push_back(sp);
    r.lo.push_back(lo);
    r.hi.push_back(hi);
    r.cv.push_back(ncvcv(p, sp));
    r.rse.push_back(rs);
    r.vt.push_back(tv[k]);
    r.sv.push_back(sv[k]);
    r.nv.push_back(nv);
    r.n.push_back(ncvcell(e, "n", k));
    long double pn = 0;
    for (std::size_t i = 0; i < s.size(); ++i) {
      if (!d.by || g[i] == dom[k]) pn += pw[i];
    }
    r.pn.push_back(static_cast<double>(pn));
    r.df.push_back(df);
    r.fl.push_back(std::isnan(rs) || rs > o.cvmax || nv <= 10);
  }
  return true;
}

// .ncvrt1(): a rate or total of the interviews s.
inline bool ncvrt1(Ctx &c, const Ncvd &d, const std::vector<std::size_t> &s, const Val &st, const Nunit &u,
                   const Nopt &o, Nrows &r) {
  const bool rt = o.kind == 0;
  if (o.kind == 2) return ncvpv1(c, d, s, st, u, o, r);
  std::vector<double> y, w, vw;
  std::vector<std::string> g;
  for (std::size_t q : s) {
    y.push_back(d.vw[q] / d.w[q]);
    w.push_back(d.w[q]);
    vw.push_back(d.vw[q]);
    if (d.by) g.push_back(d.g[q]);
  }
  const Val ps = ncvps(d, s);
  Val x;
  CK(ncvsvy(c, y, nullptr, w, st, ps, rt ? "mean" : "total", d.by ? &g : nullptr, nullptr, true, x));
  const Val &e = vget(x, "est");
  const std::vector<std::string> dom = ncvdom(e);
  std::vector<double> th, se, cv;
  for (std::size_t k = 0; k < dom.size(); ++k) {
    th.push_back(ncvcell(e, "est", k));
    se.push_back(ncvcell(e, "se", k));
    cv.push_back(ncvcell(e, "cv", k));
  }
  if (o.var != 0) {
    CK(ncvbrr(c, vw, rt ? &w : nullptr, d.by ? &g : nullptr, dom, th, st, ps, o.fay, se, o.var == 2));
    for (std::size_t k = 0; k < dom.size(); ++k) cv[k] = ncvcv(th[k], se[k]);
  }
  double lv = 0.95;
  if (c.has("level")) lv = num1(c["level"], 0.95);
  const double m = rt ? 1000 : 1;
  for (std::size_t k = 0; k < dom.size(); ++k) {
    long double nv = 0, pn = 0;
    for (std::size_t j = 0; j < s.size(); ++j) {
      if (d.by && g[j] != dom[k]) continue;
      nv += d.nv[s[j]];
      pn += w[j];
    }
    r.pn.push_back(static_cast<double>(pn));
    const double df = ncvcell(e, "df", k), es = m * th[k], ss = m * se[k];
    // ci = "bjs": the normal quantile and the Wald form, as BJS prints
    const double q = o.ci == 2 ? clab_qnorm(0.5 + lv / 2) : clab_qt(0.5 + lv / 2, df, 1);
    double lo = 0, hi = 0;
    ncvci(es, ss, q, o.ci >= 1, lo, hi);
    r.head(u, dom[k]);
    r.est.push_back(es);
    r.se.push_back(ss);
    r.lo.push_back(lo);
    r.hi.push_back(hi);
    r.cv.push_back(cv[k]);
    r.nv.push_back(static_cast<double>(nv));
    r.n.push_back(ncvcell(e, "n", k));
    r.df.push_back(df);
    r.fl.push_back(std::isnan(cv[k]) || cv[k] > o.cvmax || static_cast<double>(nv) <= 10);
  }
  return true;
}

// .ncvpc1(): a percentage of the interviews s; a domain without a
// victimisation of the type a row of NaN (its interviews counted with
// another domain for svymx(), to which they add 0).
inline bool ncvpc1(Ctx &c, const Ncvd &d, const std::vector<std::size_t> &s, const Val &st, const Nunit &u,
                   const Nopt &o, Nrows &r) {
  std::vector<double> y, x, w, va, vw;
  std::vector<std::string> gg;
  for (std::size_t q : s) {
    y.push_back(d.va[q] / d.w[q]);
    x.push_back(d.vw[q] / d.w[q]);
    w.push_back(d.w[q]);
    va.push_back(d.va[q]);
    vw.push_back(d.vw[q]);
    gg.push_back(d.by ? d.g[q] : "all");
  }
  std::vector<std::string> lev = gg;
  std::sort(lev.begin(), lev.end());
  lev.erase(std::unique(lev.begin(), lev.end()), lev.end());
  std::vector<int> ok(lev.size());
  std::vector<std::string> lok;
  for (std::size_t k = 0; k < lev.size(); ++k) {
    long double t = 0;
    for (std::size_t j = 0; j < s.size(); ++j) {
      if (gg[j] == lev[k]) t += vw[j];
    }
    ok[k] = static_cast<double>(t) > 0;
    if (ok[k]) lok.push_back(lev[k]);
  }
  std::vector<double> th(lev.size(), NaN), se(lev.size(), NaN);
  const Val ps = ncvps(d, s);
  Val res;
  if (!lok.empty()) {
    std::vector<std::string> g2 = gg;
    for (std::string &e : g2) {
      if (std::find(lok.begin(), lok.end(), e) == lok.end()) e = lok[0];
    }
    CK(ncvsvy(c, y, &x, w, st, ps, "ratio", d.by ? &g2 : nullptr, nullptr, true, res));
    const Val &e = vget(res, "est");
    const std::vector<std::string> dom = ncvdom(e);
    std::vector<double> tk;
    for (std::size_t k = 0; k < lev.size(); ++k) {
      if (!ok[k]) continue;
      const std::size_t i = sat<std::size_t>(std::find(dom.begin(), dom.end(), lev[k]) - dom.begin());
      th[k] = ncvcell(e, "est", i);
      se[k] = ncvcell(e, "se", i);
      tk.push_back(th[k]);
    }
    if (o.var != 0) {
      std::vector<double> sb;
      CK(ncvbrr(c, va, &vw, d.by ? &gg : nullptr, lok, tk, st, ps, o.fay, sb, o.var == 2));
      for (std::size_t k = 0, j = 0; k < lev.size(); ++k) {
        if (ok[k]) se[k] = sb[j++];
      }
    }
  } else {
    CK(ncvsvy(c, std::vector<double>(s.size(), 0.0), nullptr, w, st, ps, "total", nullptr, nullptr, true, res));
  }
  const double df = ncvcell(vget(res, "est"), "df", 0);
  double lv = 0.95;
  if (c.has("level")) lv = num1(c["level"], 0.95);
  const double q = clab_qt(0.5 + lv / 2, df, 1);
  for (std::size_t k = 0; k < lev.size(); ++k) {
    long double nv = 0;
    for (std::size_t j = 0; j < s.size(); ++j) {
      if (gg[j] == lev[k]) nv += d.nv[s[j]];
    }
    const double p = 100 * th[k], sp = 100 * se[k], rs = ncvrse(p, sp);
    double lo = 0, hi = 0;
    ncvlgt(p, sp, q, lo, hi);
    r.head(u, lev[k]);
    r.est.push_back(p);
    r.se.push_back(sp);
    r.lo.push_back(lo);
    r.hi.push_back(hi);
    r.cv.push_back(ncvcv(p, sp));
    r.rse.push_back(rs);
    r.nv.push_back(static_cast<double>(nv));
    r.df.push_back(df);
    // a percentage of 0 is marked as rounding to zero, not flagged by a
    // relative standard error it does not have
    const bool zero = p == 0;
    r.fl.push_back((!zero && (std::isnan(rs) || rs > o.cvmax)) || static_cast<double>(nv) <= 10);
    r.zr.push_back(zero);
  }
  return true;
}

// .ncvpt(): the rows of an estimate whose design variables are missing:
// the estimates of each domain without svymx(); no standard error,
// interval or degrees of freedom, and a flag by the count only.
inline bool ncvpt(Ctx &c, const Ncvd &d, const std::vector<std::size_t> &s, const Nunit &u, const Nopt &o,
                  Nrows &r) {
  const std::size_t n = s.size();
  std::vector<std::string> g(n, "all");
  std::vector<double> w(n), num(n), den(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (d.by) g[i] = d.g[s[i]];
    w[i] = d.w[s[i]];
    num[i] = o.kind == 4 ? d.va[s[i]] : d.vw[s[i]];
  }
  if (o.kind == 2) {
    CK(ncvpck(c, d, s));
    CK(ncvpwf(c, d, s, o.prev, w));
    for (std::size_t i = 0; i < n; ++i) num[i] = w[i] * d.pv[s[i]];
  }
  for (std::size_t i = 0; i < n; ++i) den[i] = o.kind == 4 ? d.vw[s[i]] : w[i];
  std::vector<std::string> lev = g;
  std::sort(lev.begin(), lev.end());
  lev.erase(std::unique(lev.begin(), lev.end()), lev.end());
  for (const std::string &l : lev) {
    long double a = 0, b = 0, nv = 0, cnt = 0, pn = 0;
    std::vector<std::string> ks;
    for (std::size_t i = 0; i < n; ++i) {
      if (g[i] != l) continue;
      a += num[i];
      b += den[i];
      pn += w[i];
      nv += d.nv[s[i]];
      cnt += 1;
      if (o.kind == 2 && d.pv[s[i]]) ks.push_back(d.pk[s[i]]);
    }
    const double sa = static_cast<double>(a), sb = static_cast<double>(b);
    double nvic = static_cast<double>(nv);
    if (o.kind == 2) {
      std::sort(ks.begin(), ks.end());
      nvic = static_cast<double>(std::unique(ks.begin(), ks.end()) - ks.begin());
    }
    r.head(u, l);
    r.est.push_back(o.kind == 0 ? 1000 * (sa / sb) : o.kind == 2 || o.kind == 4 ? 100 * (sa / sb) : sa);
    r.se.push_back(NA);
    r.lo.push_back(NA);
    r.hi.push_back(NA);
    r.cv.push_back(NA);
    r.rse.push_back(NA);
    r.vt.push_back(sa);
    r.sv.push_back(NA);
    r.nv.push_back(nvic);
    r.n.push_back(static_cast<double>(cnt));
    r.pn.push_back(static_cast<double>(pn));
    r.df.push_back(NA);
    r.fl.push_back(nvic <= 10 ? 1 : -1);
    r.zr.push_back(r.est.back() == 0);
  }
  return true;
}

// ncvrt() and ncvpc() (R/ncv.R): each estimate of .ncvset(), by .ncvone().
inline bool ncvest(Ctx &c, const Nopt &o, const std::string *chr, const std::vector<double> *val, const Npo &po,
                   Val &out) {
  Ncvd d;
  CK(ncvdat(c, d, chr, val, po));
  std::vector<Nunit> us;
  CK(ncvset(c, d, us));
  // val = NULL: every code of chr in the victimisations of the type
  std::vector<double> cds;
  if (chr != nullptr && val == nullptr) {
    for (double e : d.ic) {
      if (!std::isnan(e)) cds.push_back(e);
    }
    std::sort(cds.begin(), cds.end());
    cds.erase(std::unique(cds.begin(), cds.end()), cds.end());
    if (cds.empty()) {
      return ckstop(c, "column %s of `inc` holds no code in the victimisations of the type", chr->c_str());
    }
  }
  const bool all = !cds.empty();
  Nrows r;
  bool pool = false;
  std::vector<double> nod;
  for (const Nunit &u : us) {
    pool = u.pool;
    std::vector<std::size_t> s;
    for (std::size_t q = 0; q < d.yr.size(); ++q) {
      if (std::find(u.yrs.begin(), u.yrs.end(), d.yr[q]) != u.yrs.end()) s.push_back(q);
    }
    for (std::size_t k = 0; k < (all ? cds.size() : 1); ++k) {
      if (all) ncvva(d, cds[k]);
      CK(ncvtwo(c, s.size(), u.pool ? u.lab : rfmt7(u.year)));
      const std::vector<double> nd = ncvnod(d, s);
      if (!nd.empty()) {
        nod.insert(nod.end(), nd.begin(), nd.end());
        CK(ncvpt(c, d, s, u, o, r));
      } else {
        Val st;
        CK(ncvst(c, d, s, u.yrs, o.yg, st));
        CK(o.kind == 4 ? ncvpc1(c, d, s, st, u, o, r) : ncvrt1(c, d, s, st, u, o, r));
      }
      if (all) r.val.resize(r.g.size(), cds[k]);
    }
  }
  if (!nod.empty()) {
    std::sort(nod.begin(), nod.end());
    nod.erase(std::unique(nod.begin(), nod.end()), nod.end());
    c.warn.push_back(std::string(c.fn) + ": V2117 or V2118 is missing in interviews of " + ncvlab(nod) +
                     ": the estimates with them have no standard error");
  }
  static const char *const kn[] = {"rate", "total", "prev", "incident", "pc"};
  Frame f;
  if (pool) {
    f.str("pool", r.pl);
  } else {
    f.num("year", r.yr);
  }
  if (all) f.num("val", r.val);
  if (d.by) f.str("group", r.g);
  f.num(kn[o.kind], r.est);
  f.num("se", r.se);
  f.num("lo", r.lo);
  f.num("hi", r.hi);
  f.num("cv", r.cv);
  if (o.kind == 2 || o.kind == 4) f.num("rse", r.rse);
  if (o.kind == 2) {
    f.num("vict", r.vt);
    f.num("sev", r.sv);
  }
  f.num("nvic", r.nv);
  if (o.kind != 4) {
    f.num("n", r.n);
    f.num("N", r.pn);
  }
  f.num("df", r.df);
  f.lgl("flag", r.fl.data(), r.fl.size());
  if (o.kind == 4) f.lgl("zero", r.zr.data(), r.zr.size());
  out = f.o;
  return true;
}

// .ncvpo(): the options of .ncvdat() for the estimate kind.
inline Npo ncvpo(int kind, int prev) {
  Npo p;
  p.ie = kind == 3;
  p.pv = kind == 2;
  p.oiam = kind == 2 && prev == 2;
  return p;
}

bool ncvrt(Ctx &c, Val &out) {
  Nopt o;
  CK(ncvopt(c, o));
  CK(ckarg(c, "est", {"rate", "total", "prev", "incident"}, o.kind));
  CK(ckarg(c, "var", {"tsl", "brr", "jkn"}, o.var));
  CK(ckarg(c, "ci", {"log", "wald", "bjs"}, o.ci));
  CK(ckarg(c, "prev", {"ovam", "old", "oiam"}, o.prev));
  return ncvest(c, o, nullptr, nullptr, ncvpo(o.kind, o.prev), out);
}

// ncvpc() (R/ncv.R).
bool ncvpc(Ctx &c, Val &out) {
  Nopt o;
  CK(ncvopt(c, o));
  o.kind = 4;
  CK(ckarg(c, "var", {"tsl", "brr", "jkn"}, o.var));
  int est = 0;
  CK(ckarg(c, "est", {"vic", "incident"}, est));
  std::string chr;
  CK(pnltxt(c, "chr", nullptr, chr));
  Nv v;
  const Val &vo = c["val"];
  const Val &v1 = vo.t == Val::ARR && vo.a.size() == 1 ? vo.a[0] : vo;
  const bool all = v1.t == Val::STR && v1.s == "all";
  if (all) {
    // every code: R's val = NULL, which JSON cannot tell from left out
  } else if (c.has("val")) {
    CK(cknum(c, c["val"], "val", v, false));
  } else {
    v.v.assign(1, 1.0);
  }
  int na = 0;
  CK(ckarg(c, "na", {"denominator", "drop"}, na));
  Npo po;
  po.ie = est == 1;
  po.drop = na == 1;
  return ncvest(c, o, &chr, all ? nullptr : &v.v, po, out);
}

// ncvdf() (R/ncv.R): each pair of groups as two domains of one svymx().
bool ncvdf(Ctx &c, Val &out) {
  int kind = 0, prev = 0, var = 0, na = 0;
  CK(ckarg(c, "est", {"rate", "total", "prev", "incident", "pc"}, kind));
  CK(ckarg(c, "prev", {"ovam", "old", "oiam"}, prev));
  CK(ckarg(c, "var", {"tsl", "jkn"}, var));
  CK(ckarg(c, "na", {"denominator", "drop"}, na));
  std::vector<double> yg, a, b;
  CK(ncvyg(c, yg));
  CK(ncvyrs(c, c["a"], "a", a));
  CK(ncvyrs(c, c["b"], "b", b));
  const Val &gp = c["grp"];
  if (gp.t != Val::NUL && !c.has("by")) return ckstop(c, "`grp` needs `by`");
  std::vector<std::string> grp;
  if (gp.t != Val::NUL) {
    bool okg = gp.t != Val::OBJ && vlen(gp) >= 1 && vlen(gp) <= 2;
    for (std::size_t i = 0; okg && i < vlen(gp); ++i) {
      std::string l;
      okg = lab(gp.t == Val::ARR ? gp.a[i] : gp, l);
      grp.push_back(l);
    }
    if (!okg) return ckstop(c, "`grp` must be one or two groups");
    if (grp.size() == 1) grp.push_back(grp[0]);
  }
  Ncvd d;
  if (kind == 4) {
    // .ncvdfd(): the data of ncvpc()
    if (!c.has("chr")) return ckstop(c, "`chr` is needed for est = \"pc\"");
    std::string chr;
    CK(pnltxt(c, "chr", nullptr, chr));
    Nv val;
    if (c.has("val")) {
      CK(cknum(c, c["val"], "val", val, false));
    } else {
      val.v.assign(1, 1.0);
    }
    Npo po;
    po.drop = na == 1;
    CK(ncvdat(c, d, &chr, &val.v, po));
  } else {
    CK(ncvdat(c, d, nullptr, nullptr, ncvpo(kind, prev)));
  }
  std::vector<double> ys = a;
  ys.insert(ys.end(), b.begin(), b.end());
  std::sort(ys.begin(), ys.end());
  ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
  auto in = [](const std::vector<double> &v, double e) { return std::find(v.begin(), v.end(), e) != v.end(); };
  std::vector<std::size_t> s;
  for (std::size_t q = 0; q < d.yr.size(); ++q) {
    if (in(ys, d.yr[q])) s.push_back(q);
  }
  CK(ncvtwo(c, s.size(), ncvlab(ys)));
  CK(ncvnds(c, d, s));
  Val st;
  CK(ncvst(c, d, s, ys, yg, st));
  std::vector<std::pair<std::string, std::string>> prs;
  if (!d.by) {
    prs.emplace_back("", "");
  } else if (!grp.empty()) {
    prs.emplace_back(grp[0], grp[1]);
  } else {
    std::vector<std::string> lev;
    for (std::size_t q : s) lev.push_back(d.g[q]);
    std::sort(lev.begin(), lev.end());
    lev.erase(std::unique(lev.begin(), lev.end()), lev.end());
    for (const std::string &k : lev) prs.emplace_back(k, k);
  }
  bool share = false;
  for (double e : a) share = share || in(b, e);
  for (const auto &p : prs) {
    if (share && p.first == p.second) return ckstop(c, "`a` and `b` share years of the same group");
  }
  const std::string la = ncvlab(a), lb = ncvlab(b);
  std::vector<double> y, w, den;
  if (kind == 2) {
    CK(ncvpck(c, d, s));
    CK(ncvpwf(c, d, s, prev, w));
  }
  for (std::size_t j = 0; j < s.size(); ++j) {
    const std::size_t q = s[j];
    if (kind == 2) {
      y.push_back(d.pv[q]);
    } else {
      y.push_back((kind == 4 ? d.va[q] : d.vw[q]) / d.w[q]);
      w.push_back(d.w[q]);
    }
    if (kind == 4) den.push_back(d.vw[q] / d.w[q]);
  }
  const Val ps = ncvps(d, s);
  const char *const stat = kind == 0 || kind == 2 ? "mean" : kind == 4 ? "ratio" : "total";
  const double m = kind == 0 ? 1000 : kind == 2 || kind == 4 ? 100 : 1;
  Nhs hs;
  std::vector<double> vw, va;
  if (var == 1) {
    CK(ncvhs(c, s.size(), st, ps, 0, hs, true));
    for (std::size_t q : s) {
      vw.push_back(d.vw[q]);
      if (kind == 4) va.push_back(d.va[q]);
    }
  }
  std::vector<std::string> oa, ob, ga, gb;
  std::vector<double> ea, sea, eb, seb, df, se, z, pv;
  for (const auto &p : prs) {
    std::vector<std::string> lb3(s.size());
    bool anya = false, anyb = false;
    for (std::size_t j = 0; j < s.size(); ++j) {
      const std::size_t q = s[j];
      const bool ia = in(a, d.yr[q]) && (!d.by || d.g[q] == p.first);
      const bool ib = !ia && in(b, d.yr[q]) && (!d.by || d.g[q] == p.second);
      lb3[j] = ia ? "a" : ib ? "b" : "-";
      anya = anya || ia;
      anyb = anyb || ib;
    }
    for (int t = 0; t < 2; ++t) {
      if (t == 0 ? anya : anyb) continue;
      const std::string &l = t == 0 ? la : lb;
      if (!d.by) return ckstop(c, "no interview of positive weight in %s", l.c_str());
      return ckstop(c, "group %s has no interview of positive weight in %s", (t == 0 ? p.first : p.second).c_str(),
                    l.c_str());
    }
    oa.push_back(la);
    ob.push_back(lb);
    ga.push_back(p.first);
    gb.push_back(p.second);
    if (kind == 4) {
      // a domain without a victimisation of the type has no percentage;
      // the other interviews, when they have none, are counted with b
      bool pa = false, pb = false, pm = false;
      for (std::size_t j = 0; j < s.size(); ++j) {
        if (den[j] == 0) continue;
        pa = pa || lb3[j] == "a";
        pb = pb || lb3[j] == "b";
        pm = pm || lb3[j] == "-";
      }
      if (!pa || !pb) {
        for (std::vector<double> *v : {&ea, &sea, &eb, &seb, &df, &se, &z, &pv}) v->push_back(NaN);
        continue;
      }
      if (!pm) {
        for (std::string &l : lb3) {
          if (l == "-") l = "b";
        }
      }
    }
    Val x;
    CK(ncvsvy(c, y, kind == 4 ? &den : nullptr, w, st, ps, stat, &lb3, "b", false, x));
    const Val &e = vget(x, "est"), &k = vget(x, "cmp");
    const std::vector<std::string> dom = ncvdom(e), dk = ncvdom(k);
    const std::size_t ia = sat<std::size_t>(std::find(dom.begin(), dom.end(), "a") - dom.begin()),
                      ib = sat<std::size_t>(std::find(dom.begin(), dom.end(), "b") - dom.begin()),
                      kc = sat<std::size_t>(std::find(dk.begin(), dk.end(), "a") - dk.begin());
    double s3[3] = {ncvcell(e, "se", ia), ncvcell(e, "se", ib), ncvcell(k, "se", kc)};
    if (var == 1) {
      // .ncvdfj(): the jackknife of the two estimates and their difference
      const double th[2] = {ncvcell(e, "est", ia), ncvcell(e, "est", ib)};
      std::vector<int> ina(s.size()), inb(s.size());
      for (std::size_t j = 0; j < s.size(); ++j) {
        ina[j] = lb3[j] == "a";
        inb[j] = lb3[j] == "b";
      }
      std::vector<double> ta, tb;
      if (kind == 2) {
        for (std::size_t r = 0; r < hs.ng; ++r) {
          std::vector<double> f(s.size());
          for (std::size_t j = 0; j < s.size(); ++j) f[j] = hs.fr[r * hs.np + sat<std::size_t>(hs.pi[j])];
          const std::vector<double> pw = ncvpwy(d, s, prev, f);
          long double sna = 0, da = 0, nb = 0, db = 0;
          for (std::size_t j = 0; j < s.size(); ++j) {
            if (ina[j]) {
              sna += static_cast<long double>(pw[j]) * y[j];
              da += pw[j];
            }
            if (inb[j]) {
              nb += static_cast<long double>(pw[j]) * y[j];
              db += pw[j];
            }
          }
          ta.push_back(static_cast<double>(sna) / static_cast<double>(da));
          tb.push_back(static_cast<double>(nb) / static_cast<double>(db));
        }
      } else {
        const std::vector<double> &num = kind == 4 ? va : vw;
        const std::vector<double> *dn = kind == 0 ? &w : kind == 4 ? &vw : nullptr;
        ta = ncvrg(num, dn, ina, hs);
        tb = ncvrg(num, dn, inb, hs);
      }
      std::vector<double> td(ta.size());
      for (std::size_t r = 0; r < ta.size(); ++r) td[r] = ta[r] - tb[r];
      s3[0] = std::sqrt(ncvrv(ta, th[0], hs, 0));
      s3[1] = std::sqrt(ncvrv(tb, th[1], hs, 0));
      s3[2] = std::sqrt(ncvrv(td, th[0] - th[1], hs, 0));
    }
    ea.push_back(m * ncvcell(e, "est", ia));
    sea.push_back(m * s3[0]);
    eb.push_back(m * ncvcell(e, "est", ib));
    seb.push_back(m * s3[1]);
    df.push_back(m * ncvcell(k, "diff", kc));
    se.push_back(m * s3[2]);
    z.push_back(std::fabs(df.back()) / se.back());
    pv.push_back(2 * clab_pnorm(-z.back()));
  }
  Frame f;
  f.str("a", oa);
  f.str("b", ob);
  if (d.by) {
    f.str("ga", ga);
    f.str("gb", gb);
  }
  f.num("ea", ea);
  f.num("sea", sea);
  f.num("eb", eb);
  f.num("seb", seb);
  f.num("diff", df);
  f.num("se", se);
  f.num("z", z);
  f.num("p", pv);
  out = f.o;
  return true;
}

// ncvst() (R/ncv.R): the estimates of each area and period by the
// state-level guide (Moore and Berzofsky 2023), its evaluation criteria
// (section 2), verdict and mitigation (section 3) and tests (section 5).

// The options of ncvst() (.ncvsop()).
struct Nsop {
  int kind = 0, ci = 0;  // kind: rate, total, pc
  double cvmax = 50, nmin = 10, rrmin = 70, rbmax = 0;
  bool hasrb = false, hasyg = false, jkn = false;
  std::vector<double> yg;
};

// .ncvsts(): the strata of the interviews s, V2117 as it is or those of
// the Year Groups.
inline bool ncvsts(Ctx &c, const Ncvd &d, const std::vector<std::size_t> &s, const std::vector<double> &yrs,
                   const Nsop &o, Val &st) {
  if (o.hasyg) return ncvst(c, d, s, yrs, o.yg, st);
  st = varr();
  for (std::size_t q : s) {
    std::string l;
    st.a.push_back(lab(d.st[q], l) ? vstr(l) : Val());
  }
  return true;
}

// The labels of a column (as.character(), null when missing) as values
// and as text with whether each is there.
inline Val ncvlv(const std::vector<Val> &v, std::vector<std::string> &s, std::vector<int> &ok) {
  Val a = varr();
  s.assign(v.size(), std::string());
  ok.assign(v.size(), 0);
  for (std::size_t i = 0; i < v.size(); ++i) {
    ok[i] = lab(v[i], s[i]);
    a.a.push_back(ok[i] ? vstr(s[i]) : Val());
  }
  return a;
}

// A column of numbers of a table (.cknum() of the column).
inline bool ncvcn(Ctx &c, const Ptab &t, const char *k, const char *w, std::vector<double> &x, double mn,
                  bool positive) {
  Val a = varr();
  a.a = t[k];
  Nv d;
  CK(cknum(c, a, w, d, false, mn, HUGE_VAL, positive));
  x = d.v;
  return true;
}

// The flagged rows of a criterion table, per area.
struct Ncrit {
  bool on = false;
  std::vector<std::string> area;
  std::vector<int> ok, fl;
  // .ncvany(): -1 not assessed (no row), else whether a row is flagged
  int any(const std::string &k) const {
    if (!on) return -1;
    int r = -1;
    for (std::size_t i = 0; i < area.size(); ++i) {
      if (!ok[i] || area[i] != k) continue;
      r = r < 0 ? 0 : r;
      if (fl[i] == 1) r = 1;
    }
    return r;
  }
};

// .ncvcov(): coverage ratios on the scale of tables A.1 and A.2 (p. 30).
inline bool ncvcov(Ctx &c, Val &out, Ncrit &cr) {
  out = Val();
  if (!c.has("cov")) return true;
  Ptab t;
  CK(ncvtab(c, "cov", {"area", "sub", "wt", "ctl"}, t));
  std::vector<double> wt, ctl;
  CK(ncvcn(c, t, "wt", "cov$wt", wt, 0, false));
  CK(ncvcn(c, t, "ctl", "cov$ctl", ctl, -HUGE_VAL, true));
  std::vector<std::string> ss;
  std::vector<int> so;
  Frame f;
  f.add("area", ncvlv(t["area"], cr.area, cr.ok));
  f.add("sub", ncvlv(t["sub"], ss, so));
  std::vector<double> r(t.n), k(t.n);
  cr.fl.assign(t.n, 0);
  // the cut points as doubles, as R compares them: a literal such as 1.1
  // is evaluated in the 80 bits of x87 (FLT_EVAL_METHOD 2), above the
  // double 1.1, so a ratio of exactly 1.1 (2200 / 2000) was coded 1
  static const double c05 = 0.5, c075 = 0.75, c09 = 0.9, c11 = 1.1, c125 = 1.25, c15 = 1.5;
  for (std::size_t i = 0; i < t.n; ++i) {
    r[i] = wt[i] / ctl[i];
    const double x = r[i];
    k[i] = x < c09 ? (x < c05 ? -3 : x < c075 ? -2 : -1) : (x <= c11 ? 0 : x <= c125 ? 1 : x <= c15 ? 2 : 3);
    cr.fl[i] = k[i] != 0;
  }
  f.num("wt", wt);
  f.num("ctl", ctl);
  f.num("ratio", r);
  f.num("code", k);
  f.lgl("flag", cr.fl.data(), cr.fl.size());
  cr.on = true;
  out = f.o;
  return true;
}

// .ncvrsp(): response rates on the scale of tables A.3 and A.4 (p. 32)
// and the relative bias of section 2.3 (p. 7) within area and var.
inline bool ncvrsp(Ctx &c, const Nsop &o, Val &out, Ncrit &rr, Ncrit &rb) {
  out = Val();
  if (!c.has("rsp")) return true;
  Ptab t;
  CK(ncvtab(c, "rsp", {"area", "var", "lvl", "elig", "resp"}, t));
  std::vector<double> el, re;
  CK(ncvcn(c, t, "elig", "rsp$elig", el, -HUGE_VAL, true));
  CK(ncvcn(c, t, "resp", "rsp$resp", re, 0, false));
  for (std::size_t i = 0; i < t.n; ++i) {
    if (re[i] > el[i]) return ckstop(c, "`rsp$resp` must not exceed `rsp$elig`");
  }
  std::vector<std::string> vs, ls;
  std::vector<int> vo, lo;
  Frame f;
  f.add("area", ncvlv(t["area"], rr.area, rr.ok));
  f.add("var", ncvlv(t["var"], vs, vo));
  f.add("lvl", ncvlv(t["lvl"], ls, lo));
  // .ncvper(): the sums of rowsum(), plain doubles in the rows' order
  std::map<std::string, std::size_t> gi;
  std::vector<std::size_t> u(t.n);
  for (std::size_t i = 0; i < t.n; ++i) {
    const std::string key = (rr.ok[i] ? "s" + rr.area[i] : "n") + "\r" + (vo[i] ? "s" + vs[i] : "n");
    u[i] = gi.emplace(key, gi.size()).first->second;
  }
  std::vector<double> se(gi.size(), 0.0), sr(gi.size(), 0.0);
  for (std::size_t i = 0; i < t.n; ++i) {
    se[u[i]] += el[i];
    sr[u[i]] += re[i];
  }
  std::vector<double> rt(t.n), cd(t.n), pr(t.n), ps(t.n), b(t.n);
  rr.fl.assign(t.n, 0);
  rb.fl.assign(t.n, -1);
  for (std::size_t i = 0; i < t.n; ++i) {
    rt[i] = 100 * re[i] / el[i];
    cd[i] = rt[i] < 50 ? 1 : rt[i] < 60 ? 2 : rt[i] < 70 ? 3 : rt[i] < 80 ? 4 : 5;
    rr.fl[i] = rt[i] < o.rrmin;
    pr[i] = 100 * re[i] / sr[u[i]];
    ps[i] = 100 * el[i] / se[u[i]];
    b[i] = 100 * (pr[i] - ps[i]) / ps[i];
    if (o.hasrb && !std::isnan(b[i])) rb.fl[i] = std::fabs(b[i]) > o.rbmax;
  }
  f.num("elig", el);
  f.num("resp", re);
  f.num("rr", rt);
  f.num("code", cd);
  f.lgl("rrf", rr.fl.data(), rr.fl.size());
  f.num("pr", pr);
  f.num("ps", ps);
  f.num("rb", b);
  f.lgl("rbf", rb.fl.data(), rb.fl.size());
  rr.on = true;
  rb.on = o.hasrb;
  rb.area = rr.area;
  rb.ok = rr.ok;
  out = f.o;
  return true;
}

// .ncvmit(): the strategies of table 3 (p. 11) for the issues x (coverage,
// response rates, relative bias, small sample, high RSE, outliers), each
// at its best order among them, ties in the table's order.
inline std::string ncvmit(const int *x) {
  static const double t3[6][3] = {{NaN, 1, 2}, {NaN, 1, 2}, {NaN, 1, 2}, {1, 2, 3}, {1, 2, 3}, {1, 2, 3}};
  static const char *const nm[] = {"more years", "collapse", "exclude"};
  double b[3] = {HUGE_VAL, HUGE_VAL, HUGE_VAL};
  for (int j = 0; j < 3; ++j) {
    for (int i = 0; i < 6; ++i) {
      if (x[i] && !std::isnan(t3[i][j])) b[j] = std::fmin(b[j], t3[i][j]);
    }
  }
  int o[3] = {0, 1, 2};
  std::stable_sort(o, o + 3, [&b](int p, int q) { return b[p] < b[q]; });
  std::string s;
  for (int k : o) {
    if (std::isfinite(b[k])) s += (s.empty() ? "" : " > ") + std::string(nm[k]);
  }
  return s;
}

// One test (.ncvst2()): area ka in period ua against area kb in period
// ub, on the guide's stacked file (section 5.3, step 5, p. 26).
struct Ntst {
  std::vector<std::string> a, b, ga, gb;
  std::vector<double> v[9];
};
inline bool ncvst2(Ctx &c, const Ncvd &d, const Nunit &ua, const Nunit &ub, const std::string &ka,
                   const std::string &kb, const Nsop &o, Ntst &r) {
  auto in = [](const std::vector<double> &v, double e) { return std::find(v.begin(), v.end(), e) != v.end(); };
  std::vector<std::size_t> ia, ib, s, j;
  std::vector<double> ys = ua.yrs;
  ys.insert(ys.end(), ub.yrs.begin(), ub.yrs.end());
  std::sort(ys.begin(), ys.end());
  ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
  for (std::size_t q = 0; q < d.yr.size(); ++q) {
    if (in(ua.yrs, d.yr[q])) ia.push_back(q);
    if (in(ub.yrs, d.yr[q])) ib.push_back(q);
    if (in(ys, d.yr[q])) s.push_back(q);
  }
  Val sa;
  CK(ncvsts(c, d, s, ys, o, sa));
  std::vector<std::size_t> at(d.yr.size(), 0);
  for (std::size_t k = 0; k < s.size(); ++k) at[s[k]] = k;
  j = ia;
  j.insert(j.end(), ib.begin(), ib.end());
  Val st = varr();
  std::vector<std::string> lb;
  std::vector<double> y, w, den;
  for (std::size_t k = 0; k < j.size(); ++k) {
    const std::size_t q = j[k];
    const bool first = k < ia.size();
    st.a.push_back(sa.a[at[q]]);
    lb.push_back(first ? (d.g[q] == ka ? "a" : "-") : (d.g[q] == kb ? "b" : "-"));
    const double ny = static_cast<double>(first ? ua.yrs.size() : ub.yrs.size());
    w.push_back(d.w[q]);
    if (o.kind == 0) y.push_back(d.vw[q] / d.w[q]);
    if (o.kind == 1) y.push_back(d.vw[q] / d.w[q] / ny);
    if (o.kind == 2) {
      y.push_back(d.va[q] / d.w[q]);
      den.push_back(d.vw[q] / d.w[q]);
    }
  }
  r.a.push_back(ua.lab);
  r.b.push_back(ub.lab);
  r.ga.push_back(ka);
  r.gb.push_back(kb);
  if (o.kind == 2) {
    bool pa = false, pb = false, pm = false;
    for (std::size_t k = 0; k < j.size(); ++k) {
      if (den[k] == 0) continue;
      pa = pa || lb[k] == "a";
      pb = pb || lb[k] == "b";
      pm = pm || lb[k] == "-";
    }
    if (!pa || !pb) {
      for (auto &e : r.v) e.push_back(NaN);
      return true;
    }
    if (!pm) {
      for (std::string &e : lb) {
        if (e == "-") e = "b";
      }
    }
  }
  const Val ps = ncvps(d, j);
  Val x;
  static const char *const stat[] = {"mean", "total", "ratio"};
  CK(ncvsvy(c, y, o.kind == 2 ? &den : nullptr, w, st, ps, stat[o.kind], &lb, "b", false, x));
  const Val &e = vget(x, "est"), &k = vget(x, "cmp");
  const std::vector<std::string> dom = ncvdom(e), dk = ncvdom(k);
  const std::size_t i1 = sat<std::size_t>(std::find(dom.begin(), dom.end(), "a") - dom.begin()),
                    i2 = sat<std::size_t>(std::find(dom.begin(), dom.end(), "b") - dom.begin()),
                    kc = sat<std::size_t>(std::find(dk.begin(), dk.end(), "a") - dk.begin());
  const double m = o.kind == 0 ? 1000 : o.kind == 1 ? 1 : 100;
  double s3[3] = {ncvcell(e, "se", i1), ncvcell(e, "se", i2), ncvcell(k, "se", kc)};
  double tt = ncvcell(k, "stat", kc), pv = ncvcell(k, "p", kc);
  if (o.jkn) {
    // the jackknife of the stacked file: a replicate leaves a unit out of
    // both periods
    Nhs hs;
    CK(ncvhs(c, j.size(), st, ps, 0, hs, true));
    std::vector<double> num(j.size()), dn(j.size());
    std::vector<int> ina(j.size()), inb(j.size());
    for (std::size_t q = 0; q < j.size(); ++q) {
      const double ny = static_cast<double>(q < ia.size() ? ua.yrs.size() : ub.yrs.size());
      num[q] = o.kind == 0 ? d.vw[j[q]] : o.kind == 1 ? d.vw[j[q]] / ny : d.va[j[q]];
      dn[q] = o.kind == 0 ? w[q] : d.vw[j[q]];
      ina[q] = lb[q] == "a";
      inb[q] = lb[q] == "b";
    }
    const std::vector<double> ta = ncvrg(num, o.kind == 1 ? nullptr : &dn, ina, hs),
                              tb = ncvrg(num, o.kind == 1 ? nullptr : &dn, inb, hs);
    std::vector<double> td(ta.size());
    for (std::size_t q = 0; q < ta.size(); ++q) td[q] = ta[q] - tb[q];
    const double th[2] = {ncvcell(e, "est", i1), ncvcell(e, "est", i2)};
    s3[0] = std::sqrt(ncvrv(ta, th[0], hs, 0));
    s3[1] = std::sqrt(ncvrv(tb, th[1], hs, 0));
    s3[2] = std::sqrt(ncvrv(td, th[0] - th[1], hs, 0));
    tt = ncvcell(k, "diff", kc) / s3[2];
    pv = 2 * clab_pt(-std::fabs(tt), ncvcell(e, "df", 0), 1);
  }
  const double v[9] = {m * ncvcell(e, "est", i1), m * s3[0], m * ncvcell(e, "est", i2), m * s3[1],
                       m * ncvcell(k, "diff", kc), m * s3[2], tt, ncvcell(e, "df", 0), pv};
  for (int q = 0; q < 9; ++q) r.v[q].push_back(v[q]);
  return true;
}

// .ncvstt(): every pair of areas in each period (section 5.2), then every
// pair of periods within each area found in both (section 5.3); null when
// there is nothing to compare.
inline bool ncvstt(Ctx &c, const Ncvd &d, const std::vector<Nunit> &us, const Nsop &o, Val &out) {
  std::vector<std::vector<std::string>> al;
  std::vector<std::string> all;
  for (const Nunit &u : us) {
    std::vector<std::string> a;
    for (std::size_t q = 0; q < d.yr.size(); ++q) {
      if (std::find(u.yrs.begin(), u.yrs.end(), d.yr[q]) != u.yrs.end() && d.g[q] != "(missing)") {
        a.push_back(d.g[q]);
      }
    }
    std::sort(a.begin(), a.end());
    a.erase(std::unique(a.begin(), a.end()), a.end());
    all.insert(all.end(), a.begin(), a.end());
    al.push_back(a);
  }
  Ntst r;
  for (std::size_t q = 0; q < us.size(); ++q) {
    for (std::size_t i = 0; i < al[q].size(); ++i) {
      for (std::size_t k = i + 1; k < al[q].size(); ++k) CK(ncvst2(c, d, us[q], us[q], al[q][i], al[q][k], o, r));
    }
  }
  std::sort(all.begin(), all.end());
  all.erase(std::unique(all.begin(), all.end()), all.end());
  auto has = [](const std::vector<std::string> &v, const std::string &e) {
    return std::find(v.begin(), v.end(), e) != v.end();
  };
  for (const std::string &g : all) {
    for (std::size_t i = 0; i < us.size(); ++i) {
      for (std::size_t k = i + 1; k < us.size(); ++k) {
        if (has(al[i], g) && has(al[k], g)) CK(ncvst2(c, d, us[i], us[k], g, g, o, r));
      }
    }
  }
  out = Val();
  if (r.a.empty()) return true;
  static const char *const nm[] = {"ea", "sea", "eb", "seb", "diff", "se", "t", "df", "p"};
  Frame f;
  f.str("a", r.a);
  f.str("b", r.b);
  f.str("ga", r.ga);
  f.str("gb", r.gb);
  for (int q = 0; q < 9; ++q) f.num(nm[q], r.v[q]);
  out = f.o;
  return true;
}

bool ncvst(Ctx &c, Val &out) {
  if (!c.has("by")) return ckstop(c, "`by` must name the area column of `pop`");
  std::string by;
  CK(pnltxt(c, "by", nullptr, by));
  Nsop o;
  CK(ckarg(c, "est", {"rate", "total", "pc"}, o.kind));
  CK(ckarg(c, "ci", {"log", "wald"}, o.ci));
  Nv cm, nm, rm, bm;
  CK(cknumd(c, "cvmax", 50, cm, -HUGE_VAL, HUGE_VAL, true));
  CK(cknumd(c, "nmin", 10, nm, 0));
  CK(cknumd(c, "rrmin", 70, rm, 0, 100));
  o.hasrb = c.has("rbmax");
  if (o.hasrb) CK(cknumd(c, "rbmax", 0, bm, 0));
  o.hasyg = c.has("ygrp");
  if (o.hasyg) CK(ncvyg(c, o.yg));
  o.cvmax = cm[0];
  o.nmin = nm[0];
  o.rrmin = rm[0];
  if (o.hasrb) o.rbmax = bm[0];
  bool test = false;
  CK(flagj(c, "test", false, test));
  int var = 0;
  CK(ckarg(c, "var", {"tsl", "jkn"}, var));
  o.jkn = var == 1;
  std::string chr;
  Nv val;
  if (o.kind == 2) {
    if (!c.has("chr")) return ckstop(c, "`chr` is needed for est = \"pc\"");
    CK(pnltxt(c, "chr", nullptr, chr));
    if (c.has("val")) {
      CK(cknum(c, c["val"], "val", val, false));
    } else {
      val.v.assign(1, 1.0);
    }
  }
  Val cv, rs;
  Ncrit cc, cr, cb;
  CK(ncvcov(c, cv, cc));
  CK(ncvrsp(c, o, rs, cr, cb));
  Ncvd d;
  CK(ncvdat(c, d, o.kind == 2 ? &chr : nullptr, o.kind == 2 ? &val.v : nullptr));
  bool any = false;
  for (const std::string &g : d.g) any = any || g != "(missing)";
  if (!any) return ckstop(c, "`by` holds no area code in the interviews of `pop`");
  std::vector<Nunit> us;
  if (!c.has("pool")) {
    Nunit u;
    u.pool = true;
    for (double e : d.yr) {
      if (!std::isnan(e)) u.yrs.push_back(e);
    }
    std::sort(u.yrs.begin(), u.yrs.end());
    u.yrs.erase(std::unique(u.yrs.begin(), u.yrs.end()), u.yrs.end());
    u.lab = ncvlab(u.yrs);
    us.push_back(u);
  } else {
    CK(ncvset(c, d, us));
  }
  Nopt no;
  no.kind = o.kind == 2 ? 4 : o.kind;
  no.ci = o.ci;
  no.cvmax = o.cvmax;
  no.var = o.jkn ? 2 : 0;
  Nrows r;
  std::vector<double> ny, top;
  for (const Nunit &u : us) {
    std::vector<std::size_t> s;
    for (std::size_t q = 0; q < d.yr.size(); ++q) {
      if (std::find(u.yrs.begin(), u.yrs.end(), d.yr[q]) != u.yrs.end()) s.push_back(q);
    }
    CK(ncvtwo(c, s.size(), u.lab));
    CK(ncvnds(c, d, s));
    Val st;
    CK(ncvsts(c, d, s, u.yrs, o, st));
    Nrows x;
    CK(o.kind == 2 ? ncvpc1(c, d, s, st, u, no, x) : ncvrt1(c, d, s, st, u, no, x));
    const double n = static_cast<double>(u.yrs.size());
    for (std::size_t k = 0; k < x.g.size(); ++k) {
      if (x.g[k] == "(missing)") continue;
      double mx = 0;
      long double sm = 0;
      bool first = true;
      for (std::size_t q : s) {
        if (d.g[q] != x.g[k]) continue;
        mx = first ? d.vw[q] : std::fmax(mx, d.vw[q]);
        first = false;
        sm += d.vw[q];
      }
      const bool tt = o.kind == 1;
      r.head(u, x.g[k]);
      r.est.push_back(tt ? x.est[k] / n : x.est[k]);
      r.se.push_back(tt ? x.se[k] / n : x.se[k]);
      r.lo.push_back(tt ? x.lo[k] / n : x.lo[k]);
      r.hi.push_back(tt ? x.hi[k] / n : x.hi[k]);
      r.cv.push_back(x.cv[k]);
      if (o.kind == 2) r.rse.push_back(x.rse[k]);
      r.nv.push_back(x.nv[k]);
      if (o.kind != 2) r.n.push_back(x.n[k]);
      r.df.push_back(x.df[k]);
      ny.push_back(n);
      top.push_back(100 * mx / static_cast<double>(sm));
    }
  }
  // the criteria (.ncvjdg())
  const std::size_t nr = r.g.size();
  std::vector<int> fc(nr), fr(nr), fb(nr), sm(nr), hr(nr), ol(nr), fl(nr);
  std::vector<std::string> vrd(nr), mit(nr), asd(nr);
  for (std::size_t i = 0; i < nr; ++i) {
    fc[i] = cc.any(r.g[i]);
    fr[i] = cr.any(r.g[i]);
    fb[i] = cb.any(r.g[i]);
    // section 2.4, p. 7; section 2.5, p. 8; section 2.6, pp. 8-9
    sm[i] = r.nv[i] <= o.nmin;
    hr[i] = std::isnan(r.cv[i]) || r.cv[i] >= o.cvmax;
    ol[i] = std::isnan(top[i]) ? -1 : top[i] >= 20;
    fl[i] = sm[i] || hr[i] || ol[i] == 1;
    const bool cau = fc[i] == 1 || fr[i] == 1 || fb[i] == 1;
    const bool pause = !std::isnan(top[i]) && top[i] >= 50;
    vrd[i] = pause ? "pause" : fl[i] ? "flag" : cau ? "caution" : "none";
    const int x[6] = {fc[i] == 1, fr[i] == 1, fb[i] == 1, sm[i], hr[i], ol[i] == 1};
    mit[i] = ncvmit(x);
    std::string a;
    if (fc[i] >= 0) a += "2.1 ";
    if (fr[i] >= 0) a += "2.2 ";
    if (fb[i] >= 0) a += "2.3 ";
    a += "2.4 2.5";
    if (ol[i] >= 0) a += " 2.6";
    asd[i] = a;
  }
  static const char *const kn[] = {"rate", "total", "pc"};
  Frame f;
  f.str("pool", r.pl);
  f.str("group", r.g);
  f.num(kn[o.kind], r.est);
  f.num("se", r.se);
  f.num("lo", r.lo);
  f.num("hi", r.hi);
  f.num("cv", r.cv);
  if (o.kind == 2) f.num("rse", r.rse);
  f.num("nvic", r.nv);
  if (o.kind != 2) f.num("n", r.n);
  f.num("df", r.df);
  f.lgl("flag", fl.data(), nr);
  f.num("ny", ny);
  f.num("top", top);
  f.lgl("cov", fc.data(), nr);
  f.lgl("rr", fr.data(), nr);
  f.lgl("rb", fb.data(), nr);
  f.lgl("small", sm.data(), nr);
  f.lgl("hirse", hr.data(), nr);
  f.lgl("outl", ol.data(), nr);
  f.str("vrd", vrd);
  f.str("mit", mit);
  f.str("asd", asd);
  Val tt;
  if (test) CK(ncvstt(c, d, us, o, tt));
  out = vobj();
  put(out, "est", f.o);
  put(out, "cov", cv);
  put(out, "rsp", rs);
  put(out, "cmp", tt);
  return true;
}

// ncvgvf() (R/ncv.R): generalised variance functions.

// .ncvrep(): one value, or one per estimate.
inline bool ncvrep(Ctx &c, std::vector<double> &v, std::size_t k, const char *nm) {
  if (v.size() != 1 && v.size() != k) return ckstop(c, "`%s` must have one value per estimate, or one", nm);
  if (v.size() == 1) v = std::vector<double>(k, v[0]);
  return true;
}

// .ncvgp1(): one parameter as the years' values of each estimate.
inline bool ncvgp1(Ctx &c, const char *nm, double def, std::size_t k, std::vector<std::vector<double>> &out) {
  const Val &o = c[nm];
  bool list = false;
  for (std::size_t i = 0; o.t == Val::ARR && i < o.a.size(); ++i) list = list || o.a[i].t == Val::ARR;
  out.clear();
  if (list) {
    if (o.a.size() != 1 && o.a.size() != k) {
      return ckstop(c, "`%s` must have one vector of years per estimate, or one", nm);
    }
    for (std::size_t j = 0; j < k; ++j) {
      Nv d;
      CK(cknum(c, o.a[o.a.size() == 1 ? 0 : j], nm, d, false));
      out.push_back(d.v);
    }
    return true;
  }
  Nv d;
  if (o.t == Val::NUL) {
    d.v = {def};
  } else {
    CK(cknum(c, o, nm, d, false));
  }
  CK(ncvrep(c, d.v, k, nm));
  for (double e : d.v) out.push_back({e});
  return true;
}

// The bundled tables (dev/ncvgvf.R, cli/gvf.sh): the parameters by year
// and set, and the 2-year correlations by type of crime and pair.
struct Gvfp {
  double year;
  const char *set;
  double a, b, c;
};
struct Gvfr {
  const char *crime;
  double r[24];
};
#include "gvf.inc"

// ncvgvf(table = TRUE): the two tables.
inline Val ncvgtab() {
  Frame p, r;
  std::vector<double> y, a, b, cc;
  std::vector<std::string> st, cr;
  for (const Gvfp &e : gvfpar) {
    y.push_back(e.year);
    st.push_back(e.set);
    a.push_back(e.a);
    b.push_back(e.b);
    cc.push_back(e.c);
  }
  p.num("year", y);
  p.str("set", st);
  p.num("a", a);
  p.num("b", b);
  p.num("c", cc);
  for (const Gvfr &e : gvfrho) cr.push_back(e.crime);
  r.str("crime", cr);
  for (std::size_t j = 0; j < gvfnp; ++j) {
    std::vector<double> v;
    for (const Gvfr &e : gvfrho) v.push_back(e.r[j]);
    r.num(gvfpr[j], v);
  }
  Val o = vobj();
  put(o, "par", p.o);
  put(o, "rho", r.o);
  return o;
}

// .ncvgrh(): the correlation of the type crime (-1: none given) between
// the years y1 <= y2.
inline bool ncvgrh(Ctx &c, int crime, double y1, double y2, double &rho) {
  rho = 0;
  if (y1 == y2 || y2 - y1 >= 3) return true;
  const std::string pr = rfmt7(y1) + "-" + rfmt7(y2);
  std::size_t j = 0;
  while (j < gvfnp && pr != gvfpr[j]) ++j;
  if (j == gvfnp) {
    if (y2 - y1 == 2) return true;
    return ckstop(c, "no 2-year correlation is bundled for %s: it is in the year's NCVS codebook and must be given",
                  pr.c_str());
  }
  if (crime < 0) return ckstop(c, "`crime` is needed for the correlation of %s, or give it", pr.c_str());
  rho = gvfrho[crime].r[j];
  return true;
}

// .ncvglk(): the years of the k estimates, and from the tables the
// parameters not given (pv) and the correlations rhoy and rho not given.
inline bool ncvglk(Ctx &c, std::size_t k, bool test, std::vector<std::vector<double>> *pv, std::vector<double> &rhoy,
                   bool &hry, double &rho, bool &hr) {
  const Val &yo = c["year"];
  bool list = false;
  for (std::size_t i = 0; yo.t == Val::ARR && i < yo.a.size(); ++i) list = list || yo.a[i].t == Val::ARR;
  std::vector<std::vector<double>> yl;
  if (list) {
    for (const Val &e : yo.a) {
      std::vector<double> y;
      CK(ncvyrs(c, e, "year", y));
      yl.push_back(y);
    }
  } else {
    Nv d;
    CK(cknum(c, yo, "year", d, false, -HUGE_VAL, HUGE_VAL, false, true));
    for (double e : d.v) yl.push_back({e});
  }
  if (yl.empty() || (yl.size() != 1 && yl.size() != k)) {
    return ckstop(c, "`year` must have one year (or vector of years) per estimate, or one");
  }
  if (yl.size() == 1) yl = decltype(yl)(k, yl[0]);
  static const char *const pn[] = {"a", "b", "c"};
  bool any = false;
  for (int j = 0; j < 3; ++j) any = any || !c.has(pn[j]);
  if (any) {
    static const std::vector<std::string> sn = {"person", "pdom", "property", "propdom"};
    const Val &so = c["set"];
    std::vector<std::string> st;
    bool ok = so.t == Val::STR || (so.t == Val::ARR && !so.a.empty());
    for (std::size_t i = 0; ok && i < (so.t == Val::ARR ? so.a.size() : 1); ++i) {
      const Val &e = so.t == Val::ARR ? so.a[i] : so;
      ok = e.t == Val::STR && std::find(sn.begin(), sn.end(), e.s) != sn.end();
      if (ok) st.push_back(e.s);
    }
    if (!ok) return ckstop(c, "`set` must be one of \"person\", \"pdom\", \"property\", \"propdom\"");
    if (st.size() != 1 && st.size() != k) return ckstop(c, "`set` must have one value per estimate, or one");
    if (st.size() == 1) st = decltype(st)(k, st[0]);
    for (int j = 0; j < 3; ++j) {
      if (c.has(pn[j])) continue;
      pv[j].assign(k, std::vector<double>());
      for (std::size_t i = 0; i < k; ++i) {
        for (double y : yl[i]) {
          const Gvfp *hit = nullptr;
          for (const Gvfp &e : gvfpar) {
            if (e.year == y && st[i] == e.set) hit = &e;
          }
          if (hit == nullptr) {
            return ckstop(c,
                          "no GVF parameters are bundled for %s (1993 to 2014 are): they are in that year's NCVS "
                          "codebook (ICPSR, National Archive of Criminal Justice Data) and must be given as `a`, `b` "
                          "and `c`",
                          rfmt7(y).c_str());
          }
          pv[j][i].push_back(j == 0 ? hit->a : j == 1 ? hit->b : hit->c);
        }
      }
    }
  }
  int cr = -1;
  if (c.has("crime")) {
    const Val &co = c["crime"];
    const Val *e = co.t == Val::ARR && co.a.size() == 1 ? &co.a[0] : &co;
    for (std::size_t i = 0; e->t == Val::STR && i < sizeof(gvfrho) / sizeof(gvfrho[0]); ++i) {
      if (e->s == gvfrho[i].crime) cr = sat<int>(i);
    }
    if (cr < 0) return ckstop(c, "`crime` must be a row of ncvgvf(table = TRUE)$rho (\"violent\", \"burglary\")");
  }
  if (!c.has("rhoy")) {
    hry = true;
    rhoy.assign(k, 0.0);
    for (std::size_t i = 0; i < k; ++i) {
      const std::vector<double> &y = yl[i];
      if (y.size() >= 2) CK(ncvgrh(c, cr, y[y.size() - 2], y.back(), rhoy[i]));
    }
  }
  if (!c.has("rho") && test) {
    hr = true;
    rho = 0;
    if (yl[0].size() == 1 && yl[1].size() == 1) {
      CK(ncvgrh(c, cr, std::min(yl[0][0], yl[1][0]), std::max(yl[0][0], yl[1][0]), rho));
    }
  }
  return true;
}

bool ncvgvf(Ctx &c, Val &out) {
  bool tab = false;
  CK(flagj(c, "table", false, tab));
  if (tab) {
    out = ncvgtab();
    return true;
  }
  const bool yr = c.has("year");
  if (!yr && (!c.has("b") || !c.has("c"))) return ckstop(c, "`b` and `c` must be given");
  int kind = 0, ci = 0;
  CK(ckarg(c, "est", {"total", "pc", "rate"}, kind));
  CK(ckarg(c, "ci", {"log", "wald"}, ci));
  bool test = false;
  CK(flagj(c, "test", false, test));
  Nv xv;
  CK(cknum(c, c["x"], "x", xv, false, 0));
  const std::vector<double> &x = xv.v;
  const std::size_t k = x.size();
  Nv npv;
  CK(cknumd(c, "np", 1000, npv, -HUGE_VAL, HUGE_VAL, true));
  const double np = npv[0];
  std::vector<double> n;
  if (kind != 0) {
    if (!c.has("n")) return ckstop(c, "`n` is needed for est = \"%s\"", kind == 1 ? "pc" : "rate");
    Nv nv;
    CK(cknum(c, c["n"], "n", nv, false, -HUGE_VAL, HUGE_VAL, true));
    n = nv.v;
    CK(ncvrep(c, n, k, "n"));
    const double top = kind == 1 ? 100 : np;
    for (double e : x) {
      if (e > top) return ckstop(c, "`x` must be at most %s for est = \"%s\"", rfmt7(top).c_str(), kind == 1 ? "pc" : "rate");
    }
  }
  std::vector<std::vector<double>> lk[3];
  std::vector<double> lry;
  double lrho = 0;
  bool hry = false, hr = false;
  if (yr) CK(ncvglk(c, k, test && k == 2, lk, lry, hry, lrho, hr));
  Nv rv, rh, lvv;
  if (hry) {
    rv.v = lry;
  } else if (c.has("rhoy")) {
    CK(cknum(c, c["rhoy"], "rhoy", rv, false, -1, 1));
  } else {
    rv.v = {0};
  }
  CK(ncvrep(c, rv.v, k, "rhoy"));
  if (hr) {
    rh.v = {lrho};
  } else {
    CK(cknumd(c, "rho", 0, rh, -1, 1));
  }
  CK(cknumd(c, "level", 0.95, lvv));
  const double lv = lvv[0];
  if (!(lv > 0 && lv < 1)) return ckstop(c, "`level` must be strictly between 0 and 1");
  if (test && k != 2) return ckstop(c, "`test = TRUE` compares two estimates: `x` must have two");
  // .ncvgpar(): the parameters of each estimate, pooled over its years
  static const char *const pn[] = {"a", "b", "c"};
  std::vector<std::vector<double>> pv[3];
  for (int j = 0; j < 3; ++j) {
    if (yr && !c.has(pn[j])) {
      pv[j] = lk[j];
    } else {
      CK(ncvgp1(c, pn[j], 0, k, pv[j]));
    }
  }
  std::vector<double> par[3];
  for (std::size_t i = 0; i < k; ++i) {
    std::size_t ny = 1;
    for (int j = 0; j < 3; ++j) ny = std::max(ny, pv[j][i].size());
    for (int j = 0; j < 3; ++j) {
      if (pv[j][i].size() != 1 && pv[j][i].size() != ny) {
        return ckstop(c, "`a`, `b` and `c` must give an estimate one number of years");
      }
    }
    const double dn = static_cast<double>(ny), f = dn + rv.v[i] * (3 * dn - 4);
    const double dv[3] = {dn * dn, dn, std::pow(dn, 1.5)};
    for (int j = 0; j < 3; ++j) {
      if (ny == 1) {
        par[j].push_back(pv[j][i][0]);
        continue;
      }
      long double t = 0;
      for (std::size_t y = 0; y < ny; ++y) t += pv[j][i].size() == 1 ? pv[j][i][0] : pv[j][i][y];
      par[j].push_back(static_cast<double>(t) / dn * f / dv[j]);
    }
  }
  // .ncvgv(): the variances
  std::vector<double> v(k), se(k, NaN);
  for (std::size_t i = 0; i < k; ++i) {
    const double e = x[i];
    if (kind == 0) {
      v[i] = par[0][i] * (e * e) + par[1][i] * e + par[2][i] * e * std::sqrt(e);
    } else {
      const double t = kind == 1 ? 100 : np;
      v[i] = par[1][i] * e * (t - e) / n[i] + par[2][i] * e * (std::sqrt(t * e) - e) / std::sqrt(n[i]);
    }
    if (v[i] >= 0) se[i] = std::sqrt(v[i]);
  }
  Frame f;
  if (test) {
    // .ncvgt()
    double s = NaN;
    if (v[0] >= 0 && v[1] >= 0) {
      const double u = v[0] + v[1] - 2 * rh[0] * std::sqrt(v[0] * v[1]);
      if (u >= 0) s = std::sqrt(u);
    }
    const double dd = x[0] - x[1], z = std::fabs(dd) / s;
    const double r[8] = {x[0], se[0], x[1], se[1], dd, s, z, 2 * clab_pnorm(-z)};
    static const char *const rn[] = {"ea", "sea", "eb", "seb", "diff", "se", "z", "p"};
    for (int j = 0; j < 8; ++j) f.num(rn[j], r + j, 1);
    out = f.o;
    return true;
  }
  const double q = clab_qnorm(0.5 + lv / 2);
  std::vector<double> lo(k), hi(k), cv(k);
  for (std::size_t i = 0; i < k; ++i) {
    if (ci == 1) {
      lo[i] = x[i] - q * se[i];
      hi[i] = x[i] + q * se[i];
    } else if (kind == 1) {
      ncvlgt(x[i], se[i], q, lo[i], hi[i]);
    } else {
      ncvci(x[i], se[i], q, false, lo[i], hi[i]);
    }
    cv[i] = x[i] != 0 ? 100 * se[i] / x[i] : NA;
  }
  f.num("est", x);
  f.num("a", par[0]);
  f.num("b", par[1]);
  f.num("c", par[2]);
  f.num("se", se);
  f.num("lo", lo);
  f.num("hi", hi);
  f.num("cv", cv);
  out = f.o;
  return true;
}

// gbtrj() (R/pnl.R).

// The fit is src/gbt.h's.
using gbt::Gb;
using gbt::Gpar;
using gbt::Gobs;
using gbt::Gbfit;
using gbt::gbx;
using gbt::gbeta;
using gbt::gbl1p;
using gbt::gblphi;
using gbt::gbobs;
using gbt::gbz;
using gbt::gbs;
using gbt::gbe;
using gbt::gbsolve;
using gbt::gbw;
using gbt::gbq;
using gbt::gbhalf;
using gbt::gbnd;
using gbt::gbstep;
using gbt::gbm;
using gbt::gbstart;
using gbt::gbem;
using gbt::gbvec;
using gbt::gbunvec;
using gbt::gbgrad;
using gbt::gbvcov;

// .gbdat().
inline bool gbdat(Ctx &c, const Pp &a, int model, int dg, Gb &m) {
  m = Gb();
  m.model = model;
  std::vector<int> pp;
  for (std::size_t i = 0; i < a.y.size(); ++i) {
    if (std::isnan(a.y[i])) continue;
    m.y.push_back(a.y[i]);
    m.t.push_back(a.t[i]);
    pp.push_back(a.p[i]);
  }
  static const char *const mn[] = {"poisson", "zip", "logit", "cnorm"};
  if (m.y.empty()) return ckstop(c, "`y` has no observed value");
  for (double y : m.y) {
    if (model <= 1 && y != std::floor(y)) return ckstop(c, "`y` must be whole numbers for model \"%s\"", mn[model]);
    if (model == 2 && y != 0 && y != 1) return ckstop(c, "`y` must be 0 or 1 for model \"logit\"");
  }
  double ymin = m.y[0], ymax = m.y[0];
  for (double y : m.y) {
    ymin = std::fmin(ymin, y);
    ymax = std::fmax(ymax, y);
  }
  Nv lv, hv;
  m.lo = ymin;
  m.hi = ymax;
  if (c.has("lo")) {
    CK(cknum(c, c["lo"], "lo", lv));
    m.lo = lv[0];
  }
  if (c.has("hi")) {
    CK(cknum(c, c["hi"], "hi", hv));
    m.hi = hv[0];
  }
  if (model == 3) {
    bool bad = m.lo >= m.hi;
    for (double y : m.y) bad = bad || y < m.lo || y > m.hi;
    if (bad) return ckstop(c, "`lo` must be below `hi`, with every `y` between them");
  }
  m.tm = m.t;
  std::sort(m.tm.begin(), m.tm.end());
  m.tm.erase(std::unique(m.tm.begin(), m.tm.end()), m.tm.end());
  const int nt = sat<int>(m.tm.size());
  if (dg >= nt) return ckstop(c, "`deg` must be below the number of distinct times, %d", nt);
  m.ce = (m.tm.front() + m.tm.back()) / 2;
  m.sc = nt > 1 ? (m.tm.back() - m.tm.front()) / 2 : 1;
  std::vector<double> x;
  for (double t : m.t) x.push_back((t - m.ce) / m.sc);
  m.X = gbx(x, dg);
  m.q = dg + 1;
  std::map<int, int> at;
  for (int p : pp) {
    if (at.emplace(p, sat<int>(m.who.size())).second) m.who.push_back(p);
  }
  for (int p : pp) m.pi.push_back(at[p]);
  m.n = sat<int>(m.who.size());
  if (model <= 1) {
    std::vector<double> lg;
    for (double y : m.y) lg.push_back(std::lgamma(y + 1));
    m.cst = -plsum(lg);
  }
  return true;
}

// .gbout(): the result.
inline void gbout(const Gb &m, const Gbfit &f, const Pp &a, Val &out) {
  const Gpar &p = f.p;
  const std::size_t k = p.pi.size(), n = sat<std::size_t>(m.n);
  const double ll = f.ll + m.cst;
  std::vector<std::vector<double>> vc;
  const bool hv = gbvcov(m, p, vc);
  const std::vector<double> v = gbvec(m, p);
  const std::size_t np = v.size();
  std::vector<double> se(np, NA);
  // a variance that is not positive gives no standard error
  for (std::size_t i = 0; hv && i < np; ++i) {
    if (std::isfinite(vc[i][i]) && vc[i][i] > 0) se[i] = std::sqrt(vc[i][i]);
  }
  // .gbsese() and the classification (src/gbt.h)
  const gbt::Gsum gs = gbt::gbsum(f.tau, p.pi, hv ? &vc : nullptr, np);
  const std::vector<int> &g = gs.g;
  const std::vector<double> &cnt = gs.cnt, &pp = gs.pp, &occ = gs.occ, &sse = gs.sse;
  const double ent = gs.ent;
  std::vector<double> gi(k);
  for (std::size_t j = 0; j < k; ++j) gi[j] = static_cast<double>(j + 1);
  Frame gr;
  gr.num("group", gi);
  gr.num("share", p.pi);
  gr.num("se", sse);
  gr.num("n", cnt);
  gr.num("avepp", pp);
  gr.num("occ", occ);
  // .gbcoef()
  const std::size_t q = sat<std::size_t>(m.q), nt = q + (m.model == 1 ? 1 : 0);
  std::vector<double> cg, ce, cs, cz, cp;
  std::vector<std::string> ct;
  for (std::size_t i = 0; i < k * nt + (m.model == 3 ? 1 : 0); ++i) {
    const bool sig = i == k * nt;
    cg.push_back(sig ? NA : static_cast<double>(i / nt + 1));
    const std::size_t r = i % nt;
    ct.push_back(sig ? "logsigma" : (r < q ? "b" + std::to_string(r) : "gamma"));
    const double z = v[i] / se[i];
    ce.push_back(v[i]);
    cs.push_back(se[i]);
    cz.push_back(z);
    cp.push_back(2 * clab_pnorm(-std::fabs(z)));
  }
  Frame co;
  co.num("group", cg);
  co.str("term", ct);
  co.num("est", ce);
  co.num("se", cs);
  co.num("z", cz);
  co.num("p", cp);
  // the posterior probabilities
  Frame po;
  std::vector<Val> ids;
  for (int w : m.who) ids.push_back(a.idv[sat<std::size_t>(w)]);
  po.add("id", pnlout(ids, a.idty));
  for (std::size_t j = 0; j < k; ++j) po.num(("p" + std::to_string(j + 1)).c_str(), f.tau[j]);
  po.ints("group", g.data(), n);
  // .gbfit() (src/gbt.h)
  std::vector<double> ft, fg, fv, fo;
  gbt::gbfitc(m, p.b, p.g, g, ft, fg, fv, fo);
  Frame fi;
  fi.num("time", ft);
  fi.num("group", fg);
  fi.num("fit", fv);
  fi.num("obs", fo);
  const double dn = static_cast<double>(n), dp = static_cast<double>(np);
  const double sv[10] = {ll, dp, dn, static_cast<double>(m.y.size()), -2 * ll + dp * std::log(dn),
                         -2 * ll + 2 * dp, ent, static_cast<double>(f.iter), static_cast<double>(f.conv),
                         static_cast<double>(f.start)};
  static const char *const sn[] = {"loglik", "npar", "n", "nobs", "bic", "aic", "entropy", "iter", "conv", "start"};
  static const char *const mn[] = {"poisson", "zip", "logit", "cnorm"};
  out = vobj();
  put(out, "groups", gr.o);
  put(out, "coef", co.o);
  put(out, "post", po.o);
  put(out, "fit", fi.o);
  put(out, "stat", nvec(10, sn, sv));
  put(out, "model", vstr(mn[m.model]));
  put(out, "center", vnum(m.ce));
  put(out, "scale", vnum(m.sc));
}

bool gbtrj(Ctx &c, Val &out) {
  int model = 0;
  CK(ckarg(c, "model", {"poisson", "zip", "logit", "cnorm"}, model));
  Pp a;
  CK(crcin(c, a));
  Nv kv, dv, sv, mv, tv;
  CK(cknumd(c, "k", 2, kv, 1, 10, false, true));
  CK(cknumd(c, "deg", 2, dv, 0, 5, false, true));
  CK(cknumd(c, "starts", 1, sv, 1, 5, false, true));
  CK(cknumd(c, "maxit", 500, mv, 1, HUGE_VAL, false, true));
  CK(cknumd(c, "tol", 1e-10, tv, -HUGE_VAL, HUGE_VAL, true));
  Gb m;
  CK(gbdat(c, a, model, sat<int>(dv[0]), m));
  if (kv[0] > m.n) return ckstop(c, "`k` must be at most the number of persons (%d)", sat<int>(m.n));
  Gbfit best;
  bool have = false;
  for (int s = 1; s <= sat<int>(sv[0]); ++s) {
    Gbfit f = gbem(m, sat<int>(kv[0]), s, sat<int>(std::fmin(mv[0], 2147483647.0)), tv[0]);
    if (!have || f.ll > best.ll) {
      best = std::move(f);
      have = true;
    }
  }
  if (best.stall && best.conv == 0) {
    c.warn.push_back(std::string(c.fn) +
                     ": no step raised the log-likelihood although its gradient is not zero; the fit is not a "
                     "maximum (`conv` is 0).");
  } else if (best.conv == 0) {
    c.warn.push_back(std::string(c.fn) + ": the fit did not converge in " + rfmt7(mv[0]) +
                     " iterations (`maxit`); it is not a maximum (`conv` is 0) and its standard errors are not "
                     "those of one.");
  }
  gbout(m, best, a, out);
  nana(out);
  return true;
}

}  // namespace vr
