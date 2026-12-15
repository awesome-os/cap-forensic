// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Police operations and traffic (R/erlq.R and the files named at each
// entry): queues of call-taking and dispatch, staffing, shift arithmetic,
// demand profiles and forecasts, and the exposure and safety measures of
// road sections. Each entry mirrors the R function of its name: the same
// checks in the same order with the same words, and the same formulas in
// the same order of operations.

namespace op {

// ------------------------------------------------------------- shared

// A numeric vector argument (cknum with scalar = false) and, for an
// object, its names.
inline bool numv(Ctx &c, const char *nm, Nv &d, double mn = -HUGE_VAL, bool pos = false, bool whole = false) {
  return cknum(c, c[nm], nm, d, false, mn, HUGE_VAL, pos, whole);
}

inline std::vector<std::string> keys(const Val &o) {
  if (o.t == Val::OBJ) return o.k;
  return {};
}

inline std::vector<std::string> seqlab(std::size_t n) {
  std::vector<std::string> s;
  for (std::size_t i = 0; i < n; ++i) s.push_back(std::to_string(i + 1));
  return s;
}

// A column of a data frame: numbers.
inline Val col(const std::vector<double> &x) { return vnums(x); }

// ------------------------------------------------------- presets (opspre)

// inst/presets/ops.tsv, as shipped: keep the two the same (the reference
// rows of opspre() compare them).
const char *const opsship = R"OPS(preset	generic	arg	value	note	source
ww8	srfac	len	8	five 8-hour shifts weekly	Wilson and Weiss (2014), table 3.5 (notional data for illustration)
ww8	srfac	off	1222.5	hours off per officer a year, regular days off included	Wilson and Weiss (2014), table 3.5 (notional data for illustration)
ww10	srfac	len	10	four 10-hour shifts weekly	Wilson and Weiss (2014), table 3.6 (notional data for illustration)
ww10	srfac	off	1950.5	hours off per officer a year, regular days off included	Wilson and Weiss (2014), table 3.6 (notional data for illustration)
ww12	srfac	len	12	12-hour shifts, 7 days off in each 14	Wilson and Weiss (2014), table 3.7 (notional data for illustration)
ww12	srfac	off	2704	hours off per officer a year, regular days off included	Wilson and Weiss (2014), table 3.7 (notional data for illustration)
pam93	srfac	len	8	shift length	Stenzel (1993), Police Allocation Manual M3.0, worksheet 8.2 (example)
pam93	srfac	aww	40	paid hours of the average week	Stenzel (1993), Police Allocation Manual M3.0, worksheet 8.2 (example)
pam93	srfac	off	413.9	275.2 benefit hours plus 138.7 hours of temporary assignments	Stenzel (1993), Police Allocation Manual M3.0, worksheet 8.2 (example)
iacp	ptstaf	share	0.33333333333333331	one third of time on calls for service	Wilson and Weiss (2014), p. 35, on the IACP workload model
delaware	ptstaf	share	0.25	25% of time on calls for service	Wilson and Weiss (2014), p. 38 (Delaware, Ohio)
delaware	ptstaf	srf	1.8	the relief factor of Delaware, Ohio	Wilson and Weiss (2014), p. 38 (Delaware, Ohio)
icma60	ptstaf	share	0.59999999999999998	saturation index of 60%, the Rule of 60, part 2	McCabe, ICMA Center for Public Safety Management white paper
icma60	ptstaf	srf	1.3333333333333333	25% of assigned officers unavailable on a typical shift (12.5 / 0.75)	McCabe, ICMA Center for Public Safety Management white paper
nena15	erlstf	by	sl	share answered within t	NENA-STA-020.2-2026 (adopting NFPA 1225): 90% of 9-1-1 calls answered within 15 seconds
nena15	erlstf	tgt	0.90000000000000002	90%	NENA-STA-020.2-2026 (adopting NFPA 1225): 90% of 9-1-1 calls answered within 15 seconds
nena15	erlstf	t	0.0041666666666666666	15 seconds in hours: give lam and mu per hour	NENA-STA-020.2-2026 (adopting NFPA 1225): 90% of 9-1-1 calls answered within 15 seconds
nena20	erlstf	by	sl	share answered within t	NENA-STA-020.2-2026 (adopting NFPA 1225): 95% of 9-1-1 calls answered within 20 seconds
nena20	erlstf	tgt	0.94999999999999996	95%	NENA-STA-020.2-2026 (adopting NFPA 1225): 95% of 9-1-1 calls answered within 20 seconds
nena20	erlstf	t	0.0055555555555555558	20 seconds in hours: give lam and mu per hour	NENA-STA-020.2-2026 (adopting NFPA 1225): 95% of 9-1-1 calls answered within 20 seconds
amd5x8	rotcov	runs	5,2	five consecutive 8-hour shifts followed by two days off	Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. iv
amd5x8	rotcov	len	8	8-hour shifts	Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. iv
jax10	rotcov	runs	5,4,5,4,6,4	5 on, 4 off; 5 on, 4 off; 6 on, 4 off (Jacksonville, Florida, as reported)	Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 2
jax10	rotcov	len	10	10-hour shifts	Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 2
pd7x8	rotcov	runs	7,2,7,2,7,3	7 consecutive 8-hour days, 2 off after two cycles, 3 off after the third (Pierce and Dunham 1992, as reported)	Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 29
pd7x8	rotcov	len	8	8-hour shifts	Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 29
pd4x12	rotcov	runs	4,4	4 consecutive 12-hour days on, then 4 off (Pierce and Dunham 1992, as reported)	Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 29
pd4x12	rotcov	len	12	12-hour shifts	Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 29
)OPS";

struct Orow {
  std::string preset, generic, arg, value, note, source, from;
};

inline const std::vector<std::pair<std::string, std::vector<std::pair<std::string, bool>>>> &opsargs() {
  static const std::vector<std::pair<std::string, std::vector<std::pair<std::string, bool>>>> a = {
      {"srfac", {{"len", false}, {"off", false}, {"aww", false}, {"days", false}, {"cover", false}, {"posts", false},
                 {"wage", false}, {"otx", false}, {"short", false}}},
      {"ptstaf", {{"tpc", false}, {"bkup", false}, {"plen", false}, {"days", false}, {"share", false}, {"srf", false}}},
      {"erlstf", {{"mu", false}, {"tgt", false}, {"t", false}, {"by", true}, {"pat", false}, {"cmax", false}}},
      {"rotcov", {{"pat", false}, {"runs", false}, {"len", false}, {"start", false}, {"off", false}, {"size", false},
                  {"need", false}}}};
  return a;
}

inline std::vector<std::string> splitc(const std::string &s, char d) {
  std::vector<std::string> r;
  std::string t;
  for (char ch : s) {
    if (ch == d) {
      r.push_back(t);
      t.clear();
    } else {
      t += ch;
    }
  }
  r.push_back(t);
  return r;
}

// as.numeric() of comma-separated text; false at a field that is not a number.
inline bool numsplit(const std::string &v, std::vector<double> &x) {
  x.clear();
  for (std::string t : splitc(v, ',')) {
    while (!t.empty() && std::isspace(static_cast<unsigned char>(t.front()))) t.erase(t.begin());
    while (!t.empty() && std::isspace(static_cast<unsigned char>(t.back()))) t.pop_back();
    if (t.empty()) return false;
    char *e = nullptr;
    const double d = std::strtod(t.c_str(), &e);
    if (*e != 0 || std::isnan(d)) return false;
    x.push_back(d);
  }
  return !x.empty();
}

// .opsrow()
inline bool opsrow(Ctx &c, const std::vector<std::string> &v, const std::string &where, const char *who, Orow &r) {
  const auto &ag = opsargs();
  const std::vector<std::pair<std::string, bool>> *a = nullptr;
  for (const auto &g : ag) {
    if (g.first == v[1]) a = &g.second;
  }
  if (a == nullptr) return ckstop(c, "%s: `generic` must be one of srfac, ptstaf, erlstf, rotcov", where.c_str());
  int k = -1;
  for (std::size_t i = 0; i < a->size(); ++i) {
    if ((*a)[i].first == v[2]) k = static_cast<int>(i);
  }
  if (k < 0) return ckstop(c, "%s: %s takes no argument `%s` from a preset", where.c_str(), v[1].c_str(), v[2].c_str());
  if (!(*a)[static_cast<std::size_t>(k)].second) {
    std::vector<double> x;
    if (!numsplit(v[3], x)) return ckstop(c, "%s: the value of `%s` must be numbers", where.c_str(), v[2].c_str());
    if (v[2] == "runs") {
      bool bad = x.size() % 2 != 0;
      for (double d : x) bad = bad || d <= 0 || d != std::nearbyint(d);
      if (bad) {
        return ckstop(c, "%s: `runs` must be an even number of whole positive numbers (on and off runs that close the cycle)",
                      where.c_str());
      }
    }
  }
  r = {v[0], v[1], v[2], v[3], v[4], v[5], who};
  return true;
}

// .opsread() of text (a file's or the shipped table).
inline bool opsread(Ctx &c, const std::string &txt, const std::string &f, const char *who, std::vector<Orow> &out) {
  std::vector<std::string> ln = splitc(txt, '\n');
  std::vector<std::string> keep;
  std::vector<int> no;
  for (std::size_t i = 0; i < ln.size(); ++i) {
    std::string l = ln[i];
    if (!l.empty() && l.back() == '\r') l.pop_back();
    if (l.empty() || l[0] == '#') continue;
    keep.push_back(l);
    no.push_back(static_cast<int>(i + 1));
  }
  if (keep.empty() || keep[0] != "preset\tgeneric\targ\tvalue\tnote\tsource") {
    return ckstop(c, "%s: the first line must be the header preset generic arg value note source", f.c_str());
  }
  out.clear();
  for (std::size_t i = 1; i < keep.size(); ++i) {
    std::vector<std::string> v = splitc(keep[i], '\t');
    const std::string where = f + ", line " + std::to_string(no[i]);
    if (v.size() > 6 || v[0].empty()) return ckstop(c, "%s: a row must have a preset name and at most 6 fields", where.c_str());
    v.resize(6);
    Orow r;
    CK(opsrow(c, v, where, who, r));
    out.push_back(r);
  }
  for (std::size_t i = 0; i < out.size(); ++i) {
    for (std::size_t j = 0; j < i; ++j) {
      if (out[i].preset == out[j].preset && out[i].arg == out[j].arg) {
        return ckstop(c, "%s: preset %s sets `%s` twice", f.c_str(), out[i].preset.c_str(), out[i].arg.c_str());
      }
    }
  }
  return true;
}

// .opstab(): shipped rows, then the user's file (argument pfile, else
// CRIMLAB_OPSFILE) replacing presets of the same name.
inline bool opstab(Ctx &c, std::vector<Orow> &d) {
  CK(opsread(c, opsship, "ops.tsv", "shipped", d));
  std::string uf;
  if (c.has("pfile")) {
    const Val &o = c["pfile"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (e->t != Val::STR) return ckstop(c, "the settings file %s does not exist", jdep(o).c_str());
    uf = e->s;
  } else {
    const char *ev = std::getenv("CRIMLAB_OPSFILE");
    if (ev != nullptr && *ev) uf = ev;
  }
  if (uf.empty()) return true;
  std::ifstream in(uf, std::ios::binary);
  if (!in) return ckstop(c, "the settings file %s does not exist", uf.c_str());
  std::string txt((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  std::vector<Orow> du;
  CK(opsread(c, txt, uf, "user", du));
  std::vector<Orow> r;
  for (const Orow &x : d) {
    bool rep = false;
    for (const Orow &y : du) rep = rep || y.preset == x.preset;
    if (!rep) r.push_back(x);
  }
  for (const Orow &y : du) r.push_back(y);
  d = r;
  return true;
}

// A number or numbers (or a word) of a preset value as a JSON value.
inline Val opsval(const Orow &r) {
  std::vector<double> x;
  if (!numsplit(r.value, x)) return vstr(r.value);
  return unbox(vnums(x));
}

// Rows of a preset given as an object of values (inline, or in presets).
inline bool opsobj(Ctx &c, const std::string &name, const char *fn, const Val &o, const char *who, std::vector<Orow> &d) {
  if (o.t != Val::OBJ || o.k.empty()) return ckstop(c, "preset %s must be a named list of values", name.c_str());
  d.clear();
  for (std::size_t i = 0; i < o.k.size(); ++i) {
    const Val &e = o.a[i];
    std::string v;
    Dv dv;
    if (e.t == Val::STR) {
      v = e.s;
    } else if (readd(e, dv) == NUM && !dv.v.empty()) {
      for (std::size_t j = 0; j < dv.v.size(); ++j) {
        if (std::isnan(dv.v[j])) return ckstop(c, "preset %s: `%s` must be numbers or a word", name.c_str(), o.k[i].c_str());
        v += (j ? "," : "") + rfmt(dv.v[j]);
      }
    } else {
      return ckstop(c, "preset %s: `%s` must be numbers or a word", name.c_str(), o.k[i].c_str());
    }
    Orow r;
    CK(opsrow(c, {name, fn, o.k[i], v, "", ""}, "preset " + name, who, r));
    d.push_back(r);
  }
  return true;
}

// .opsset(): the input with the preset's values for the arguments the call
// does not give; c.in then points at it.
inline bool opsset(Ctx &c, const char *fn, Val &merged) {
  if (!c.has("pre")) return true;
  const Val &po = c["pre"];
  std::vector<Orow> d;
  std::string nm;
  if (po.t == Val::OBJ) {
    nm = "(inline)";
    CK(opsobj(c, nm, fn, po, "inline", d));
  } else {
    const Val *e = po.t == Val::ARR && po.a.size() == 1 ? &po.a[0] : &po;
    if (e->t != Val::STR) return ckstop(c, "`pre` must be the name of a preset or a named list");
    nm = e->s;
    const Val &ps = c["presets"];
    if (ps.t != Val::NUL && ps.t != Val::OBJ) return ckstop(c, "`presets` must be a named list of named lists");
    bool inps = false;
    for (std::size_t i = 0; ps.t == Val::OBJ && i < ps.k.size(); ++i) {
      if (ps.k[i] == nm) {
        CK(opsobj(c, nm, fn, ps.a[i], "call", d));
        inps = true;
      }
    }
    if (!inps) CK(opstab(c, d));
  }
  merged = *c.in;
  bool any = false;
  for (const Orow &r : d) {
    if (r.preset != nm || r.generic != fn) continue;
    any = true;
    if (!c.has(r.arg.c_str())) put(merged, r.arg.c_str(), opsval(r));
  }
  if (!any) return ckstop(c, "there is no preset %s for %s (opspre() lists them)", nm.c_str(), fn);
  c.in = &merged;
  return true;
}

bool opspre(Ctx &c, Val &out) {
  std::string g;
  if (c.has("generic")) {
    const Val &o = c["generic"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    bool ok = e->t == Val::STR;
    if (ok) {
      ok = false;
      for (const auto &x : opsargs()) ok = ok || x.first == e->s;
    }
    if (!ok) return ckstop(c, "`generic` must be one of \"srfac\", \"ptstaf\", \"erlstf\", \"rotcov\"");
    g = e->s;
  }
  std::vector<Orow> d;
  CK(opstab(c, d));
  std::vector<std::string> cols[7];
  for (const Orow &r : d) {
    if (!g.empty() && r.generic != g) continue;
    const std::string *f[] = {&r.preset, &r.generic, &r.arg, &r.value, &r.note, &r.source, &r.from};
    for (int j = 0; j < 7; ++j) cols[j].push_back(*f[j]);
  }
  const char *nm[] = {"preset", "generic", "arg", "value", "note", "source", "from"};
  for (int j = 0; j < 7; ++j) put(out, nm[j], vstrs(cols[j]));
  return true;
}

// ---------------------------------------------------------------- erlq

struct Erl {
  std::vector<double> lam, mu, c, pat, pat0;
  std::vector<std::string> per;
  double t = 0;
  bool haspat = false, hasc = false;
};

// .erlin(): the arguments checked and recycled.
inline bool erlin(Ctx &c, Erl &e, bool needc) {
  Nv lam, mu, cc, t, pat;
  std::vector<std::string> nm = keys(c["lam"]);
  CK(numv(c, "lam", lam, 0));
  if (c.has("mu")) {
    CK(numv(c, "mu", mu, -HUGE_VAL, true));
  } else {
    mu.v.assign(1, 1.0);
  }
  if (needc) {
    CK(cknum(c, c["c"], "c", cc, false, 1, HUGE_VAL, false, true));
    e.hasc = true;
  }
  CK(cknumd(c, "t", 0, t, 0));
  e.haspat = c.has("pat");
  if (e.haspat) CK(numv(c, "pat", pat, -HUGE_VAL, true));
  std::vector<std::vector<double> *> v = {&lam.v, &mu.v};
  if (e.hasc) v.push_back(&cc.v);
  if (e.haspat) v.push_back(&pat.v);
  std::size_t n = 0;
  for (auto *p : v) n = std::max(n, p->size());
  std::string ls;
  bool bad = false;
  for (auto *p : v) {
    ls += (ls.empty() ? "" : ", ") + std::to_string(p->size());
    bad = bad || n % p->size() != 0;
  }
  if (bad) return ckstop(c, "`lam`, `mu`, `c` and `pat` must have lengths that recycle to a common length (%s)", ls.c_str());
  auto rep = [n](const std::vector<double> &x) {
    std::vector<double> r(n);
    for (std::size_t i = 0; i < n; ++i) r[i] = x[i % x.size()];
    return r;
  };
  e.lam = rep(lam.v);
  e.mu = rep(mu.v);
  if (e.hasc) e.c = rep(cc.v);
  if (e.haspat) {
    e.pat = rep(pat.v);
    e.pat0 = pat.v;
  }
  e.per = nm.size() == n && !nm.empty() ? nm : seqlab(n);
  e.t = t[0];
  return true;
}

// .erlpi(), .erlsla() and .erl1(), shared with R (src/erk.h).
using erk::erlpi;
using erk::erlsla;
using erk::erl1;

inline Val erltab(const Erl &e, const std::vector<std::array<double, 7>> &r) {
  const std::size_t n = e.lam.size();
  std::vector<double> ld(n), occ(n);
  for (std::size_t i = 0; i < n; ++i) {
    ld[i] = e.lam[i] / e.mu[i];
    occ[i] = ld[i] / e.c[i];
  }
  Val tab;
  put(tab, "per", vstrs(e.per));
  put(tab, "lam", col(e.lam));
  put(tab, "mu", col(e.mu));
  put(tab, "c", col(e.c));
  put(tab, "load", col(ld));
  put(tab, "occ", col(occ));
  const char *nm[] = {"pb", "pw", "wq", "lq", "sl", "pab"};
  for (int j = 0; j < 6; ++j) {
    std::vector<double> x(n);
    for (std::size_t i = 0; i < n; ++i) x[i] = r[i][static_cast<std::size_t>(j)];
    put(tab, nm[j], col(x));
  }
  return tab;
}

bool erlq(Ctx &c, Val &out) {
  Erl e;
  CK(erlin(c, e, true));
  const std::size_t n = e.lam.size();
  std::vector<std::array<double, 7>> r(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double th = e.haspat ? 1 / e.pat[i] : 0;
    if (th == 0 && e.lam[i] / e.mu[i] >= e.c[i]) {
      return ckstop(c,
                    "in period %d the load `lam / mu` = %s is not below `c` = %s: the queue grows without bound (give "
                    "`pat` for callers who hang up)",
                    static_cast<int>(i + 1), rfmt(e.lam[i] / e.mu[i]).c_str(), rfmt(e.c[i]).c_str());
    }
    r[i] = erl1(e.lam[i], e.mu[i], e.c[i], e.t, th);
  }
  put(out, "tab", erltab(e, r));
  put(out, "t", vnum(e.t));
  put(out, "pat", e.haspat ? unbox(vnums(e.pat0)) : Val());
  put(out, "model", vstr(e.haspat ? "A" : "C"));
  return true;
}


// -------------------------------------------------------------- erlstf

// .erlhw(): the Halfin-Whitt beta of a probability of waiting.
inline double erlhw(double a) {
  double lo = 0, hi = 40;
  while (hi - lo > 1e-12) {
    const double m = (lo + hi) / 2;
    const double phi = std::exp(-m * m / 2) / std::sqrt(2 * 3.14159265358979323846);  // pi (MSVC has no M_PI)
    const double f = 1 / (1 + m * clab_pnorm(m) / phi);
    if (f > a) {
      lo = m;
    } else {
      hi = m;
    }
  }
  return (lo + hi) / 2;
}

// .erllag(): the effective rates of lagged SIPP for one cycle.
inline bool erllag(Ctx &c, Erl &e, int lg) {
  for (double m : e.mu) {
    if (m != e.mu[0]) return ckstop(c, "`lag` needs one service rate `mu` for all periods");
  }
  Nv pl;
  CK(cknumd(c, "plen", 1, pl, -HUGE_VAL, HUGE_VAL, true));
  const double L = pl[0], mu = e.mu[0];
  const std::vector<double> l = e.lam;
  const std::size_t n = l.size();
  std::vector<double> out(n);
  if (lg != 4) {
    std::vector<double> cum(n + 1, 0.0);
    double acc = 0;
    for (std::size_t i = 0; i < n; ++i) {
      acc += l[i] * L;
      cum[i + 1] = acc;
    }
    const double tl = static_cast<double>(n) * L;
    auto f = [&](double x) {
      const double k = std::floor(x / tl);
      const double r = x - k * tl;
      const double j = std::min(std::floor(r / L), static_cast<double>(n - 1));
      const std::size_t ji = static_cast<std::size_t>(j);
      return k * cum[n] + cum[ji] + (r - j * L) * l[ji];
    };
    for (std::size_t i = 0; i < n; ++i) {
      // The pattern repeats every tl, and 1 / mu can be so large that
      // (i * L - 1 / mu) + L == (i * L - 1 / mu) in double. Wrap the start
      // into one cycle first; the interval difference is unchanged.
      double s0 = std::fmod(static_cast<double>(i) * L - 1 / mu, tl);
      if (s0 < 0) s0 += tl;
      const double avg = (f(s0 + L) - f(s0)) / L;
      if (lg == 1) {
        out[i] = avg;
        continue;
      }
      // the rates of the periods the lagged interval covers, in order
      std::vector<double> v;
      const long dn = static_cast<long>(n);
      for (long j = static_cast<long>(std::floor(s0 / L)); j <= static_cast<long>(std::ceil((s0 + L) / L)) - 1; ++j) {
        v.push_back(l[static_cast<std::size_t>(((j % dn) + dn) % dn)]);
      }
      bool up = v.size() > 1;
      for (std::size_t k = 1; k < v.size(); ++k) up = up && v[k] > v[k - 1];
      // With a very small mu, 1 / mu can exceed the period grid's precision:
      // s0 + L == s0 and no period is collected. The interval average is then
      // the only defined rate; dereferencing max_element() on an empty v is UB.
      out[i] = ((lg == 3 && up) || v.empty())
                   ? avg
                   : *std::max_element(v.begin(), v.end());
    }
  } else {
    const double ex = std::exp(-mu * L);
    double m = 0;
    for (std::size_t i = 0; i < n; ++i) m = l[i] / mu + (m - l[i] / mu) * ex;
    m = m / (1 - std::exp(-mu * static_cast<double>(n) * L));
    for (std::size_t i = 0; i < n; ++i) {
      out[i] = mu * (l[i] / mu + (m - l[i] / mu) * (1 - ex) / (mu * L));
      m = l[i] / mu + (m - l[i] / mu) * ex;
    }
  }
  e.lam = out;
  return true;
}

// .erlrk(): the transient M_t/M/c_t queue of erlstf(tv), erlcmp() and
// erltr(), shared with R (src/erk.h).
using erk::Rk;
using erk::erlrk;

// .erltv(): P(delay) over one cycle of the M_t/M/c_t queue in its periodic
// regime (erlrk() from an empty system until the day repeats).
struct Tv {
  std::vector<double> t, pd, pmax, pavg;
};
inline bool erltv(Ctx &c, const std::vector<double> &lam, const std::vector<double> &mus, const std::vector<double> &cs,
                  Tv &out) {
  for (double m : mus) {
    if (m != mus[0]) return ckstop(c, "`tv` needs one service rate `mu` for all periods");
  }
  Nv pl, ns;
  CK(cknumd(c, "plen", 1, pl, -HUGE_VAL, HUGE_VAL, true));
  CK(cknumd(c, "nstep", 60, ns, 4, 1e4, false, true));
  const double plen = pl[0], mu = mus[0];
  const int nstep = static_cast<int>(ns[0]);
  const std::size_t n = lam.size();
  double mc = 0, ml = 0;
  for (std::size_t i = 0; i < n; ++i) {
    mc = std::max(mc, cs[i]);
    ml = std::max(ml, lam[i]);
  }
  const double topd = std::ceil(mc + ml / mu + 10 * std::sqrt(ml / mu + 1) + 20);
  /* mu small enough and the queue is unbounded: the state space runs to the
   * memory of the machine, which is a crash that reads like a code defect. */
  if (!(topd <= 1e6)) {
    return ckstop(c, "`mu` is too small for these arrival rates: the queue needs %.0f states", topd);
  }
  const std::size_t top = static_cast<std::size_t>(topd);
  Rk r;
  if (!erlrk(lam, mu, cs, plen, nstep, top, {}, 0, r)) {
    return ckstop(c, "`mu` and `lam` ask for more substeps than can be simulated");
  }
  for (std::size_t i = 0; i < n; ++i) {
    double mx = -HUGE_VAL, sm = 0;
    for (int j = 0; j < nstep; ++j) {
      const double pd = r.pd[i * static_cast<std::size_t>(nstep) + static_cast<std::size_t>(j)];
      out.t.push_back(static_cast<double>(i) * plen + j * plen / nstep);
      out.pd.push_back(pd);
      mx = std::max(mx, pd);
      sm += pd;
    }
    out.pmax.push_back(mx);
    out.pavg.push_back(sm / nstep);
  }
  return true;
}

bool erlstf(Ctx &c, Val &out) {
  Val pm;
  CK(opsset(c, "erlstf", pm));
  Erl e;
  CK(erlin(c, e, false));
  int k = 0;
  CK(ckarg(c, "by", {"sl", "pw", "wq", "pab"}, k));
  Nv tg;
  CK(cknumd(c, "tgt", 0.8, tg));
  const double tgt = tg[0];
  if (k == 2 && tgt <= 0) return ckstop(c, "`tgt` must be positive");
  if (k != 2 && (tgt <= 0 || tgt >= 1)) return ckstop(c, "`tgt` must be a share in (0, 1)");
  if (k == 3 && !e.haspat) return ckstop(c, "`by = \"pab\"` needs `pat`, the mean patience");
  int lg = 0;
  CK(ckarg(c, "lag", {"none", "mean", "max", "mix", "inf"}, lg));
  const std::vector<double> lam0 = e.lam;
  if (lg != 0) CK(erllag(c, e, lg));
  const std::size_t n = e.lam.size();
  std::vector<double> ld(n);
  double mx = -HUGE_VAL;
  for (std::size_t i = 0; i < n; ++i) {
    ld[i] = e.lam[i] / e.mu[i];
    mx = std::max(mx, ld[i]);
  }
  if (mx > erk::cbig) {
    return ckstop(c, "the load `lam / mu` = %s needs more servers than can be counted (2147483647)",
                  rfmt(mx).c_str());
  }
  double cmax = 0;
  if (!c.has("cmax")) {
    cmax = std::ceil(mx) + 10 * std::ceil(std::sqrt(mx)) + 50;
  } else {
    Nv cm;
    CK(cknum(c, c["cmax"], "cmax", cm, true, 1, HUGE_VAL, false, true));
    cmax = cm[0];
  }
  const int colk[] = {4, 1, 2, 5};
  const std::size_t ix = static_cast<std::size_t>(colk[k]);
  std::vector<std::array<double, 7>> r(n);
  e.c.assign(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    const double th = e.haspat ? 1 / e.pat[i] : 0;
    // the search of the R package (src/erk.h)
    std::array<double, 7> v{};
    const double cc = erk::srch(e.lam[i], e.mu[i], e.t, th, ix, k == 0, tgt, cmax, v);
    if (cc <= 0) {
      return ckstop(c, "no number of servers up to `cmax` = %s meets the target in period %d", rfmt(cmax).c_str(),
                    static_cast<int>(i + 1));
    }
    e.c[i] = cc;
    r[i] = v;
  }
  const double b = k == 1 ? erlhw(tgt) : 0;
  Val tab0 = erltab(e, r);
  Val tab;
  for (std::size_t i = 0; i < tab0.k.size(); ++i) {
    if (tab0.k[i] == "lam") {
      put(tab, "lam", col(lam0));
      put(tab, "leff", col(e.lam));
    } else {
      put(tab, tab0.k[i].c_str(), tab0.a[i]);
    }
  }
  std::vector<double> be(n), cs(n);
  double need = 0;
  for (std::size_t i = 0; i < n; ++i) {
    be[i] = ld[i] > 0 ? (e.c[i] - ld[i]) / std::sqrt(ld[i]) : NA;
    cs[i] = k == 1 ? std::ceil(ld[i] + b * std::sqrt(ld[i])) : NA;
    need += e.c[i];
  }
  put(tab, "beta", col(be));
  put(tab, "csr", col(cs));
  bool tv = false;
  if (c.has("tv")) {
    const Val &o = c["tv"];
    const Val *e2 = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (e2->t != Val::BOOL) return ckstop(c, "`tv` must be TRUE or FALSE");
    tv = e2->b;
  }
  Tv tvr;
  if (tv) {
    CK(erltv(c, lam0, e.mu, e.c, tvr));
    put(tab, "pdmax", col(tvr.pmax));
    put(tab, "pdavg", col(tvr.pavg));
  }
  put(out, "tab", tab);
  put(out, "tgt", vnum(tgt));
  const char *bys[] = {"sl", "pw", "wq", "pab"};
  put(out, "by", vstr(bys[k]));
  const char *lgs[] = {"none", "mean", "max", "mix", "inf"};
  put(out, "lag", vstr(lgs[lg]));
  put(out, "t", vnum(e.t));
  put(out, "pat", e.haspat ? unbox(vnums(e.pat0)) : Val());
  put(out, "model", vstr(e.haspat ? "A" : "C"));
  put(out, "need", vnum(need));
  if (tv) {
    Val cv;
    put(cv, "t", col(tvr.t));
    put(cv, "pd", col(tvr.pd));
    put(out, "tv", cv);
    Nv pl;
    CK(cknumd(c, "plen", 1, pl, -HUGE_VAL, HUGE_VAL, true));
    put(out, "plen", vnum(pl[0]));
  }
  return true;
}

// -------------------------------------------------------------- erlcmp

bool erlcmp(Ctx &c, Val &out) {
  const char *ok[] = {"none", "mean", "max", "mix", "inf"};
  bool want[5] = {true, true, true, true, true};
  if (c.has("rules")) {
    const Val &o = c["rules"];
    std::vector<const Val *> e;
    if (o.t == Val::ARR) {
      for (const Val &x : o.a) e.push_back(&x);
    } else {
      e.push_back(&o);
    }
    bool good = !e.empty();
    for (bool &w : want) w = false;
    for (const Val *x : e) {
      int hit = -1;
      for (int i = 0; i < 5; ++i) {
        if (x->t == Val::STR && x->s == ok[i]) hit = i;
      }
      if (hit < 0) good = false;
      else want[hit] = true;
    }
    if (!good) return ckstop(c, "`rules` must be among \"none\", \"mean\", \"max\", \"mix\", \"inf\"");
  }
  Nv tg, pl;
  CK(cknumd(c, "tgt", 0.2, tg));
  if (tg[0] <= 0 || tg[0] >= 1) return ckstop(c, "`tgt` must be a share in (0, 1)");
  CK(cknumd(c, "plen", 1, pl, -HUGE_VAL, HUGE_VAL, true));
  std::vector<std::string> rn, sr, sp, cr;
  std::vector<double> shrs, nov, pmx, pav, sc, ct, cp, lam;
  for (int r = 0; r < 5; ++r) {
    if (!want[r]) continue;
    Val in;
    put(in, "lam", c["lam"]);
    put(in, "mu", c["mu"]);
    put(in, "tgt", vnum(tg[0]));
    put(in, "by", vstr("pw"));
    put(in, "lag", vstr(ok[r]));
    put(in, "plen", vnum(pl[0]));
    put(in, "tv", vbool(true));
    if (c.has("nstep")) put(in, "nstep", c["nstep"]);
    Ctx c2 = c;
    c2.in = &in;
    Val o2;
    if (!erlstf(c2, o2)) {
      c.err = c2.err;
      std::size_t at = c.err.find(": ");
      c.err = std::string("erlcmp") + (at == std::string::npos ? ": " + c.err : c.err.substr(at));
      return false;
    }
    const Val &t = o2.a[0];
    auto colv = [&](const Val &tb, const char *k) {
      for (std::size_t i = 0; i < tb.k.size(); ++i) {
        if (tb.k[i] == k) {
          Dv d;
          readd(tb.a[i], d);
          return d.v;
        }
      }
      return std::vector<double>();
    };
    std::vector<std::string> per;
    for (std::size_t i = 0; i < t.k.size(); ++i) {
      if (t.k[i] == "per") {
        for (const Val &x : t.a[i].a) per.push_back(x.s);
      }
    }
    const std::vector<double> cc = colv(t, "c"), pm = colv(t, "pdmax"), l0 = colv(t, "lam");
    Val tvv;
    for (std::size_t i = 0; i < o2.k.size(); ++i) {
      if (o2.k[i] == "tv") tvv = o2.a[i];
    }
    const std::vector<double> tt = colv(tvv, "t"), pd = colv(tvv, "pd");
    if (lam.empty()) lam = l0;
    double sh = 0, no = 0, mx = -HUGE_VAL;
    for (std::size_t i = 0; i < cc.size(); ++i) {
      sh += cc[i];
      no += pm[i] > 1.1 * tg[0] ? 1 : 0;
      mx = std::max(mx, pm[i]);
      sr.push_back(ok[r]);
      sp.push_back(per[i]);
      sc.push_back(cc[i]);
    }
    rn.push_back(ok[r]);
    shrs.push_back(sh * pl[0]);
    nov.push_back(no);
    pmx.push_back(mx);
    pav.push_back(rmean(pd));
    for (std::size_t i = 0; i < tt.size(); ++i) {
      cr.push_back(ok[r]);
      ct.push_back(tt[i]);
      cp.push_back(pd[i]);
    }
  }
  Val tab, stf, cur;
  put(tab, "rule", vstrs(rn));
  put(tab, "shrs", col(shrs));
  put(tab, "nover", col(nov));
  put(tab, "pdmax", col(pmx));
  put(tab, "pdavg", col(pav));
  put(stf, "rule", vstrs(sr));
  put(stf, "per", vstrs(sp));
  put(stf, "c", col(sc));
  put(cur, "rule", vstrs(cr));
  put(cur, "t", col(ct));
  put(cur, "pd", col(cp));
  put(out, "tab", tab);
  put(out, "stf", stf);
  put(out, "curve", cur);
  put(out, "lam", unbox(col(lam)));
  put(out, "tgt", vnum(tg[0]));
  put(out, "plen", vnum(pl[0]));
  return true;
}


// Vectors recycled to a common length, or the refusal naming their lengths.
inline bool recyc(Ctx &c, std::vector<std::vector<double> *> v, std::size_t &n) {
  n = 0;
  for (auto *p : v) n = std::max(n, p->size());
  std::string ls;
  bool bad = false;
  for (auto *p : v) {
    ls += (ls.empty() ? "" : ", ") + std::to_string(p->size());
    bad = bad || n % p->size() != 0;
  }
  if (bad) return ckstop(c, "the arguments must have lengths that recycle to a common length (%s)", ls.c_str());
  for (auto *p : v) {
    std::vector<double> r(n);
    for (std::size_t i = 0; i < n; ++i) r[i] = (*p)[i % p->size()];
    *p = r;
  }
  return true;
}

// A numeric vector argument with a default when left out.
inline bool numvd(Ctx &c, const char *nm, double def, Nv &d, double mn = -HUGE_VAL, double mx = HUGE_VAL,
                  bool pos = false) {
  if (!c.has(nm)) {
    d = Nv();
    d.v.assign(1, def);
    return true;
  }
  return cknum(c, c[nm], nm, d, false, mn, mx, pos);
}

inline bool anyzero(const Nv &d) {
  for (double x : d.v) {
    if (x == 0) return true;
  }
  return false;
}

// --------------------------------------------------------------- srfac

bool srfac(Ctx &c, Val &out) {
  Val pm;
  CK(opsset(c, "srfac", pm));
  Nv len, off, aww, days, cover, posts, wage, otx, sh;
  CK(numvd(c, "len", 8, len, 0, 24));
  if (anyzero(len)) return ckstop(c, "`len` must be positive");
  if (!c.has("off")) return ckstop(c, "`off` must be given (or a preset that sets it)");
  CK(cknum(c, c["off"], "off", off, false, 0));
  const bool ha = c.has("aww"), hw = c.has("wage");
  if (ha) CK(numv(c, "aww", aww, -HUGE_VAL, true));
  CK(cknumd(c, "days", 365, days, 1, 366));
  CK(numvd(c, "cover", 24, cover, 0, 24));
  if (anyzero(cover)) return ckstop(c, "`cover` must be positive");
  CK(numvd(c, "posts", 1, posts, 0));
  if (hw) CK(numv(c, "wage", wage, 0));
  CK(numvd(c, "otx", 1.5, otx, 0));
  CK(numvd(c, "short", 0, sh, 0));
  std::vector<std::vector<double> *> v = {&len.v, &off.v};
  if (ha) v.push_back(&aww.v);
  v.push_back(&cover.v);
  v.push_back(&posts.v);
  if (hw) v.push_back(&wage.v);
  v.push_back(&otx.v);
  v.push_back(&sh.v);
  std::size_t n = 0;
  CK(recyc(c, v, n));
  const double d = days[0];
  // svk::srfk() of the R package (src/erlcyc.cpp)
  const svk::Srf o = svk::srfk(d, len.v, off.v, ha ? aww.v : std::vector<double>(), cover.v, posts.v,
                               hw ? wage.v : std::vector<double>(), otx.v, sh.v);
  if (o.bad) {
    return ckstop(c, "scheme %d leaves %s available hours a year: `off` is too large", static_cast<int>(o.bad),
                  rfmt(o.av[o.bad - 1]).c_str());
  }
  const std::vector<double>&need = o.need, &av = o.av, &srf = o.srf, &nper = o.nper, &nall = o.nall, &ot = o.ot,
                           &st = o.st, &fte = o.fte;
  Val tab;
  put(tab, "len", col(len.v));
  put(tab, "off", col(off.v));
  put(tab, "need", col(need));
  put(tab, "avail", col(av));
  put(tab, "srf", col(srf));
  put(tab, "nper", col(nper));
  put(tab, "nall", col(nall));
  if (hw) {
    put(tab, "ot", col(ot));
    put(tab, "st", col(st));
    put(tab, "fte", col(fte));
  }
  put(out, "tab", tab);
  put(out, "form", vstr(ha ? "pam" : "ww"));
  put(out, "days", vnum(d));
  return true;
}

// -------------------------------------------------------------- ptstaf

bool ptstaf(Ctx &c, Val &out) {
  Val pm;
  CK(opsset(c, "ptstaf", pm));
  Nv cfs, tpc, bk, pl, days, sha, srf, on;
  std::vector<std::string> nm = keys(c["cfs"]);
  CK(numv(c, "cfs", cfs, 0));
  if (!c.has("tpc")) return ckstop(c, "`tpc` must be given (or a preset that sets it)");
  CK(numv(c, "tpc", tpc, 0));
  CK(numvd(c, "bkup", 0, bk, 0));
  CK(numvd(c, "plen", 8, pl, 0, 24));
  if (anyzero(pl)) return ckstop(c, "`plen` must be positive");
  CK(numvd(c, "days", 365, days, -HUGE_VAL, HUGE_VAL, true));
  CK(numvd(c, "share", 1.0 / 3.0, sha, 0, 1));
  if (anyzero(sha)) return ckstop(c, "`share` must be positive");
  CK(numvd(c, "srf", 1, srf, -HUGE_VAL, HUGE_VAL, true));
  const bool ho = c.has("on");
  if (ho) CK(numv(c, "on", on, -HUGE_VAL, true));
  std::vector<std::vector<double> *> v = {&cfs.v, &tpc.v, &bk.v, &pl.v, &days.v, &sha.v, &srf.v};
  if (ho) v.push_back(&on.v);
  std::size_t n = 0;
  CK(recyc(c, v, n));
  std::vector<double> w(n), b(n), du(n), as(n), ni(n), si(n);
  double tot = 0;
  for (std::size_t i = 0; i < n; ++i) {
    w[i] = cfs.v[i] * (1 + bk.v[i]) * tpc.v[i];
    b[i] = w[i] / (pl.v[i] * days.v[i]);
    du[i] = b[i] / sha.v[i];
    as[i] = du[i] * srf.v[i];
    ni[i] = std::ceil(as[i] - 1e-9 * std::max(1.0, as[i]));
    tot += ni[i];
    if (ho) si[i] = b[i] / on.v[i];
  }
  Val tab;
  put(tab, "per", vstrs(nm.size() == n && !nm.empty() ? nm : seqlab(n)));
  put(tab, "work", col(w));
  put(tab, "busy", col(b));
  put(tab, "duty", col(du));
  put(tab, "asgn", col(as));
  put(tab, "nint", col(ni));
  if (ho) {
    put(tab, "on", col(on.v));
    put(tab, "si", col(si));
  }
  put(out, "tab", tab);
  put(out, "tot", vnum(tot));
  return true;
}


// --------------------------------------------------------------- shmin

bool shmin(Ctx &c, Val &out) {
  Nv dm, ln, st, sr;
  CK(cknum(c, c["dem"], "dem", dm, false, 0));
  std::vector<double> d = dm.v;
  for (double &x : d) x = std::ceil(x - 1e-9);
  const int tt = static_cast<int>(d.size());
  CK(cknumd(c, "len", 8, ln, 1, tt, false, true));
  const int len = static_cast<int>(ln[0]);
  std::vector<char> ok(static_cast<std::size_t>(tt), 1);
  if (c.has("start")) {
    const Val &o = c["start"];
    bool lg = false;
    jcls(o, lg);
    if (lg) {
      bool good = o.t == Val::ARR && o.a.size() == static_cast<std::size_t>(tt);
      if (o.t == Val::BOOL) good = tt == 1;
      if (good && o.t == Val::ARR) {
        for (const Val &x : o.a) good = good && x.t == Val::BOOL;
      }
      if (!good) {
        return ckstop(c, "`start` as a logical vector must have one value per hour, %d, and no missing values", tt);
      }
      if (o.t == Val::BOOL) {
        ok[0] = o.b;
      } else {
        for (std::size_t i = 0; i < o.a.size(); ++i) ok[i] = o.a[i].b;
      }
    } else {
      CK(cknum(c, o, "start", st, false, 0, tt - 1, false, true));
      ok.assign(static_cast<std::size_t>(tt), 0);
      for (double x : st.v) ok[static_cast<std::size_t>(x)] = 1;
    }
  }
  const bool hs = c.has("srf");
  if (hs) CK(cknum(c, c["srf"], "srf", sr, true, -HUGE_VAL, HUGE_VAL, true));
  const svk::Shm o = svk::shmn(d, len, ok);
  if (o.bad >= 0) return ckstop(c, "hour %d has demand but no allowed start covers it", static_cast<int>(o.bad));
  const std::vector<double> &x = o.x, &cov = o.cov;
  const double tot = o.tot, lb = o.lb;
  std::vector<double> sur(static_cast<std::size_t>(tt));
  for (int h = 0; h < tt; ++h) sur[static_cast<std::size_t>(h)] = cov[static_cast<std::size_t>(h)] - d[static_cast<std::size_t>(h)];
  Val xv;
  for (int j = 0; j < tt; ++j) put(xv, std::to_string(j).c_str(), vnum(x[static_cast<std::size_t>(j)]));
  put(out, "x", xv);
  put(out, "cov", unbox(col(cov)));
  put(out, "dem", unbox(col(d)));
  put(out, "surp", unbox(col(sur)));
  put(out, "tot", vnum(tot));
  put(out, "lb", vnum(lb));
  put(out, "len", vnum(len));
  if (hs) put(out, "ros", vnum(tot * sr[0]));
  return true;
}

// -------------------------------------------------------------- rotcov

bool rotcov(Ctx &c, Val &out) {
  Val pm;
  CK(opsset(c, "rotcov", pm));
  std::vector<double> p;
  if (c.has("pat") == c.has("runs")) return ckstop(c, "give the rotation as `pat` or as `runs`, one of them");
  if (c.has("runs")) {
    Nv r;
    CK(cknum(c, c["runs"], "runs", r, false, -HUGE_VAL, HUGE_VAL, true, true));
    if (r.n() % 2 != 0) return ckstop(c, "`runs` must be an even count of runs (on and off, so that the cycle closes)");
    for (std::size_t i = 0; i < r.n(); ++i) {
      for (double k = 0; k < r[i]; k += 1) p.push_back(i % 2 == 0 ? 1 : 0);
    }
  } else {
    Nv pt;
    CK(cknum(c, c["pat"], "pat", pt, false, 0, 1, false, true));
    bool any = false;
    for (double x : pt.v) any = any || x == 1;
    if (!any) return ckstop(c, "`pat` must have at least one day on");
    p = pt.v;
  }
  Nv ln, st, of, sz;
  CK(cknumd(c, "len", 12, ln, 1, 24, false, true));
  CK(numvd(c, "start", 7, st, 0, 23));
  for (double x : st.v) {
    if (x != std::nearbyint(x)) return ckstop(c, "`start` must be a whole number");
  }
  CK(numvd(c, "off", 0, of, 0));
  for (double x : of.v) {
    if (x != std::nearbyint(x)) return ckstop(c, "`off` must be a whole number");
  }
  CK(numvd(c, "size", 1, sz, 0));
  std::vector<std::vector<double> *> v = {&st.v, &of.v, &sz.v};
  std::size_t n = 0;
  for (auto *q : v) n = std::max(n, q->size());
  std::string ls;
  bool bad = false;
  for (auto *q : v) {
    ls += (ls.empty() ? "" : ", ") + std::to_string(q->size());
    bad = bad || n % q->size() != 0;
  }
  if (bad) return ckstop(c, "`start`, `off` and `size` must have lengths that recycle to a common length (%s)", ls.c_str());
  CK(recyc(c, v, n));
  const long cl2 = static_cast<long>(p.size());
  long g = cl2, b = 7;
  while (b != 0) {
    const long r = g % b;
    g = b;
    b = r;
  }
  const long hd = cl2 * 7 / g, nh = 24 * hd;
  const long len = static_cast<long>(ln[0]);
  std::vector<double> cov(static_cast<std::size_t>(nh), 0.0);
  for (std::size_t q = 0; q < n; ++q) {
    for (long t = 0; t < hd; ++t) {
      if (p[static_cast<std::size_t>((t + static_cast<long>(of.v[q])) % cl2)] != 1) continue;
      for (long k = 0; k < len; ++k) {
        const long h = (24 * t + static_cast<long>(st.v[q]) + k) % nh;
        cov[static_cast<std::size_t>(h)] += sz.v[q];
      }
    }
  }
  std::vector<double> hr(24), mn(24, HUGE_VAL), me(24, 0.0), mx(24, -HUGE_VAL), how(168, 0.0);
  for (long h = 0; h < nh; ++h) {
    const std::size_t i = static_cast<std::size_t>(h % 24);
    const double x = cov[static_cast<std::size_t>(h)];
    mn[i] = std::min(mn[i], x);
    mx[i] = std::max(mx[i], x);
    me[i] += x;
    how[static_cast<std::size_t>(h % 168)] += x;
  }
  for (std::size_t i = 0; i < 24; ++i) {
    hr[i] = static_cast<double>(i);
    me[i] /= static_cast<double>(hd);
  }
  for (double &x : how) x /= static_cast<double>(hd) / 7;
  double sp = 0;
  for (double x : p) sp += x;
  put(out, "cov", col(cov));
  Val hod;
  put(hod, "hour", col(hr));
  put(hod, "min", col(mn));
  put(hod, "mean", col(me));
  put(hod, "max", col(mx));
  put(out, "hod", hod);
  put(out, "how", col(how));
  put(out, "pat", unbox(col(p)));
  put(out, "days", vnum(static_cast<double>(hd)));
  put(out, "wkh", vnum(static_cast<double>(len) * sp / static_cast<double>(cl2) * 7));
  put(out, "nsq", vnum(static_cast<double>(cl2) / sp * 24 / static_cast<double>(len)));
  if (c.has("need")) {
    Nv nd;
    CK(cknum(c, c["need"], "need", nd, false, 0));
    if (nd.n() != 1 && nd.n() != 24 && nd.n() != 168) {
      return ckstop(c, "`need` must have 1, 24 or 168 values, not %d", static_cast<int>(nd.n()));
    }
    double s1 = 0, s2 = 0;
    for (long h = 0; h < nh; ++h) {
      const double r = nd.v[static_cast<std::size_t>(h) % nd.n()], x = cov[static_cast<std::size_t>(h)];
      s1 += std::max(r - x, 0.0);
      s2 += std::max(x - r, 0.0);
    }
    put(out, "short", vnum(s1 / (static_cast<double>(hd) / 7)));
    put(out, "surp", vnum(s2 / (static_cast<double>(hd) / 7)));
  }
  return true;
}


// -------------------------------------------------------------- howprf

// R's %% for doubles: the remainder with the sign of the divisor.
inline double fmod2(double a, double b) { return a - b * std::floor(a / b); }

inline double howidx(double s, double off) {
  const double k = std::floor((s + off) / 3600);
  const double dd = std::floor(k / 24);
  return fmod2(dd + 3, 7) * 24 + fmod2(k, 24);
}

// .howsec(): seconds of numbers (null is missing).
inline bool howsec(Ctx &c, const Val &o, const char *w, std::vector<double> &x) {
  Dv d;
  if (o.t == Val::NUL || readd(o, d) != NUM) return ckstop(c, "`%s` must be date-times or seconds since 1970-01-01", w);
  for (double v : d.v) {
    if (std::isinf(v)) return ckstop(c, "`%s` must be finite", w);
  }
  x = d.v;
  return true;
}

bool howprf(Ctx &c, Val &out) {
  std::vector<double> s;
  CK(howsec(c, c["time"], "time", s));
  double lv = 0.95;
  if (c.has("level")) {
    const Val &o = c["level"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (e->t != Val::NUM || !std::isfinite(e->n) || e->n <= 0 || e->n >= 1) {
      return ckstop(c, "`level` must be one number in (0, 1)");
    }
    lv = e->n;
  }
  Nv tz, w;
  CK(cknumd(c, "tz", 0, tz, -24, 24));
  const std::size_t n = s.size();
  if (c.has("w")) {
    CK(numv(c, "w", w, 0));
  } else {
    w.v.assign(n, 1.0);
  }
  if (w.n() != n) return ckstop(c, "`w` must have one count per value of `time`, %d", static_cast<int>(n));
  int nna = 0;
  for (double v : s) nna += std::isnan(v) ? 1 : 0;
  bool narm = false;
  if (c.has("narm")) {
    const Val &o = c["narm"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    narm = e->t == Val::BOOL && e->b;
  }
  if (nna > 0 && !narm) return ckstop(c, "`time` has %d missing values (give `narm = TRUE`)", nna);
  double miss = 0;
  std::vector<double> s2, w2;
  for (std::size_t i = 0; i < n; ++i) {
    if (std::isnan(s[i])) {
      miss += w.v[i];
    } else {
      s2.push_back(s[i]);
      w2.push_back(w.v[i]);
    }
  }
  const bool hf = c.has("from"), ht = c.has("to");
  if (s2.empty() && (!hf || !ht)) return ckstop(c, "there are no events: give `from` and `to`");
  const double off = 3600 * tz[0];
  auto mon = [off](double x) {
    const double k = std::floor((x + off) / 86400);
    return (k - fmod2(k + 3, 7)) * 86400 - off;
  };
  double mn = HUGE_VAL, mx = -HUGE_VAL;
  for (double v : s2) {
    mn = std::min(mn, v);
    mx = std::max(mx, v);
  }
  std::vector<double> fv, ev;
  if (hf) {
    CK(howsec(c, c["from"], "from", fv));
  } else {
    fv.push_back(mon(mn));
  }
  if (ht) {
    CK(howsec(c, c["to"], "to", ev));
  } else {
    ev.push_back(mon(mx) + 7 * 86400);
  }
  if (fv.size() != 1 || ev.size() != 1 || std::isnan(fv[0]) || std::isnan(ev[0]) || fv[0] >= ev[0]) {
    return ckstop(c, "`from` must be one time before `to`");
  }
  const double f = fv[0], e = ev[0];
  if (!s2.empty() && (mn < f || mx >= e)) {
    int k = 0;
    for (double v : s2) k += (v < f || v >= e) ? 1 : 0;
    return ckstop(c, "%d events lie outside the window [`from`, `to`)", k);
  }
  std::vector<double> x(168, 0.0), ex(168, 0.0);
  for (std::size_t i = 0; i < s2.size(); ++i) x[static_cast<std::size_t>(howidx(s2[i], off))] += w2[i];
  const double k0 = std::floor((f + off) / 3600), k1 = std::ceil((e + off) / 3600) - 1;
  for (double k = k0; k <= k1; k += 1) ex[static_cast<std::size_t>(howidx(k * 3600 - off, off))] += 1;
  const double a = 1 - lv;
  double tot = 0, se = 0;
  for (std::size_t h = 0; h < 168; ++h) {
    tot += x[h];
    se += ex[h];
  }
  std::vector<double> how(168), hr(168), m(168), lo(168), hi(168), sh(168), ra(168);
  std::vector<std::string> day(168);
  const char *dn[] = {"Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"};
  for (std::size_t h = 0; h < 168; ++h) {
    how[h] = static_cast<double>(h);
    day[h] = dn[h / 24];
    hr[h] = static_cast<double>(h % 24);
    m[h] = x[h] / ex[h];
    lo[h] = x[h] > 0 ? clab_qgamma(a / 2, x[h], 1) / ex[h] : 0;
    hi[h] = clab_qgamma(1 - a / 2, x[h] + 1, 1) / ex[h];
    sh[h] = x[h] / tot;
    ra[h] = m[h] / (tot / se);
  }
  Val tab;
  put(tab, "how", col(how));
  put(tab, "day", vstrs(day));
  put(tab, "hour", col(hr));
  put(tab, "n", col(x));
  put(tab, "expo", col(ex));
  put(tab, "mean", col(m));
  put(tab, "lo", col(lo));
  put(tab, "hi", col(hi));
  put(tab, "share", col(sh));
  put(tab, "ratio", col(ra));
  put(out, "tab", tab);
  put(out, "tot", vnum(tot));
  put(out, "weeks", vnum(se / 168));
  put(out, "from", vnum(f));
  put(out, "to", vnum(e));
  put(out, "miss", vnum(miss));
  put(out, "level", vnum(lv));
  return true;
}


// --------------------------------------------------------------- rtpct

using svk::rquant;

bool rtpct(Ctx &c, Val &out) {
  Dv xd;
  const Val &xo = c["x"];
  bool lg = false;
  const char *cl = xo.t == Val::NUL ? "NULL" : jcls(xo, lg);
  bool allna = true;
  if (xo.t == Val::ARR) {
    for (const Val &e : xo.a) allna = allna && e.t == Val::NUL;
  } else {
    allna = xo.t == Val::NUL;
  }
  if ((cl != nullptr && !(lg && allna)) || readd(xo, xd) != NUM) return ckstop(c, "`x` must be numeric");
  if (xd.v.empty()) return ckstop(c, "`x` must have at least one value");
  for (double v : xd.v) {
    if (std::isinf(v) || (!std::isnan(v) && v < 0)) return ckstop(c, "`x` must be finite numbers from 0");
  }
  Nv pp, tg, ty;
  if (c.has("p")) {
    CK(cknum(c, c["p"], "p", pp, false, 0, 1));
  } else {
    pp.v = {0.5, 0.9};
  }
  for (double v : pp.v) {
    if (v == 0 || v == 1) return ckstop(c, "`p` must lie in (0, 1)");
  }
  const bool ht = c.has("tgt");
  if (ht) CK(cknum(c, c["tgt"], "tgt", tg, true, 0));
  CK(cknumd(c, "type", 7, ty));
  if (ty[0] != 1 && ty[0] != 7) return ckstop(c, "`type` must be 1 or 7");
  const int type = static_cast<int>(ty[0]);
  double lv = 0.95;
  if (c.has("level")) {
    const Val &o = c["level"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (e->t != Val::NUM || !std::isfinite(e->n) || e->n <= 0 || e->n >= 1) {
      return ckstop(c, "`level` must be one number in (0, 1)");
    }
    lv = e->n;
  }
  const std::size_t n = xd.v.size();
  std::vector<std::string> g(n, "all");
  std::vector<char> gna(n, 0);
  if (c.has("grp")) {
    const Val &o = c["grp"];
    std::vector<std::string> s;
    std::size_t m = o.t == Val::ARR ? o.a.size() : 1;
    if (m != n) return ckstop(c, "`grp` must have one label per time, %d", static_cast<int>(n));
    for (std::size_t i = 0; i < n; ++i) {
      const Val &e = o.t == Val::ARR ? o.a[i] : o;
      if (e.t == Val::NUL) {
        gna[i] = 1;
      } else if (!lab(e, g[i])) {
        return ckstop(c, "`grp` must be labels (numbers, text or a factor) with no missing values");
      }
    }
  }
  int nb = 0;
  for (std::size_t i = 0; i < n; ++i) nb += (std::isnan(xd.v[i]) || gna[i]) ? 1 : 0;
  bool narm = false;
  if (c.has("narm")) {
    const Val &o = c["narm"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    narm = e->t == Val::BOOL && e->b;
  }
  if (nb > 0 && !narm) return ckstop(c, "%d times or groups are missing (give `narm = TRUE`)", nb);
  std::vector<double> x;
  std::vector<std::string> gg;
  for (std::size_t i = 0; i < n; ++i) {
    if (std::isnan(xd.v[i]) || gna[i]) continue;
    x.push_back(xd.v[i]);
    gg.push_back(g[i]);
  }
  if (x.empty()) return ckstop(c, "there are no times");
  std::vector<std::string> lev = gg;
  auto lt = [](const std::string &a, const std::string &b) { return std::strcmp(a.c_str(), b.c_str()) < 0; };
  std::sort(lev.begin(), lev.end(), lt);
  lev.erase(std::unique(lev.begin(), lev.end()), lev.end());
  const double a = 1 - lv;
  std::vector<std::string> rg, tg2;
  std::vector<double> rp, rn, rq, rlo, rhi, rl, ru, rc, tn, tk, ts, tlo, thi;
  for (const std::string &k : lev) {
    std::vector<double> v;
    for (std::size_t i = 0; i < x.size(); ++i) {
      if (gg[i] == k) v.push_back(x[i]);
    }
    std::sort(v.begin(), v.end());
    const double m = static_cast<double>(v.size());
    for (double p : pp.v) {
      const svk::Rtq r = svk::rtq(v, p, type, a);
      rg.push_back(k);
      rp.push_back(p);
      rn.push_back(m);
      rq.push_back(r.q);
      rlo.push_back(std::isnan(r.lo) ? NA : r.lo);
      rhi.push_back(std::isnan(r.hi) ? NA : r.hi);
      rl.push_back(r.l);
      ru.push_back(r.u);
      rc.push_back(r.cover);
    }
    if (ht) {
      double kk, lo, hi;
      svk::rtshr(v, tg[0], a, kk, lo, hi);
      tg2.push_back(k);
      tn.push_back(m);
      tk.push_back(kk);
      ts.push_back(kk / m);
      tlo.push_back(lo);
      thi.push_back(hi);
    }
  }
  Val tab;
  put(tab, "grp", vstrs(rg));
  put(tab, "p", col(rp));
  put(tab, "n", col(rn));
  put(tab, "q", col(rq));
  put(tab, "lo", col(rlo));
  put(tab, "hi", col(rhi));
  put(tab, "l", col(rl));
  put(tab, "u", col(ru));
  put(tab, "cover", col(rc));
  put(out, "tab", tab);
  if (ht) {
    Val t2;
    put(t2, "grp", vstrs(tg2));
    put(t2, "n", col(tn));
    put(t2, "k", col(tk));
    put(t2, "share", col(ts));
    put(t2, "lo", col(tlo));
    put(t2, "hi", col(thi));
    put(out, "tgt", t2);
    put(out, "time", vnum(tg[0]));
  }
  put(out, "type", vnum(type));
  put(out, "level", vnum(lv));
  put(out, "miss", vnum(nb));
  return true;
}


// ---------------------------------------------------------------- hwfc

// R's mean(): the sum divided by n, then the mean of the deviations added.
inline double rmean(const std::vector<double> &x) {
  double s = 0;
  for (double v : x) s += v;
  s /= static_cast<double>(x.size());
  double t = 0;
  for (double v : x) t += v - s;
  return s + t / static_cast<double>(x.size());
}

// hwstart(), hwrun() and nmin(): src/hwf.h, shared with the R package.
using hwf::Hwr;
using hwf::Hws;
using hwf::Nm;
using hwf::hwrun;
using hwf::hwstart;
using hwf::nmin;

bool hwfc(Ctx &c, Val &out) {
  Nv yv, pv, hv;
  CK(cknum(c, c["y"], "y", yv, false));
  CK(cknum(c, c["per"], "per", pv, true, 2, HUGE_VAL, false, true));
  const int f = static_cast<int>(pv[0]);
  int ty = 0;
  CK(ckarg(c, "type", {"additive", "multiplicative"}, ty));
  CK(cknumd(c, "h", f, hv, 1, HUGE_VAL, false, true));
  const int h = static_cast<int>(hv[0]);
  const char *pn[] = {"alpha", "beta", "gamma"};
  double p[3] = {0.3, 0.1, 0.1};
  bool fr[3] = {true, true, true};
  for (int i = 0; i < 3; ++i) {
    if (c.has(pn[i])) {
      Nv q;
      CK(cknum(c, c[pn[i]], pn[i], q, true, 0, 1));
      p[i] = q[0];
      fr[i] = false;
    }
  }
  if (!fr[0] && p[0] == 0) return ckstop(c, "`alpha` must be above 0");
  bool trend = true;
  if (c.has("trend")) {
    const Val &o = c["trend"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (e->t != Val::BOOL) return ckstop(c, "`trend` must be TRUE or FALSE");
    trend = e->b;
  }
  double lv = 0.95;
  if (c.has("level")) {
    const Val &o = c["level"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (e->t != Val::NUM || !std::isfinite(e->n) || e->n <= 0 || e->n >= 1) {
      return ckstop(c, "`level` must be one number in (0, 1)");
    }
    lv = e->n;
  }
  Nv ns;
  CK(cknumd(c, "nsim", 2000, ns, 10, 1e6, false, true));
  int seed = 42;
  CK(pq::rseed(c, 42, seed));
  const std::vector<double> &y = yv.v;
  if (static_cast<int>(y.size()) < 2 * f + 2) return ckstop(c, "`y` must have at least 2 `per` + 2 = %d values", 2 * f + 2);
  const bool mult = ty == 1;
  if (mult) {
    for (double v : y) {
      if (v == 0) return ckstop(c, "`y` must have no 0 for the multiplicative form");
    }
  }
  svk::rng g(seed);
  const hwf::Fit o = hwf::run(y, f, p, fr, mult, trend, h, lv, static_cast<int>(ns[0]), g);
  const Hwr &r = o.r;
  const double s2 = o.s2;
  const bool conv = o.conv;
  for (int i = 0; i < 3; ++i) p[i] = o.p[i];
  const std::vector<double> &hh = o.hh, &fit = o.fit, &lo = o.lo, &hi = o.hi;
  Val fc;
  put(fc, "h", col(hh));
  put(fc, "fit", col(fit));
  put(fc, "lo", col(lo));
  put(fc, "hi", col(hi));
  put(out, "fc", fc);
  put(out, "y", col(y));
  put(out, "fit", col(r.fit));
  put(out, "res", col(r.res));
  Val cf;
  put(cf, "a", vnum(r.a));
  put(cf, "b", vnum(r.b));
  for (std::size_t i = 0; i < r.s.size(); ++i) put(cf, ("s" + std::to_string(i + 1)).c_str(), vnum(r.s[i]));
  put(out, "coef", cf);
  Val pr;
  put(pr, "alpha", vnum(p[0]));
  put(pr, "beta", vnum(p[1]));
  put(pr, "gamma", vnum(p[2]));
  put(out, "par", pr);
  put(out, "sse", vnum(r.sse));
  put(out, "sigma2", vnum(s2));
  put(out, "conv", vbool(conv));
  put(out, "type", vstr(mult ? "multiplicative" : "additive"));
  put(out, "per", vnum(f));
  put(out, "level", vnum(lv));
  return true;
}


// --------------------------------------------------------------- fcacc

inline bool lvlarg(Ctx &c, double &lv) {
  lv = 0.95;
  if (!c.has("level")) return true;
  const Val &o = c["level"];
  const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
  if (e->t != Val::NUM || !std::isfinite(e->n) || e->n <= 0 || e->n >= 1) {
    return ckstop(c, "`level` must be one number in (0, 1)");
  }
  lv = e->n;
  return true;
}

bool fcacc(Ctx &c, Val &out) {
  Nv y, f, pv;
  CK(cknum(c, c["y"], "y", y, false));
  CK(cknum(c, c["f"], "f", f, false));
  const std::size_t n = y.n();
  if (f.n() != n) return ckstop(c, "`f` must have one value per value of `y`, %d", static_cast<int>(n));
  CK(cknumd(c, "per", 1, pv, 1, HUGE_VAL, false, true));
  const std::size_t per = static_cast<std::size_t>(pv[0]);
  double lv = 0.95;
  CK(lvlarg(c, lv));
  std::vector<double> e(n), ae(n), e2(n), pe;
  double nzero = 0;
  for (std::size_t i = 0; i < n; ++i) {
    e[i] = y[i] - f[i];
    ae[i] = std::fabs(e[i]);
    e2[i] = e[i] * e[i];
    if (y[i] != 0) {
      pe.push_back(std::fabs(e[i] / y[i]));
    } else {
      nzero += 1;
    }
  }
  double sc = NA;
  if (c.has("ins")) {
    Nv in;
    CK(cknum(c, c["ins"], "ins", in, false));
    if (in.n() <= per) return ckstop(c, "`ins` must be longer than `per`");
    std::vector<double> d;
    for (std::size_t t = per; t < in.n(); ++t) d.push_back(std::fabs(in[t] - in[t - per]));
    sc = rmean(d);
    if (sc == 0) return ckstop(c, "`ins` does not change at lag `per`: no scale");
  }
  Val acc;
  auto one = [](double x) { return vnums(&x, 1); };
  put(acc, "n", one(static_cast<double>(n)));
  put(acc, "me", one(rmean(e)));
  put(acc, "mae", one(rmean(ae)));
  put(acc, "rmse", one(std::sqrt(rmean(e2))));
  put(acc, "mape", one(pe.empty() ? NA : 100 * rmean(pe)));
  put(acc, "nzero", one(nzero));
  put(acc, "mase", one(std::isnan(sc) ? NA : rmean(ae) / sc));
  put(out, "acc", acc);
  if (c.has("lo") || c.has("hi")) {
    if (!c.has("lo") || !c.has("hi")) return ckstop(c, "give both `lo` and `hi`");
    Nv lo, hi;
    CK(cknum(c, c["lo"], "lo", lo, false));
    CK(cknum(c, c["hi"], "hi", hi, false));
    if (lo.n() != n || hi.n() != n) return ckstop(c, "`lo` and `hi` must have one value per value of `y`, %d", static_cast<int>(n));
    for (std::size_t i = 0; i < n; ++i) {
      if (lo[i] > hi[i]) return ckstop(c, "`lo` must not be above `hi`");
    }
    const double a = 1 - lv;
    std::vector<double> s(n), cv(n), wd(n);
    for (std::size_t i = 0; i < n; ++i) {
      s[i] = (hi[i] - lo[i]) + 2 / a * (lo[i] - y[i]) * (y[i] < lo[i] ? 1 : 0) + 2 / a * (y[i] - hi[i]) * (y[i] > hi[i] ? 1 : 0);
      cv[i] = lo[i] <= y[i] && y[i] <= hi[i] ? 1 : 0;
      wd[i] = hi[i] - lo[i];
    }
    Val in;
    put(in, "level", one(lv));
    put(in, "cover", one(rmean(cv)));
    put(in, "width", one(rmean(wd)));
    put(in, "score", one(rmean(s)));
    put(out, "int", in);
  }
  if (c.has("q")) {
    Nv tau, q;
    CK(cknum(c, c["tau"], "tau", tau, false, 0, 1));
    for (double t : tau.v) {
      if (t == 0 || t == 1) return ckstop(c, "`tau` must lie in (0, 1)");
    }
    CK(cknum(c, c["q"], "q", q, false));
    if (q.n() != n * tau.n()) {
      return ckstop(c, "`q` must have a row per value of `y` (%d) and a column per `tau` (%d)", static_cast<int>(n),
                    static_cast<int>(tau.n()));
    }
    std::vector<double> loss;
    for (std::size_t j = 0; j < tau.n(); ++j) {
      std::vector<double> l(n);
      for (std::size_t i = 0; i < n; ++i) {
        const double d = y[i] - q[j * n + i];
        l[i] = d * (tau[j] - (d < 0 ? 1 : 0));
      }
      loss.push_back(rmean(l));
    }
    Val pn;
    put(pn, "tau", col(tau.v));
    put(pn, "loss", col(loss));
    put(out, "pin", pn);
  }
  put(out, "scale", vnum(sc));
  return true;
}


// -------------------------------------------------------------- fcroll

// hwfc(x, m, h)$fc$fit: additive, trend, all three parameters estimated.
inline std::vector<double> hwpoint(const std::vector<double> &y, int f, int h) {
  const Hws st = hwstart(y, f, false);
  double p[3] = {0.3, 0.1, 0.1};
  std::vector<double> z0;
  for (double v : p) z0.push_back(std::log(v / (1 - v)));
  auto obj = [&](const std::vector<double> &z) {
    double q[3];
    for (int i = 0; i < 3; ++i) q[i] = 1 / (1 + std::exp(-z[static_cast<std::size_t>(i)]));
    return hwrun(y, f, q, st, false, true).sse;
  };
  const Nm o = nmin(obj, z0);
  for (int i = 0; i < 3; ++i) p[i] = 1 / (1 + std::exp(-o.par[static_cast<std::size_t>(i)]));
  const Hwr r = hwrun(y, f, p, st, false, true);
  std::vector<double> ft;
  for (int k = 1; k <= h; ++k) ft.push_back(r.a + k * r.b + r.s[static_cast<std::size_t>((k - 1) % f)]);
  return ft;
}

bool fcroll(Ctx &c, Val &out) {
  Nv yv, pv, hv, n0v, sv;
  CK(cknum(c, c["y"], "y", yv, false));
  CK(cknum(c, c["per"], "per", pv, true, 1, HUGE_VAL, false, true));
  const int m = static_cast<int>(pv[0]);
  CK(cknumd(c, "h", m, hv, 1, HUGE_VAL, false, true));
  const int h = static_cast<int>(hv[0]);
  const char *ms[] = {"naive", "snaive", "smean", "drift", "hw"};
  bool want[5] = {true, true, true, true, true};
  if (c.has("mthd")) {
    const Val &o = c["mthd"];
    std::vector<const Val *> e;
    if (o.t == Val::ARR) {
      for (const Val &x : o.a) e.push_back(&x);
    } else {
      e.push_back(&o);
    }
    bool ok = !e.empty();
    for (bool &w : want) w = false;
    for (const Val *x : e) {
      int hit = -1;
      if (x->t == Val::STR) {
        for (int i = 0; i < 5; ++i) {
          if (x->s == ms[i]) hit = i;
        }
      }
      if (hit < 0) ok = false;
      else want[hit] = true;
    }
    if (!ok) return ckstop(c, "`mthd` must be among \"naive\", \"snaive\", \"smean\", \"drift\", \"hw\"");
  }
  std::vector<int> mt;
  for (int i = 0; i < 5; ++i) {
    if (want[i]) mt.push_back(i);
  }
  const bool hw = want[4];
  if (hw && m < 2) return ckstop(c, "`per` must be at least 2 for \"hw\"");
  const std::vector<double> &y = yv.v;
  const int n = static_cast<int>(y.size());
  const double lo = hw ? 2 * m + 2 : 2;
  double n0 = 0;
  if (!c.has("n0")) {
    n0 = std::max(lo, hw ? lo : static_cast<double>(m + 1));
  } else {
    CK(cknum(c, c["n0"], "n0", n0v, true, lo, HUGE_VAL, false, true));
    n0 = n0v[0];
  }
  CK(cknumd(c, "step", 1, sv, 1, HUGE_VAL, false, true));
  if (n0 >= n) return ckstop(c, "`n0` must be below the length of `y`, %d", n);
  /* The seasonal-naive forecast reads y[t + k - per * ceil(k / per) - 1], which
   * for k = 1 is y[t - per]: with fewer than `per` observations behind the
   * origin that index is negative, and casting it to size_t is undefined. The
   * scale term above is guarded by `tt > m`; the forecast was not. */
  if (want[1] && n0 < m) {
    return ckstop(c, "`n0` must be at least `per` (%d) for \"snaive\"", m);
  }
  std::vector<double> orig;
  for (double t = n0; t <= n - 1; t += sv[0]) orig.push_back(t);
  const std::size_t no = orig.size(), nm = mt.size(), hh = static_cast<std::size_t>(h);
  std::vector<double> e(nm * hh * no, NA), sc(no, NA);
  for (std::size_t o = 0; o < no; ++o) {
    const int tt = static_cast<int>(orig[o]);
    const std::vector<double> x(y.begin(), y.begin() + tt);
    const int kmax = std::min(h, n - tt);
    if (tt > m) {
      std::vector<double> d;
      for (int t = m; t < tt; ++t) d.push_back(std::fabs(x[static_cast<std::size_t>(t)] - x[static_cast<std::size_t>(t - m)]));
      sc[o] = rmean(d);
    }
    for (std::size_t j = 0; j < nm; ++j) {
      std::vector<double> f(static_cast<std::size_t>(kmax));
      if (mt[j] == 4) f = hwpoint(x, m, kmax);
      for (int k = 1; k <= kmax; ++k) {
        double v = 0;
        switch (mt[j]) {
          case 0: v = x.back(); break;
          case 1: v = x[static_cast<std::size_t>(tt + k - m * static_cast<int>(std::ceil(static_cast<double>(k) / m)) - 1)]; break;
          case 2: {
            const int pos = (tt + k - 1) % m;
            std::vector<double> u;
            for (int t = 0; t < tt; ++t) {
              if (t % m == pos) u.push_back(x[static_cast<std::size_t>(t)]);
            }
            v = rmean(u);
            break;
          }
          case 3: v = x.back() + k * (x.back() - x.front()) / (tt - 1); break;
          default: v = f[static_cast<std::size_t>(k - 1)];
        }
        e[(j * hh + static_cast<std::size_t>(k - 1)) * no + o] = y[static_cast<std::size_t>(tt + k - 1)] - v;
      }
    }
  }
  std::vector<std::string> rm, am;
  std::vector<double> rh, rn, rme, rmae, rrmse, rmase, an, ame, amae, armse, amase;
  auto score = [&](const std::vector<double> &ev, const std::vector<double> &sv2, double &cn, double &me, double &mae,
                   double &rmse, double &mase) {
    std::vector<double> a, b, q, sc2;
    for (std::size_t i = 0; i < ev.size(); ++i) {
      if (isna(ev[i])) continue;
      a.push_back(ev[i]);
      b.push_back(std::fabs(ev[i]));
      q.push_back(ev[i] * ev[i]);
      if (!isna(sv2[i]) && sv2[i] > 0) sc2.push_back(std::fabs(ev[i]) / sv2[i]);
    }
    cn = static_cast<double>(a.size());
    me = rmean(a);
    mae = rmean(b);
    rmse = std::sqrt(rmean(q));
    mase = sc2.empty() ? NA : rmean(sc2);
  };
  for (std::size_t j = 0; j < nm; ++j) {
    std::vector<double> ea, sa;
    for (std::size_t k = 0; k < hh; ++k) {
      std::vector<double> ev(e.begin() + static_cast<long>((j * hh + k) * no), e.begin() + static_cast<long>((j * hh + k + 1) * no));
      double cn, me, mae, rmse, mase;
      score(ev, sc, cn, me, mae, rmse, mase);
      rm.push_back(ms[mt[j]]);
      rh.push_back(static_cast<double>(k + 1));
      rn.push_back(cn);
      rme.push_back(me);
      rmae.push_back(mae);
      rrmse.push_back(rmse);
      rmase.push_back(mase);
    }
    // as.vector(e[j, , ]): horizons vary fastest, then origins
    for (std::size_t o = 0; o < no; ++o) {
      for (std::size_t k = 0; k < hh; ++k) {
        ea.push_back(e[(j * hh + k) * no + o]);
        sa.push_back(sc[o]);
      }
    }
    double cn, me, mae, rmse, mase;
    score(ea, sa, cn, me, mae, rmse, mase);
    am.push_back(ms[mt[j]]);
    an.push_back(cn);
    ame.push_back(me);
    amae.push_back(mae);
    armse.push_back(rmse);
    amase.push_back(mase);
  }
  Val tab, all;
  put(tab, "mthd", vstrs(rm));
  put(tab, "h", col(rh));
  put(tab, "n", col(rn));
  put(tab, "me", col(rme));
  put(tab, "mae", col(rmae));
  put(tab, "rmse", col(rrmse));
  put(tab, "mase", col(rmase));
  put(all, "mthd", vstrs(am));
  put(all, "h", col(std::vector<double>(nm, NA)));
  put(all, "n", col(an));
  put(all, "me", col(ame));
  put(all, "mae", col(amae));
  put(all, "rmse", col(armse));
  put(all, "mase", col(amase));
  put(out, "tab", tab);
  put(out, "all", all);
  put(out, "orig", unbox(col(orig)));
  put(out, "per", vnum(m));
  return true;
}


// ---------------------------------------------------------------- trfx

// .trfnum(): numbers from 0 or missing (null).
inline bool trfnum(Ctx &c, const char *nm, std::vector<double> &x) {
  const Val &o = c[nm];
  Dv d;
  bool lg = false;
  const char *cl = jcls(o, lg);
  bool allna = o.t == Val::ARR;
  for (const Val &e : o.a) allna = allna && e.t == Val::NUL;
  if ((cl != nullptr && !(lg && allna)) || readd(o, d) != NUM || d.v.empty()) return ckstop(c, "`%s` must be numbers", nm);
  for (double v : d.v) {
    if (std::isinf(v) || (!std::isnan(v) && v < 0)) return ckstop(c, "`%s` must be finite numbers from 0", nm);
  }
  x = d.v;
  for (double &v : x) {
    if (std::isnan(v)) v = NA;
  }
  return true;
}

bool trfx(Ctx &c, Val &out) {
  Nv yr;
  CK(cknumd(c, "yrs", 1, yr, -HUGE_VAL, HUGE_VAL, true));
  const double yrs = yr[0];
  auto len1 = [&](std::size_t m, std::size_t n) {
    return m == n || ckstop(c, "every argument must have one value per row, %d", static_cast<int>(n));
  };
  if (c.has("tev")) {
    if (c.has("aadt") || c.has("len")) return ckstop(c, "give `tev` (intersections) or `aadt` and `len`, not both");
    std::vector<double> tev, n, mev, rt;
    CK(trfnum(c, "tev", tev));
    for (double v : tev) mev.push_back(v * yrs * 365 / 1e6);
    put(out, "tev", col(tev));
    put(out, "mev", col(mev));
    if (c.has("n")) {
      CK(trfnum(c, "n", n));
      CK(len1(n.size(), tev.size()));
      for (std::size_t i = 0; i < n.size(); ++i) rt.push_back(n[i] / mev[i]);
      put(out, "rate", col(rt));
    }
    return true;
  }
  if (!c.has("aadt") || !c.has("len")) return ckstop(c, "give `aadt` and `len` (sections) or `tev` (intersections)");
  std::vector<double> a, l;
  CK(trfnum(c, "aadt", a));
  const std::size_t n = a.size();
  CK(trfnum(c, "len", l));
  CK(len1(l.size(), n));
  Nv dy;
  CK(cknumd(c, "days", 365, dy, 1, 366));
  std::vector<double> dd(n, dy[0]);
  if (c.has("year")) {
    Nv y;
    CK(cknum(c, c["year"], "year", y, false, -HUGE_VAL, HUGE_VAL, false, true));
    CK(len1(y.n(), n));
    for (std::size_t i = 0; i < n; ++i) {
      const double v = y[i];
      const bool leap = (fmod2(v, 4) == 0 && fmod2(v, 100) != 0) || fmod2(v, 400) == 0;
      dd[i] = leap ? 366 : 365;
    }
  }
  std::vector<double> vkt(n), mv(n);
  for (std::size_t i = 0; i < n; ++i) {
    vkt[i] = nap(a[i] * l[i] * dd[i], a[i], l[i]);
    mv[i] = nap(vkt[i] / 1e6, vkt[i]);
  }
  put(out, "aadt", col(a));
  put(out, "len", col(l));
  put(out, "days", col(dd));
  put(out, "vkt", col(vkt));
  put(out, "mvkm", col(mv));
  const char *on[] = {"dhv", "dsplit", "trk", "sadt", "sawdt", "wadt", "n"};
  std::vector<double> ov[7];
  bool hv[7];
  for (int k = 0; k < 7; ++k) {
    hv[k] = c.has(on[k]);
    if (hv[k]) {
      CK(trfnum(c, on[k], ov[k]));
      CK(len1(ov[k].size(), n));
    }
  }
  auto mk = [&](auto f) {
    std::vector<double> r(n);
    // NA in a row's aadt (or the other column used) gives NA, as in R
    for (std::size_t i = 0; i < n; ++i) r[i] = nap(f(i), a[i], mv[i], hv[0] ? ov[0][i] : 0.0, hv[1] ? ov[1][i] : 0.0,
                                                   hv[2] ? ov[2][i] : 0.0, hv[3] ? ov[3][i] : 0.0, hv[4] ? ov[4][i] : 0.0,
                                                   hv[5] ? ov[5][i] : 0.0, hv[6] ? ov[6][i] : 0.0);
    return col(r);
  };
  if (hv[0]) put(out, "dhvv", mk([&](std::size_t i) { return ov[0][i] / 100 * a[i]; }));
  if (hv[0] && hv[1]) put(out, "ddhv", mk([&](std::size_t i) { return ov[0][i] / 100 * ov[1][i] / 100 * a[i]; }));
  if (hv[2]) put(out, "aadtt", mk([&](std::size_t i) { return a[i] * ov[2][i] / 100; }));
  if (hv[3]) put(out, "rsadt", mk([&](std::size_t i) { return ov[3][i] / a[i]; }));
  if (hv[4]) put(out, "rsawdt", mk([&](std::size_t i) { return ov[4][i] / a[i]; }));
  if (hv[5]) put(out, "rwadt", mk([&](std::size_t i) { return ov[5][i] / a[i]; }));
  if (hv[6]) put(out, "rate", mk([&](std::size_t i) { return ov[6][i] / (yrs * mv[i]); }));
  return true;
}

// --------------------------------------------------------------- crtrt

// Labels of an argument as .eblab() codes them: sorted levels, each row's.
inline bool labsof(Ctx &c, const char *nm, std::size_t n, std::vector<std::string> &g) {
  const Val &o = c[nm];
  const std::size_t m = o.t == Val::ARR ? o.a.size() : 1;
  if (m != n) return ckstop(c, "`%s` must have one label per value, %d", nm, static_cast<int>(n));
  g.assign(n, "");
  for (std::size_t i = 0; i < n; ++i) {
    const Val &e = o.t == Val::ARR ? o.a[i] : o;
    if (!lab(e, g[i])) return ckstop(c, "`%s` must be labels (numbers, text or a factor) with no missing values", nm);
  }
  return true;
}

inline std::vector<std::string> levs(std::vector<std::string> g) {
  std::sort(g.begin(), g.end(), [](const std::string &a, const std::string &b) { return std::strcmp(a.c_str(), b.c_str()) < 0; });
  g.erase(std::unique(g.begin(), g.end()), g.end());
  return g;
}

bool crtrt(Ctx &c, Val &out) {
  Nv n, ex;
  CK(cknum(c, c["n"], "n", n, false, 0));
  CK(cknum(c, c["expo"], "expo", ex, false, -HUGE_VAL, HUGE_VAL, true));
  const std::size_t m = n.n();
  if (ex.n() != m) return ckstop(c, "`expo` must have one value per value of `n`, %d", static_cast<int>(m));
  double lv = 0.95;
  CK(lvlarg(c, lv));
  if (lv <= 0.5) return ckstop(c, "`level` must be above 0.5: the critical rate is an upper limit above the average rate");
  double pp = clab_qnorm(lv);
  if (c.has("p")) {
    Nv q;
    CK(cknum(c, c["p"], "p", q, true, -HUGE_VAL, HUGE_VAL, true));
    pp = q[0];
  }
  std::vector<std::string> g(m, "all");
  if (c.has("grp")) CK(labsof(c, "grp", m, g));
  std::vector<double> ra(m), rc(m), r(m), ratio(m), rel(m);
  std::vector<std::string> gg = g;
  Val fl = varr();
  for (std::size_t i = 0; i < m; ++i) {
    double sn = 0, se = 0;
    for (std::size_t j = 0; j < m; ++j) {
      if (g[j] == g[i]) {
        sn += n[j];
        se += ex[j];
      }
    }
    ra[i] = sn / se;
    rc[i] = ra[i] + pp * std::sqrt(ra[i] / ex[i]) + 1 / (2 * ex[i]);
    r[i] = n[i] / ex[i];
    ratio[i] = r[i] / rc[i];
    rel[i] = r[i] / ra[i];
    fl.a.push_back(vbool(r[i] > rc[i]));
  }
  put(out, "grp", vstrs(gg));
  put(out, "n", col(n.v));
  put(out, "expo", col(ex.v));
  put(out, "rate", col(r));
  put(out, "ra", col(ra));
  put(out, "rc", col(rc));
  put(out, "flag", fl);
  put(out, "ratio", col(ratio));
  put(out, "rel", col(rel));
  return true;
}

// -------------------------------------------------------------- ebsafe

bool ebsafe(Ctx &c, Val &out) {
  Nv ob, pr, kk;
  CK(cknum(c, c["obs"], "obs", ob, false, 0));
  const std::size_t m = ob.n();
  CK(cknum(c, c["pred"], "pred", pr, false, -HUGE_VAL, HUGE_VAL, true));
  if (pr.n() != m) return ckstop(c, "`pred` must have one value per value of `obs`, %d", static_cast<int>(m));
  CK(cknum(c, c["k"], "k", kk, false, 0));
  if (kk.n() != 1 && kk.n() != m) return ckstop(c, "`k` must be one number or one per row, %d", static_cast<int>(m));
  std::vector<double> k(m);
  for (std::size_t i = 0; i < m; ++i) k[i] = kk.v[i % kk.n()];
  double lv = 0.95;
  CK(lvlarg(c, lv));
  std::vector<std::string> s(m);
  if (c.has("site")) {
    CK(labsof(c, "site", m, s));
  } else {
    s = seqlab(m);
  }
  std::vector<double> yr(m);
  if (c.has("year")) {
    Nv y;
    CK(cknum(c, c["year"], "year", y, false));
    if (y.n() != m) return ckstop(c, "`year` must have one value per row, %d", static_cast<int>(m));
    yr = y.v;
  } else {
    for (std::size_t i = 0; i < m; ++i) yr[i] = static_cast<double>(i + 1);
  }
  const bool ba = c.has("after");
  std::vector<char> af(m, 0);
  if (ba) {
    const Val &o = c["after"];
    bool ok = (o.t == Val::ARR && o.a.size() == m) || (o.t == Val::BOOL && m == 1);
    if (ok && o.t == Val::ARR) {
      for (std::size_t i = 0; i < m; ++i) {
        ok = ok && o.a[i].t == Val::BOOL;
        if (ok) af[i] = o.a[i].b;
      }
    } else if (ok) {
      af[0] = o.b;
    }
    if (!ok) return ckstop(c, "`after` must be TRUE or FALSE for each row, %d", static_cast<int>(m));
  }
  const std::vector<std::string> lev = levs(s);
  const char *nm[] = {"pred", "obs", "w", "eb", "var", "last", "vlast", "excess", "pa", "xa", "lam", "vlam"};
  std::vector<int> sc(m);
  for (std::size_t i = 0; i < m; ++i) sc[i] = static_cast<int>(std::find(lev.begin(), lev.end(), s[i]) - lev.begin());
  const ebk::Ebs r = ebk::ebsafe(sc, static_cast<int>(lev.size()), yr, af, ob.v, pr.v, k, ba);
  const char *u = r.at >= 0 ? lev[static_cast<std::size_t>(r.at)].c_str() : "";
  if (r.err == 1) return ckstop(c, "`k` must be the same on every row of site %s", u);
  if (r.err == 2) return ckstop(c, "site %s needs rows %s", u, r.bef ? "before" : "after");
  if (r.err == 3) return ckstop(c, "site %s has a year twice in one period", u);
  Val tab;
  put(tab, "site", vstrs(lev));
  for (int j = 0; j < (ba ? 12 : 8); ++j) put(tab, nm[j], col(r.col[j]));
  put(out, "tab", tab);
  if (ba) {
    if (r.err == 4) return ckstop(c, "no collisions were observed after: no index");
    const double th = r.th, sd = r.sd, lam = r.lam, v = r.v, pi = r.pi;
    const double z = clab_qnorm(1 - (1 - lv) / 2);
    put(out, "theta", vnum(th));
    put(out, "sd", vnum(sd));
    put(out, "lo", vnum(th - z * sd));
    put(out, "hi", vnum(th + z * sd));
    put(out, "chg", vnum(100 * (1 - th)));
    put(out, "lam", vnum(lam));
    put(out, "vlam", vnum(v));
    put(out, "pi", vnum(pi));
  }
  put(out, "level", vnum(lv));
  return true;
}

// --------------------------------------------------------------- trfgr

bool trfgr(Ctx &c, Val &out) {
  std::vector<double> a;
  CK(trfnum(c, "aadt", a));
  const std::size_t m = a.size();
  Nv y;
  CK(cknum(c, c["year"], "year", y, false, -HUGE_VAL, HUGE_VAL, false, true));
  if (y.n() != m) return ckstop(c, "`year` must have one value per volume, %d", static_cast<int>(m));
  std::vector<std::string> g(m, "all");
  if (c.has("grp")) CK(labsof(c, "grp", m, g));
  const bool hh = c.has("h");
  Nv h;
  if (hh) CK(cknum(c, c["h"], "h", h, false));
  double lv = 0.95;
  CK(lvlarg(c, lv));
  const std::vector<std::string> lev = levs(g);
  std::vector<std::string> fg;
  std::vector<double> cn, y0, y1, bb, se, gr, lo, hi, cagr, miss, fy, ff, fl, fh;
  for (const std::string &u : lev) {
    std::vector<std::size_t> i, ok;
    for (std::size_t r = 0; r < m; ++r) {
      if (g[r] == u) i.push_back(r);
    }
    for (std::size_t p = 0; p < i.size(); ++p) {
      for (std::size_t q = 0; q < p; ++q) {
        if (y[i[p]] == y[i[q]]) return ckstop(c, "station %s has a year twice", u.c_str());
      }
    }
    for (std::size_t r : i) {
      if (!isna(a[r]) && a[r] > 0) ok.push_back(r);
    }
    std::stable_sort(ok.begin(), ok.end(), [&](std::size_t p, std::size_t q) { return y[p] < y[q]; });
    const std::size_t n = ok.size();
    double v[9] = {NA, NA, NA, NA, NA, NA, NA, NA, NA};
    if (n >= 2) {
      std::vector<double> t, z;
      for (std::size_t r : ok) {
        t.push_back(y[r]);
        z.push_back(std::log(a[r]));
      }
      const double tb = rmean(t), zb = rmean(z);
      double stt = 0, stz = 0;
      for (std::size_t r = 0; r < n; ++r) {
        stt += (t[r] - tb) * (t[r] - tb);
        stz += (t[r] - tb) * (z[r] - zb);
      }
      const double b = stz / stt, a0 = zb - b * tb;
      v[0] = t[0];
      v[1] = t[n - 1];
      v[2] = b;
      v[4] = std::exp(b) - 1;
      v[7] = std::pow(a[ok[n - 1]] / a[ok[0]], 1 / (t[n - 1] - t[0])) - 1;
      double s = NA, q = NA;
      if (n >= 3) {
        double ss = 0;
        for (std::size_t r = 0; r < n; ++r) {
          const double e = z[r] - a0 - b * t[r];
          ss += e * e;
        }
        s = std::sqrt(ss / static_cast<double>(n - 2));
        q = clab_qt(1 - (1 - lv) / 2, static_cast<double>(n - 2), 1);
        v[3] = s / std::sqrt(stt);
        v[5] = std::exp(b - q * v[3]) - 1;
        v[6] = std::exp(b + q * v[3]) - 1;
      }
      if (hh) {
        for (double hv : h.v) {
          const double f = a0 + b * hv;
          const double e = n >= 3 ? q * s * std::sqrt(1 + 1.0 / static_cast<double>(n) + (hv - tb) * (hv - tb) / stt) : NA;
          fg.push_back(u);
          fy.push_back(hv);
          ff.push_back(std::exp(f));
          fl.push_back(n >= 3 ? std::exp(f - e) : NA);
          fh.push_back(n >= 3 ? std::exp(f + e) : NA);
        }
      }
    }
    cn.push_back(static_cast<double>(n));
    y0.push_back(v[0]);
    y1.push_back(v[1]);
    bb.push_back(v[2]);
    se.push_back(v[3]);
    gr.push_back(v[4]);
    lo.push_back(v[5]);
    hi.push_back(v[6]);
    cagr.push_back(v[7]);
    miss.push_back(static_cast<double>(i.size() - n));
  }
  Val tab;
  put(tab, "grp", vstrs(lev));
  put(tab, "n", col(cn));
  put(tab, "y0", col(y0));
  put(tab, "y1", col(y1));
  put(tab, "b", col(bb));
  put(tab, "se", col(se));
  put(tab, "gr", col(gr));
  put(tab, "lo", col(lo));
  put(tab, "hi", col(hi));
  put(tab, "cagr", col(cagr));
  put(tab, "miss", col(miss));
  put(out, "tab", tab);
  Val dat;
  put(dat, "grp", vstrs(g));
  put(dat, "year", col(y.v));
  put(dat, "aadt", col(a));
  put(out, "dat", dat);
  if (hh) {
    Val fc;
    put(fc, "grp", vstrs(fg));
    put(fc, "year", col(fy));
    put(fc, "fit", col(ff));
    put(fc, "lo", col(fl));
    put(fc, "hi", col(fh));
    put(out, "fc", fc);
  }
  put(out, "level", vnum(lv));
  return true;
}

// -------------------------------------------------------------- ptintv

bool ptintv(Ctx &c, Val &out) {
  Nv mi, sp, fu, wc, sl, v;
  CK(cknum(c, c["miles"], "miles", mi, false, -HUGE_VAL, HUGE_VAL, true));
  CK(cknum(c, c["speed"], "speed", sp, false, -HUGE_VAL, HUGE_VAL, true));
  CK(numvd(c, "fu", 1, fu, 0, 1));
  if (anyzero(fu)) return ckstop(c, "`fu` must be positive");
  if (c.has("units") == c.has("pi")) return ckstop(c, "give `units` (for the interval) or `pi` (for the units)");
  CK(numvd(c, "wc", 168, wc, 0, 168));
  CK(numvd(c, "slen", 8, sl, 0, 24));
  if (anyzero(wc)) return ckstop(c, "`wc` must be positive");
  if (anyzero(sl)) return ckstop(c, "`slen` must be positive");
  const bool hp = c.has("pi");
  CK(cknum(c, c[hp ? "pi" : "units"], hp ? "pi" : "units", v, false, -HUGE_VAL, HUGE_VAL, true));
  std::size_t n = 0;
  CK(recyc(c, {&mi.v, &sp.v, &fu.v, &v.v, &wc.v, &sl.v}, n));
  std::vector<double> r(n), npp(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (!hp) {
      r[i] = mi.v[i] / (v.v[i] * sp.v[i] * fu.v[i]);
    } else {
      r[i] = mi.v[i] * wc.v[i] / (sp.v[i] * fu.v[i] * v.v[i] * 168);
      npp[i] = r[i] * 24 / sl.v[i];
    }
  }
  put(out, "miles", col(mi.v));
  put(out, "speed", col(sp.v));
  put(out, "fu", col(fu.v));
  if (!hp) {
    put(out, "units", col(v.v));
    put(out, "pi", col(r));
  } else {
    put(out, "pi", col(v.v));
    put(out, "units", col(r));
    put(out, "npp", col(npp));
  }
  return true;
}

// -------------------------------------------------------------- erlpri

bool erlpri(Ctx &c, Val &out) {
  std::vector<std::string> nm = keys(c["lam"]);
  Nv l, mu, cc;
  CK(cknum(c, c["lam"], "lam", l, false, 0));
  double sl = 0;
  for (double x : l.v) sl += x;
  if (sl == 0) return ckstop(c, "`lam` must have a positive total");
  CK(cknum(c, c["mu"], "mu", mu, true, -HUGE_VAL, HUGE_VAL, true));
  CK(cknum(c, c["c"], "c", cc, true, 1, HUGE_VAL, false, true));
  const double m = mu[0], s = cc[0], a = sl / m;
  if (a >= s) return ckstop(c, "the load `sum(lam) / mu` = %s is not below `c` = %s", rfmt(a).c_str(), rfmt(s).c_str());
  const double pw = erl1(sl, m, s, 0, 0)[1];
  std::vector<double> sg, wq;
  double cs = 0, s0 = 0;
  for (double x : l.v) {
    cs += x;
    const double g = cs / (s * m);
    sg.push_back(g);
    wq.push_back(pw / (s * m * (1 - s0) * (1 - g)));
    s0 = g;
  }
  Val tab;
  put(tab, "cls", vstrs(!nm.empty() ? nm : seqlab(l.n())));
  put(tab, "lam", col(l.v));
  put(tab, "sig", col(sg));
  put(tab, "wq", col(wq));
  put(out, "tab", tab);
  put(out, "pw", vnum(pw));
  put(out, "wfcfs", vnum(pw / (s * m - sl)));
  return true;
}

// --------------------------------------------------------------- enfal

bool enfal(Ctx &c, Val &out) {
  std::vector<std::string> nm = keys(c["w"]);
  Nv w, tt, mn;
  CK(cknum(c, c["w"], "w", w, false, 0));
  double sw = 0;
  for (double x : w.v) sw += x;
  if (sw == 0) return ckstop(c, "`w` must have a positive total");
  CK(cknum(c, c["total"], "total", tt, true, 0, HUGE_VAL, false, true));
  if (c.has("min")) {
    CK(cknum(c, c["min"], "min", mn, false, 0, HUGE_VAL, false, true));
  } else {
    mn.v.assign(1, 0.0);
  }
  const std::size_t n = w.n();
  if (mn.n() != 1 && mn.n() != n) return ckstop(c, "`min` must be one number or one per site, %d", static_cast<int>(n));
  std::vector<double> f(n);
  double sf = 0;
  for (std::size_t i = 0; i < n; ++i) {
    f[i] = mn.v[i % mn.n()];
    sf += f[i];
  }
  if (sf > tt[0]) return ckstop(c, "the floors sum to more than `total`");
  const double h = tt[0] - sf;
  std::vector<double> q(n), b(n), rem(n), add(n, 0.0), sh(n), ex(n), in(n);
  double sb = 0;
  for (std::size_t i = 0; i < n; ++i) {
    q[i] = h * w[i] / sw;
    b[i] = std::floor(q[i] + 1e-9);
    sb += b[i];
    rem[i] = q[i] - b[i];
  }
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) { return rem[x] > rem[y]; });
  const double left = h - sb;
  for (std::size_t i = 0; i < n && static_cast<double>(i) < left; ++i) add[o[i]] = 1;
  for (std::size_t i = 0; i < n; ++i) {
    sh[i] = w[i] / sw;
    ex[i] = f[i] + q[i];
    in[i] = f[i] + b[i] + add[i];
  }
  put(out, "site", vstrs(!nm.empty() ? nm : seqlab(n)));
  put(out, "w", col(w.v));
  put(out, "share", col(sh));
  put(out, "exact", col(ex));
  put(out, "int", col(in));
  return true;
}

// --------------------------------------------------------------- mtord

bool mtord(Ctx &c, Val &out) {
  // text: the file's contents (a string, its lines or its bytes), for a
  // build with no file system (WebAssembly); exactly one of file and text
  if (c.has("file") == c.has("text")) return ckstop(c, "give exactly one of `file` and `text`");
  std::string txt;
  if (c.has("text")) {
    const char *bad = "`text` must be the file's text, its lines or its bytes";
    const Val &tv = c["text"];
    if (tv.t == Val::STR) {
      txt = tv.s;
    } else if (tv.t == Val::ARR && !tv.a.empty() && tv.a[0].t == Val::STR) {
      for (std::size_t i = 0; i < tv.a.size(); ++i) {
        if (tv.a[i].t != Val::STR) return ckstop(c, "%s", bad);
        txt += tv.a[i].s;
        if (i + 1 < tv.a.size()) txt += '\n';
      }
    } else if (tv.t == Val::ARR) {
      for (const Val &e : tv.a) {
        if (e.t != Val::NUM || !(e.n >= 0 && e.n <= 255) || e.n != static_cast<double>(static_cast<int>(e.n))) {
          return ckstop(c, "%s", bad);
        }
        txt += static_cast<char>(static_cast<unsigned char>(static_cast<int>(e.n)));
      }
    } else {
      return ckstop(c, "%s", bad);
    }
  } else {
    const Val &fo = c["file"];
    const Val *fe = fo.t == Val::ARR && fo.a.size() == 1 ? &fo.a[0] : &fo;
    std::string path = fe->t == Val::STR ? fe->s : "";
    std::ifstream in(path, std::ios::binary);
    if (fe->t != Val::STR || !in) return ckstop(c, "`file` must be the path of a file that exists");
    txt.assign((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  }
  clab_csv::Csv r;
  clab_csv::csv(txt.data(), txt.data() + txt.size(), r);
  if (r.code != 0) return ckstop(c, "`file` is not a CSV file this reader can read (line %ld)", r.line);
  const char *cols[] = {"LHRS", "Offset", "Year", "Hwy No", "Hwy No Suffix", "Hwy. Type", "Description", "Station #",
                        "Region", "Length", "Conn. Link Length", "Secondary Description", "PDCS #", "Pattern Type",
                        "DHV %", "Design Hr. Dir Split %", "Design Hr. Dir Split Higher Volume Direction", "AADT",
                        "SADT", "SAWDT", "WADT", "Truck %", "Truck AADTT", "Alpha Code", "Count Code"};
  const char *nms[] = {"lhrs", "offset", "year", "hwy", "sfx", "htype", "desc", "stn", "region", "len", "cllen",
                       "desc2", "pdcs", "ptype", "dhv", "dsplit", "ddir", "aadt", "sadt", "sawdt", "wadt", "trk",
                       "aadtt", "alpha", "count"};
  const bool num[] = {true, true, true, false, false, false, false, false, false, true, true, false, false,
                      false, true, true, false, true, true, true, true, true, true, false, true};
  std::vector<int> ix(25, -1);
  for (int k = 0; k < 25; ++k) {
    for (std::size_t j = 0; j < r.hdr.size(); ++j) {
      if (r.hdr[j] == cols[k]) ix[static_cast<std::size_t>(k)] = static_cast<int>(j);
    }
    if (ix[static_cast<std::size_t>(k)] < 0) return ckstop(c, "the file has no column %s", cols[k]);
  }
  const std::size_t nr = r.rows();
  std::vector<std::vector<double>> nv(25);
  std::vector<std::vector<std::string>> sv(25);
  for (int k = 0; k < 25; ++k) {
    const clab_csv::Col &cv = r.col[static_cast<std::size_t>(ix[static_cast<std::size_t>(k)])];
    for (std::size_t i = 1; i <= nr; ++i) {
      std::string v = cv.str(i - 1);
      if (!num[k]) {
        sv[static_cast<std::size_t>(k)].push_back(v);
        continue;
      }
      std::string s2;
      for (char ch : v) {
        if (ch != ',') s2 += ch;
      }
      std::string up = s2;
      for (char &ch : up) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
      double x = NA;
      if (!(s2.empty() || up == "N/A")) {
        char *e = nullptr;
        x = std::strtod(s2.c_str(), &e);
        if (*e != 0) return ckstop(c, "column %s, data line %d: %s is not a number", cols[k], static_cast<int>(i), v.c_str());
      }
      nv[static_cast<std::size_t>(k)].push_back(x);
    }
  }
  bool keep9 = false;
  if (c.has("keep9999")) {
    const Val &o = c["keep9999"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    keep9 = e->t == Val::BOOL && e->b;
  }
  std::vector<std::size_t> rows;
  double n9 = 0;
  for (std::size_t i = 0; i < nr; ++i) {
    const double yv = nv[2][i];
    const bool is9 = !isna(yv) && yv == 9999;
    n9 += is9 ? 1 : 0;
    if (keep9 || !is9) rows.push_back(i);
  }
  std::vector<std::string> key;
  Val cnt = varr();
  for (std::size_t i : rows) {
    char b[64];
    std::snprintf(b, sizeof b, "%.3f", nv[1][i]);
    key.push_back(rfmt(nv[0][i]) + "+" + b);
    const double cc = nv[24][i];
    cnt.a.push_back(vbool(!isna(cc) && (cc == 4 || cc == 5 || cc == 8 || cc == 9)));
  }
  // keys holding more than one section: the station number appended,
  // then #1, #2 in file order where a year still repeats
  auto yk = [&](std::size_t j) { return key[j] + " " + rfmt(nv[2][rows[j]]); };
  std::map<std::string, int> seen;
  for (std::size_t j = 0; j < rows.size(); ++j) seen[yk(j)] += 1;
  double nd = 0;
  std::map<std::string, bool> badk;
  for (std::size_t j = 0; j < rows.size(); ++j) {
    if (seen[yk(j)] > 1) {
      nd += 1;
      badk[key[j]] = true;
    }
  }
  if (nd > 0) {
    for (std::size_t j = 0; j < rows.size(); ++j) {
      if (badk.count(key[j])) key[j] += "/" + sv[7][rows[j]];
    }
    std::map<std::string, int> s2, n2;
    for (std::size_t j = 0; j < rows.size(); ++j) s2[yk(j)] += 1;
    for (std::size_t j = 0; j < rows.size(); ++j) {
      const std::string u = yk(j);
      if (s2[u] > 1) key[j] += "#" + std::to_string(++n2[u]);
    }
    char wb[256];
    std::snprintf(wb, sizeof wb,
                  "mtord: %d LHRS key(s) hold more than one section (%d rows with a repeated year): their keys carry the "
                  "station number",
                  static_cast<int>(badk.size()), static_cast<int>(nd));
    c.warn.push_back(wb);
  }
  Val tab;
  put(tab, "key", vstrs(key));
  for (int k = 0; k < 25; ++k) {
    if (num[k]) {
      std::vector<double> x;
      for (std::size_t i : rows) x.push_back(nv[static_cast<std::size_t>(k)][i]);
      put(tab, nms[k], col(x));
    } else {
      std::vector<std::string> x;
      for (std::size_t i : rows) x.push_back(sv[static_cast<std::size_t>(k)][i]);
      put(tab, nms[k], vstrs(x));
    }
  }
  put(tab, "counted", cnt);
  put(out, "tab", tab);
  put(out, "nread", vnum(static_cast<double>(nr)));
  put(out, "n9999", vnum(n9));
  put(out, "ndup", vnum(nd));
  double nna = 0;
  std::vector<double> yrs;
  for (std::size_t i : rows) {
    nna += isna(nv[17][i]) ? 1 : 0;
    if (!isna(nv[2][i]) && nv[2][i] != 9999) yrs.push_back(nv[2][i]);
  }
  put(out, "nna", vnum(nna));
  std::sort(yrs.begin(), yrs.end());
  std::vector<double> gaps;
  for (std::size_t i = 1; i < yrs.size(); ++i) {
    for (double y = yrs[i - 1] + 1; y < yrs[i]; y += 1) gaps.push_back(y);
  }
  put(out, "gaps", unbox(col(gaps)));
  return true;
}

}  // namespace op
