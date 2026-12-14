# crimlab <img src="man/figures/logo.png" align="right" height="139" alt="crimlab hex logo" />

<div align="center">

[![Website](https://img.shields.io/badge/website-crimlab.dev-b8432a)](https://crimlab.dev/)
[![check](https://github.com/rootcoder007/crimlab/actions/workflows/check.yml/badge.svg)](https://github.com/rootcoder007/crimlab/actions/workflows/check.yml)
[![coverage](https://github.com/rootcoder007/crimlab/actions/workflows/coverage.yml/badge.svg)](https://github.com/rootcoder007/crimlab/actions/workflows/coverage.yml)
[![srr](https://github.com/rootcoder007/crimlab/actions/workflows/srr.yml/badge.svg)](https://github.com/rootcoder007/crimlab/actions/workflows/srr.yml)
[![pkgdown](https://github.com/rootcoder007/crimlab/actions/workflows/pkgdown.yml/badge.svg)](https://github.com/rootcoder007/crimlab/actions/workflows/pkgdown.yml)
[![OpenSSF Best Practices](https://www.bestpractices.dev/projects/16873/badge)](https://www.bestpractices.dev/projects/16873)
[![Release](https://img.shields.io/github/v/release/rootcoder007/crimlab?label=release&color=2ea44f)](https://github.com/rootcoder007/crimlab/releases/latest)
[![PyPI](https://img.shields.io/pypi/v/crimlab?label=PyPI&color=3775a9)](https://pypi.org/project/crimlab/)
[![npm](https://img.shields.io/npm/v/crimlab?label=npm&color=cb3837)](https://www.npmjs.com/package/crimlab)
[![crates.io](https://img.shields.io/crates/v/crimlab?label=crates.io&color=f0b400)](https://docs.rs/crimlab/latest/crimlab/)
[![Maven Central](https://img.shields.io/maven-central/v/io.github.rootcoder007/crimlab?label=Maven%20Central&color=6f42c1)](https://central.sonatype.com/artifact/io.github.rootcoder007/crimlab)
[![Go Reference](https://pkg.go.dev/badge/github.com/rootcoder007/crimlab/bindings/go.svg)](https://pkg.go.dev/github.com/rootcoder007/crimlab/bindings/go)
[![COPR](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fcopr.fedorainfracloud.org%2Fapi_3%2Fpackage%2F%3Fownername%3Drootcoder007%26projectname%3Dcrimlab%26packagename%3Dcrimlab%26with_latest_build%3Dtrue&query=%24.builds.latest.state&label=COPR%20build&color=2ea44f)](https://copr.fedorainfracloud.org/coprs/rootcoder007/crimlab/)
[![OBS](https://build.opensuse.org/projects/home:rootcoder007/packages/crimlab/badge.svg?type=default)](https://build.opensuse.org/package/show/home:rootcoder007/crimlab)
[![r-universe](https://rootcoder007.r-universe.dev/badges/crimlab)](https://rootcoder007.r-universe.dev/crimlab)

<div align="center">

**English** · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

</div>

</div>

Estimators, tests and checks for data from police services, courts,
prisons, victimisation surveys and forensic laboratories. The
computations run in a compiled C++17 core with a plain C interface
(`src/crimlab.h`); the R functions check their arguments and call it.
Where an identity or a bound has a machine-checked proof in Lean,
`proof()` names the theorem.

![crimlab in one minute: a veil-of-darkness table, a reported odds ratio checked against every labelling of its table, a clearance paradox, a categorical audit, a cross-table with an interval for its association, placement volatility, a posterior from a likelihood ratio, hot spots, spatial autocorrelation, the command-line program, and the theorems behind a function](man/figures/demo.svg)

Use it to test a stop record for disparity, weigh DNA and score-based
evidence, evaluate a policy or a trial, audit a risk score, estimate
victimisation from the NCVS, and describe sentences, careers, custody and
crime places. `vignette("crimlab")` walks through a few of the families
(disparities, forensics, policing, corrections, networks, places, risk
tools, presets, Indigenous health, plots and proofs); the other guides,
on the website, take each family in turn.

## Input data

Most functions work on summary data; others take records (one row per
person, case, incident, transaction or interview):

* counts by group: stops, searches, uses of force, offences recorded and
  cleared, residents, offenders and victims;
* individual outcomes coded 0 or 1, with a group or a decision for each
  person: release, sentence, reconviction;
* allele frequencies and genotypes at one or more loci;
* likelihood ratios from validation comparisons whose source is known;
* networks as edge lists of labels (who offended with whom, who passed
  what to whom), or incident tables that list the offenders of each
  incident;
* point locations of incidents, planar or longitude and latitude (vectors,
  tables or sf points), with times, weights or counts by area;
* risk scores with outcomes and groups, trace-evidence measurements,
  event time windows, reported figures, matched-pair differences and
  counts over time.

## Scope

Each guide takes one family of functions, shown with their examples and
plots; `vignette("crimlab")` is the walk-through. Below, each guide with
the first functions it shows.
* Disparities, benchmarks and checks of a reported number: tests of
  disparity in stops and outcomes, and checks that a published ratio or
  table says what it is taken to say (`vodtst()`, `orrisk()`, `outtst()`,
  `thrtst()`, `ibench()` and 6 more).
* Forensic evidence and forensic accounting: likelihood ratios for forensic
  comparisons, how well a system that reports them is calibrated, the plots
  that show it, and the tests of financial statements and ledgers (`gtmp()`,
  `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` and 55 more).
* Forensic statistics: the methods of the *Handbook of
  Forensic Statistics* (Banks, Kafadar, Kaye and Tackett, eds., 2020, CRC),
  in the order of its chapters, as crimlab computes them (`smlci()`,
  `bbxerr()`, `rndtst()`, `lrdec()`, `scrlr()` and 6 more).
* Eyewitness identification, toxicology and taphonomy: lineup performance,
  calibration of a toxicology method, post-mortem redistribution and the
  time since death, and alcohol and drug use (`lnroc()`, `lnsize()`,
  `txcal()`, `lodimp()`, `pmrrat()` and 10 more).
* Policing, police-reported crime and deterrence: clearance rates, exposure
  bounds, crime severity and reporting, and how inspection or arrest risk
  deters (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` and 8
  more).
* Queues, staffing and patrol allocation: how many call-takers, dispatchers
  and patrol officers a demand curve needs (`erlq()`, `erlstf()`,
  `erlpri()`, `ptstaf()`, `shmin()` and 2 more).
* Road safety: exposure, screening and before-after: traffic enforcement and
  road-safety analysis as in the AASHTO *Highway Safety Manual* (1st ed.,
  2010) (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`, `nbreg()` and 3 more).
* Corrections, custody and court flow: incapacitation, bounds on sentence
  effects, stock and flow in custody and court backlogs, and segregation
  against the Mandela Rules (`incap()`, `incapr()`, `sellab()`, `losbnd()`,
  `sntbnd()` and 12 more).
* Placement volatility and alert complexity: how often a person in custody
  is moved within a year, how many alerts a record carries, and what follows
  from both (`plcvol()`, `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` and 3
  more).
* Mixed models: a random intercept for a continuous outcome, beside the
  count and binary ones (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Courts, sentencing and the life course: judge-leniency designs, sentencing
  models, the age-crime curve, cumulative risk and the justice pipeline
  (`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()` and 21 more).
* Networks of co-offending: building a co-offending network and measuring
  who is central in it (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`,
  `ntevc()` and 6 more).
* Spatial geometry and centrography: distances, projections, centres,
  ellipses and the other geometry that spatial analysis of crime starts from
  (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` and 29 more).
* Point geometry and maps: coordinates written as WKT, and the map
  specification drawn as one self-contained HTML file that opens with no
  network at all (`ptwkt()`, `svgmap()`, `lfspec()`).
* Spatial crime analysis: hot spots, clusters and near repeats: hot spots,
  clustering, scan statistics, near-repeat tests and surfaces of crime
  density (`knxnr()`, `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()` and 33
  more).
* CrimeStat-style spatial analysis: the routines of Levine's *CrimeStat IV*
  manual (version 4.02, National Institute of Justice), chapter by chapter,
  on one simulated incident pattern (`cgstat()`, `gmoran()`, `nnidx()`,
  `fzmode()`, `nnhclu()` and 5 more).
* Geostatistics and spatial epidemiology: variograms and kriging, and
  area-level models of rates with spatial dependence (`vgemp()`, `vgfit()`,
  `okrge()`, `bkrig()`, `krigcv()` and 19 more).
* Risk tools and predictive policing: fairness of a risk score across
  groups, its calibration, and audits of a predictive-policing rule
  (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` and 32 more).
* Risk forecasts with statistical learning: forecasting a binary outcome
  (failure on release) from criminal-history predictors with the procedures
  of Berk (2016) (`cartr()`, `rfcls()`, `cnftab()`, `sgbst()`, `xpimp()` and
  1 more).
* Counts, rates, concentration and published tables: count regression,
  standardised rates, cross-tables, concentration of crime, the dark figure,
  and tables published in bands (`cntreg()`, `grprr()`, `dastd()`,
  `sirex()`, `ctabx()` and 11 more).
* Change tables, drift between releases and region maps: year-over-year
  tables in several formats, tests that a new release of data still looks
  like the last, and checks of a region map (`yoysmry()`, `yoywr()`,
  `drftks()`, `drftpsi()`, `drftchisq()` and 4 more).
* Describing a table and keeping its categories whole: profiles of a data
  frame, frequency and correlation tables, and guards against categories
  that change silently (`profcols()`, `inlhist()`, `freqtbl()`, `cortbl()`,
  `topcors()` and 20 more).
* Learners, presets and data larger than memory: penalised regression and
  forests written in the package, checks before a model is fitted, and
  summaries of data read in one pass (`enpath()`, `lgtreg()`, `rfor()`,
  `suplrn()`, `cartr()` and 31 more).
* Causal estimates and regression discontinuity: double machine learning,
  balance, sensitivity of an estimate to what was not measured, and
  regression discontinuity (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`,
  `evlx()` and 22 more).
* Experiments and policy evaluation: randomisation, power, falsification
  tests, difference-in-differences, event studies and synthetic controls
  (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` and 16 more).
* Events in time: contagion, trends and operations: self-exciting processes,
  trends, change points, survival, forecasts and the other methods for
  events in time (`hwkfit()`, `hwkres()`, `hwksim()`, `trndrr()`, `stpcp()`
  and 29 more).
* Tables from outside: the eleven columns of a crimedata table read into the
  package's own form, with any missing column named in the error
  (`crimesch()`, `clncolnms()`).
* Surveys and summary statistics: survey estimates with their design, and
  the summary statistics the rest of the package is built on (`svymx()`,
  `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` and 21 more).
* Indigenous health and wellbeing: tables of First Nations, Inuit and Métis
  health and wellbeing (`sctidy()`, `scests()`, `qltyrcd()`, `limfrom()`,
  `indgap()` and 21 more).
* Air pollution and the footprint of a computation: dispersion of a
  pollutant, the health burden attributed to it, and the energy and carbon
  cost of running an analysis (`plmfld()`, `attrfrac()`, `mortdisp()`,
  `polbrdn()`, `polbrdarea()` and 6 more).
* Environmental exposure and crime: designs that estimate the effect of an
  environmental exposure on crime (`ppmlfe()`, `ivfe()`, `ppmlcf()`,
  `expgmm()`, `windiv()` and 19 more).
* Environmental crime, panels and search and rescue: panel models and tests
  used for environmental crime, and the search theory behind a
  search-and-rescue plan (`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`,
  `wsctst()` and 3 more).
* Scaling and ideal points: agreement scores and the scaling methods that
  place voters, judges or items on a line or in a plane (`votagr()`,
  `amscal()`, `bbscal()`, `optcls()`, `ordocl()` and 58 more).
* Multidimensional scaling and its uncertainty: classical, metric and
  ordinal scaling, Procrustes comparison, individual differences and
  bootstrap uncertainty (`procrs()`, `indscl()`, `scboot()`).
* Police oversight reports and open data: reading the text of police
  oversight reports into fields, and loading tables of the project's open
  data service (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()`
  and 8 more).
* Shoeprints, images and voice comparison: shoeprint and image comparison,
  and the likelihood ratios of forensic voice comparison (`pngrd()`,
  `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` and 11 more).
* Police operations, traffic and crash models: operations and traffic data
  of a police service, road safety screening and the models of crash counts
  and severity (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` and
  46 more).
* Plot helpers, proofs and the rest: the plot helpers shared by the package,
  the theorems behind a function, and the functions no other guide holds
  (`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## Algorithms

Every method here is a published one, cited on its help page. What the
package adds is one careful implementation of each: arguments are checked
in R and again in the compiled kernels, quantities that overflow or cancel
in the obvious formula are computed in a stable form, and most functions
rest on identities or bounds proved in Lean, which `proof()` names.

## Speed

`dev/bench.R` times each function against every other package found that
computes the same quantity, on fixed seeded inputs and at sizes met in
practice, after checking that the two give the same values;
`dev/bench-net.R` does the same for the network functions. The search for
those packages, with the reason each candidate does or does not compute the
same quantity, is [inst/bench/counterparts.csv](inst/bench/counterparts.csv)
(written by `dev/cpart.R`). Where no package computes a quantity, the
function is timed against rmorie or a base-R implementation of the formula.
The
tables, with the machine, its load during each run and the spread over
three runs, are [inst/bench/bench.md](inst/bench/bench.md) (and
`bench.csv`) and `inst/bench/net.csv`. The lists below are written by the
same scripts from those tables. The spatial functions and the learners
have speed tables of their own, `inst/bench/sp.csv` (`dev/bench-sp.R`) and
`inst/bench/dml.csv`; the three name their columns alike.

<!-- bench start: written by dev/bench.R -->
Faster, by at least a tenth, than every other package found that computes the same quantity, at every size timed: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Not faster than another package at some size timed: `kinidx()`, `patidx()`, `lrcal()`.

No other package found that computes the same quantity, so no claim of speed against the field: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. Of these, compared with rmorie: faster at every size timed: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; not faster at some size: `incap()`. Compared with a base-R implementation of the formula: faster at every size timed: `dbsrch()`, `proof()`; not faster at some size: `lrpost()`, `tipplt()`.
<!-- bench end -->

<!-- netbench start: written by dev/bench-net.R -->
Networks, against igraph, sna, tnet and netmem: faster, by at least a tenth, than every package that computes the same measure, at every size timed, counting only the measure on a graph the other package has already built: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Not faster at some size by that count: `ntdeg()`, `ntbtw()`, `ntcore()`; of these, counting the building of the other package's graph from the same labels, which crimlab's time includes, faster at every size: `ntcore()`. No other package found: `ntchg()`.
<!-- netbench end -->

## Life cycle

Experimental: function names, arguments and results may change before
version 1.0. `NEWS.md` records each change.

## Installation

```bash
Rscript -e 'install.packages("crimlab",
  repos = "https://rootcoder007.r-universe.dev")'                     # R
pip install crimlab                                                   # Python
brew install rootcoder007/crimlab/crimlab                             # macOS/Linux
curl -fsSL https://github.com/rootcoder007/crimlab/releases/latest/download/install.sh | sh
sudo dnf copr enable rootcoder007/crimlab && sudo dnf install crimlab # Fedora, EPEL
docker run --rm ghcr.io/rootcoder007/crimlab crimlab -l               # container (Wolfi)
npm install crimlab                                                   # JavaScript (WebAssembly)
cargo add crimlab                                                     # Rust
go get github.com/rootcoder007/crimlab/bindings/go@latest             # Go
```

```powershell
irm https://github.com/rootcoder007/crimlab/releases/latest/download/install.ps1 | iex   # Windows
scoop bucket add crimlab https://github.com/rootcoder007/scoop-crimlab                   # Windows, Scoop
scoop install crimlab/crimlab
```

To update the command later, run `crimlab update`: it upgrades a Homebrew
copy with brew, names the package manager that owns any other packaged copy,
and replaces a copy the install scripts made with the newest release, checked
against its signed `SHA256SUMS`. When GitHub cannot be reached, the release
files are also served at `https://crimlab.dev/rel` (a daily copy
of the latest release); `CRIMLAB_BASE=https://crimlab.dev/rel`
points the install scripts there.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu and openSUSE: the [openSUSE Build Service repositories](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (commands on `crimlab.dev`).

The R package needs a C++17 compiler and no R package beyond those that ship
with R.

C and C++ programs link the same kernels directly — see
[Using it from C and C++](#using-it-from-c-and-c) below.

## Using it from C and C++

R is one front end to the kernels, not a requirement for them. Every statistic
is a plain C function in `src/crimlab.h` — no exceptions cross the boundary, no
memory is allocated on your behalf, and nothing in it knows about R. The
command-line program and the R package both call the same functions.

Two ways to consume it:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Either needs the library built and installed once:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` does the same job without CMake and is what the
distribution packages use. Both install `crimlab.h` under `include/crimlab/`,
so the include line is `#include <crimlab.h>`.

A complete program, checked against the installed library:

```c
#include <stdio.h>
#include <crimlab.h>

int main(void) {
  double a = 0, b = 0;
  /* odds ratio 2, overall rate 0.3, exposed share 0.4: the risks among the
     exposed and the unexposed, written into memory the caller owns */
  int rc = clab_orrisk(2.0, 0.3, 0.4, &a, &b);
  if (rc != CLAB_OK) {
    fprintf(stderr, "clab_orrisk: %s\n", clab_strerror(rc));
    return 1;
  }
  printf("exposed %.6f, unexposed %.6f\n", a, b);
  return 0;
}
```

Three properties of the interface, all of which the header states and the test
in `tests/` exercises:

- **Return codes, not exceptions.** `CLAB_OK` and `CLAB_EARG`, `CLAB_EDOM`,
  `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` gives the words. A bad
  argument is a value you check, never a longjmp or a throw.
- **The caller owns every array.** Inputs are pointers you pass, outputs are
  pointers you allocate. The library allocates nothing you have to free.
- **Interrupts are yours.** `clab_onintr(f, ev)` takes a predicate that long
  loops poll, which is how R's Ctrl-C reaches a resampling kernel. A C or C++
  host passes its own, or NULL to never stop.

`clab_jrun(name, json)` is the other entry point: the whole command-line surface
as one call, declared in `jrun.h` beside it, returning a JSON answer. Use it
when you want `crimlab`'s argument handling and its presets; use the `clab_*`
functions when you want the numbers.

## Examples

### Disparities in policing

```r
library(crimlab)

# veil of darkness: does visibility change who is stopped?
vodtst(day = c(white = 600, black = 400), night = c(white = 700, black = 300))

# the same counts from a data frame: groups are matched by name, never by
# position, and a table with day and night columns can be given whole
stops <- data.frame(race = c("white", "black", "white", "black"),
                    light = c("day", "day", "night", "night"),
                    n = c(600, 400, 700, 300))
vodtst(xtabs(n ~ race + light, stops), ref = "white")

# the risks, and the relative risk, behind an odds ratio
orrisk(or = 3, rate = 0.4, share = 0.5)

# outcome test: stop and hit rates at a search threshold
outtst(q = c(0.1, 0.5, 0.9), t = 0.3)

# force per resident = contact per resident x force per contact
dspbm(pop = c(a = 9000, b = 1000), contact = c(a = 900, b = 300),
      force = c(a = 9, b = 6))

# offending rates per offender and per offender-victim pair
pop <- c(a = 800, b = 200)
dyadrt(count = outer(pop, pop) / 1000, pop = pop)
```

### Clearance rates

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Corrections

```r
# custody against a community sentence, with no assumption about who got which
y <- c(1, 0, 1, 1, 0, 0, 1, 0)
z <- c("community", "community", "custody", "custody", "custody",
       "community", "custody", "community")
sntbnd(y, z, treat = "custody")

# a release rule scored from the outcomes of those the judge released
sellab(y = c(0, 1, 0, NA, NA), rel = c(TRUE, TRUE, TRUE, FALSE, FALSE),
       rule = c(TRUE, FALSE, TRUE, TRUE, FALSE))
```

### DNA match statistics

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Kinship, paternity and mixtures

```r
kinidx(g1 = c(12, 14), g2 = c(12, 14), freq = c(0.1, 0.2), rel = "sibling")
patidx(child = c(12, 14), father = c(14, 15), freq = c(0.1, 0.2),
       mother = c(12, 12))

p <- c(a = 0.1, b = 0.2, c = 0.05, d = 0.15)
mixlr(p, np = character(0), xp = 0, nd = c("c", "d"), xd = 1)

# a family tree with mutation: is AF the father of C?
trio <- data.frame(id = c("AF", "M", "C"), fid = c(NA, NA, "AF"),
                   mid = c(NA, NA, "M"))
alt <- data.frame(id = c("AF", "M", "C", "X"), fid = c(NA, NA, "X", NA),
                  mid = c(NA, NA, "M", NA))
geno <- data.frame(id = c("AF", "M", "C"), locus = "D3", a1 = c(14, 15, 15),
                   a2 = c(16, 17, 16))
freq <- data.frame(locus = "D3", allele = 14:17,
                   freq = c(0.1, 0.25, 0.25, 0.2))
pedlr(trio, geno, freq, alt, mut = "equal", rate = 0.002)

# a mixture by its peak heights: the victim and the suspect, or the victim
# and an unknown person
peaks <- data.frame(locus = "D3", allele = 14:17,
                    height = c(1210, 380, 1150, 420))
ref <- data.frame(id = c("V", "S"), locus = "D3", a1 = c(14, 15),
                  a2 = c(16, 17))
gmixlr(peaks, freq, ref, hp = c("V", "S"), nc = 2, hd = "V")
```

### Performance of likelihood ratios

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Co-offending networks

```r
# offenders recorded together in an incident are tied, weighted by the
# number of incidents they share
inc <- c(1, 1, 1, 2, 2, 3, 3, 4, 4, 5)
off <- c("ana", "ben", "cy", "ana", "ben", "cy", "dee", "dee", "eli", "fay")
g <- coofg(inc, off)
e <- g$edges
ntdeg(e$from, e$to, w = e$w, nodes = g$nodes)
ntbtw(e$from, e$to, nodes = g$nodes)
ntlvn(e$from, e$to, w = e$w, nodes = g$nodes)
ntbrk(e$from, e$to, grp = c(ana = "x", ben = "x", cy = "x", dee = "y",
                            eli = "y", fay = "z"), nodes = g$nodes)
```

### Spatial input

```r
# planar coordinates (metres, say): two vectors, a matrix or a data frame
# with columns x and y; longitude and latitude only with lonlat = TRUE
set.seed(1)
p <- data.frame(x = rnorm(100, 500, 50), y = rnorm(100, 800, 30))
cgstat(p)
sdell(p, c = 2)

ll <- data.frame(lon = c(-79.40, -79.38, -79.35), lat = c(43.64, 43.66, 43.65))
webpt(ll, lonlat = TRUE)          # the centre comes back in degrees
hvdist(ll, c(-79.38, 43.65))      # great-circle metres
eqproj(ll)                        # equal-area metres for the planar functions

# sf points go in directly; their CRS must agree with lonlat
s <- sf::st_as_sf(ll, coords = c("lon", "lat"), crs = 4326)
cgstat(s, lonlat = TRUE)
# and plain results go back to sf
sf::st_as_sf(eqproj(ll), coords = c("x", "y"))
```

The planar functions assume Cartesian coordinates in one length unit and
return lengths in that unit; functions with a `lonlat` argument project
longitude and latitude to metres themselves (an equal-area projection about
the points' centre) and return centres in degrees; functions that take a
study rectangle (`win`) take planar coordinates only. All are
two-dimensional.

### Hot spots, space-time and journey to crime

```r
set.seed(2)
x <- c(rnorm(40, 0, 0.3), rnorm(40, 6, 0.3), runif(40, -5, 10))
y <- c(rnorm(40, 0, 0.3), rnorm(40, 6, 0.3), runif(40, -5, 10))
fzmode(x, y, r = 0.5)                               # points within 0.5 of each
nnhclu(x, y, area = 225, p = 0.05, minpts = 5)$clusters
kmpart(x, y, k = 3, seed = 1)$cen
stacel(x, y, win = c(-5, 10, -5, 10), r = 0.75, top = 10, minpts = 5)$clusters
mantst(x, y, t = seq_along(x), nsim = 199, seed = 1)
mantst(x, y, t = seq_along(x), nsim = 199, seed = 1, metric = "manhattan")
hdbang(x, y, v = fzmode(x, y, r = 0.5))      # head-bang smoothing
crwalk(cbind(x = x[1:10], y = y[1:10]), h = 2, seed = 1)$msd
# clusters relative to a population at risk; zones as counts at centroids
rnnhcl(x, y, base = cbind(x = runif(500, -5, 10), y = runif(500, -5, 10)),
       h = 1, minpts = 5)$clusters
fzmode(x[1:20], y[1:20], r = 1, count = rpois(20, 3))

# a search priority over a grid, not evidence about any person
s <- jtsurf(c(2, 3, 4), c(2, 4, 3), win = c(0, 6, 0, 6), nx = 30, ny = 30,
            type = "negexp", par = c(1, 1), mode = "lik")
jtacc(s$prob, win = c(0, 6, 0, 6), base = c(3.2, 2.9))
```


### Spatial weights and autocorrelation

```r
set.seed(4)
p <- cbind(x = runif(60), y = runif(60))
v <- ifelse(p[, 1] > 0.7 & p[, 2] > 0.7, 5, 1) + rnorm(60, sd = 0.3)
w <- spwt(p, k = 5)                    # or type = "band", or "contig"
gearc(v, w)                            # Geary's C
gorg(v, spwt(p, type = "band", d = 0.2, style = "raw"))   # global G
head(lmorn(v, w, nsim = 199, seed = 1))                    # local Moran
locgi(v, spwt(p, type = "band", d = 0.2, style = "raw"))  # local G*
dirmn(p, origin = c(0.5, 0.5))         # directional mean from an origin
```
### Near repeats, hot spots, scans and spatial regression

```r
set.seed(5)
p <- cbind(x = runif(300, 0, 3000), y = runif(300, 0, 3000))
t <- runif(300, 0, 365)
knxnr(p, t = t, ds = c(100, 200), dt = c(7, 14), nsim = 99, seed = 1)
k <- kdsurf(p, nx = 40)                # intensity surface, MASS::kde2d() x n
k$regions                              # smallest areas holding 50%, 90%
dbscn(p, eps = 150, minpts = 4)$sizes
hsper(p, prd = rep(2021:2023, 100), cell = 500, top = 0.1)$periods
ebshr(c(40, 12, 9, 25, 7, 31, 5, 18))$est     # the expected fall of hot spots
kscan(p, t = t, r = c(150, 300), tw = c(14, 30), nsim = 49, seed = 1)$cl
w <- spwt(p, k = 5)
gmoran(p[, 1] + rnorm(300, sd = 500), w, nsim = 99, seed = 1)
bvmor(p[, 1], p[, 2], w, nsim = 99, seed = 1)
f <- sarml(p[, 1] / 1000 + rnorm(300), p[, 2] / 1000, w, durbin = TRUE)
spill(f)                               # direct, indirect and total effects
crossk(p, marks = rep(c("a", "b"), 150), i = "a", j = "b",
       win = c(0, 3000, 0, 3000), r = c(100, 200))$k
qdrtst(p, win = c(0, 3000, 0, 3000), nx = 3)
dissix(cbind(a = c(90, 80, 10, 5), b = c(10, 20, 85, 95)))$d
bufas(p, site = cbind(1000, 1000), comp = cbind(2500, 2500), r = 300)$n
```

### Risk tools, trace evidence, time and data screens

```r
set.seed(3)
g <- rep(c("a", "b"), each = 100)
y <- rbinom(200, 1, ifelse(g == "a", 0.3, 0.5))
s <- plogis(rnorm(200, ifelse(y == 1, 0.8, -0.8)))
fair(s, y, g)$met                     # error rates and predictive values by group

rswp(rnorm(50, 0.5), gam = c(1, 1.5, 2))   # how much hidden bias explains it away
bnft(bdig(exp(runif(500, 0, 10)))$dig)$stat
gstr(matrix(rpois(100, 2), 10))[1:3, ]
sptst(rpois(30, 10), rpois(30, 10), nboot = 199, seed = 1)$glob
```

### Audits of risk tools and predictive policing

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Checking reports and inputs

```r
# which reference group and event give a reported odds ratio of 0.44?
tab <- matrix(c(20, 10, 80, 90), 2,
              dimnames = list(c("A", "B"), c("yes", "no")))
relchk(tab, 0.44, ref = "B", event = "yes")

# missing values, unused and rare levels, labels that differ by case, and
# the reference level a default would take
d <- data.frame(sex = c("Male", "male", "Female", "Female", NA),
                custody = c(TRUE, FALSE, TRUE, TRUE, FALSE))
catchk(d, nmin = 2)

# rules a table must satisfy, and the rows that break them
d <- data.frame(year = c(2019, 2020, 2021, 2021),
                div = c("11", "14", "14", "5X"))
valrules(d, list(rulebtw("year", 2000, 2020),
                 rulerx("div", "^[0-9]{2}$")))
```

### Proofs

```r
proof("vodtst")
```

## Checking the proofs

The Lean 4 files are in `inst/lean` (installed under
`system.file("lean", package = "crimlab")`). With
[elan](https://github.com/leanprover/elan) installed:

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

A build with no error and no `sorry` is the check.

## Acknowledgements

crimlab stands on the shoulders of the researchers who mapped this ground
long before it. The methods are theirs, every help page names the source, and
where that work shaped the package beyond what a citation can carry, it is
named below.

* The estimators of Indigenous mental wellness follow the frameworks of
  Professor Suzanne Stewart (Yellowknives Dene First Nation) and Professor
  Angela Mashford-Pringle (Timiskaming First Nation), of the
  Waakebiness-Bryce Institute for Indigenous Health at the University of
  Toronto's Dalla Lana School of Public Health. Any error in turning their
  frameworks into estimators is the package's, not theirs.
* The policy-evaluation functions and their plots (event studies,
  staggered adoption, the Goodman-Bacon panel, cohort outcomes,
  leave-one-out and permutation checks) follow the designs of Professor
  Ángela Zorro Medina's studies of criminal procedure reform (Zorro Medina
  2020; Acosta, Mejia and Zorro Medina 2023).
* `gologt()` fits ordinal logits whose slopes may differ by threshold,
  cumulative or adjacent-category. `acatlg()` and `bayord()` (and
  `gologt(fam = "acat")`) fit the adjacent-category form, by maximum
  likelihood and by posterior draws; it is the form whose predicted
  probabilities reproduce those O'Connell and Laniyonu (2025) publish for
  risk-assessment levels in Canadian federal prisons. The tests of spatial
  dependence in areal residuals (`gmoran()`, `lmspd()`) follow the use
  Professor Ayobami
  Laniyonu (2018) made of Moran's I and of Lagrange multiplier tests.
* The stock and flow measures of a custodial population (`stkflw()`:
  average daily population, average length of stay and the identity that
  ties them) are those of Lakner's *A Manual of Statistical Sampling
  Methods for Corrections Planners* (1976).
* `mndla()` reads segregation placements against the Mandela Rules. Where
  the hours out of cell are recorded it offers the operational definition
  that Professor Jane B. Sprott and Professor Emeritus Anthony N. Doob
  applied to stays in Canada's Structured Intervention Units ([Sprott and
  Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf));
  the reading of Ontario's segregation tables, which publish durations
  and alerts, is the package's own. Their reports, and the work of the
  Structured Intervention Unit Implementation Advisory Panel that
  Professor Doob chaired, informed the analyses of Ontario's tables here.
  The presets on the tables of Professor Doob's affidavit in *Canadian
  Civil Liberties Association et al. v. The Attorney General of Canada*
  (Federal Court file T-539-20, 2020) reproduce its analyses of releases,
  of the flow of prisoners and of age (`grprr()`, `stkflw()`); its
  question, whether imprisonment follows crime, is put to two series by
  `xcser()` and `stpcp()`. `rvwtim()`, `entcmp()` and `dmvar()` make
  general functions of the analyses in Sprott and Doob (2021) and in
  Sprott, Doob and Iftene (2021) of reviews, of hours out of cell and of
  the decisions of Independent External Decision Makers.
* The presets read tables that public bodies publish: Ontario's Ministry
  of the Solicitor General (segregation and deaths in custody, from the
  Offender Tracking Information System), the Special Investigations Unit,
  the Toronto Police Service, the Correctional Service of Canada and
  Statistics Canada. The check of a reported contrast against every
  labelling of its table (`relchk()`) takes its case from the correction
  the Ontario Human Rights Commission published in 2023.
* Results were checked against these R packages, and speed compared with
  them: bacondecomp, cobalt, DasGuptR, data.table, ddml, DemoDecomp, did,
  DRDID, EValue, Familias, fixest, forensim, forrel, geosphere, glmnet,
  grf, igraph, MatchIt, mlr3, netmem, paramlink, pedtools, ranger, relSim,
  sna, spatstat, spdep, SuperLearner, survey, tmle, tnet and WeightIt.

Thanks, too, to the people who gave their time: Uwe Ligges and his
colleagues at CRAN; Jeroen Ooms, for R-universe; Mark Padgham and Mauro
Lepore, in rOpenSci's review, whose reviews and tools shaped the checks
here; the Fedora community, and especially its system administrators,
for their help with COPR; the maintainers of the CRAN Task Views and of
the distributions' package collections who answered and reviewed the
requests; and everyone who reviewed this work before it was a package.

Thanks to the University of Toronto Libraries for access to the literature
this package draws on.

## Citation

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` gives this entry with the year and version of the
installed package.

## Licence

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public
License, version 3 or later; see `COPYING`. The SPDX identifier is
`GPL-3.0-or-later`.

## Python and other languages

`py/` holds a Python package, also named crimlab, that compiles the same
kernels from `src/` and gives the same functions, argument names and
results, but for functions that are in R only: `frmdl()`, `lrmdl()`,
`gaopt()`, `rfimp()`, `ingcsv()`, `ingjdx()` and those that seal a case folder
(`custkey()` and its page). Its tests check every number against the R
package. It has no runtime dependencies. Install it with `pip install
crimlab`, or from a clone with `pip install ./py`; see `py/README.md` for
how inputs are matched by name and the few differences from R.

Each function's documentation in every language is its R help page:
`help(crimlab.vodtst)` in Python (formulas in LaTeX, `.. math::`), `go doc
crimlab.Vodtst`, the Javadoc of `Fns.vodtst(json)`, the typed default
export of the npm package and the Rust documentation (formulas set by
KaTeX on docs.rs) carry its notation, formulas, variance, algorithm,
assumptions and references; `crimlab help FN` prints them for the command
line, and `man crimlab-fn` holds them all.

`cli/` builds the command-line program `crimlab` and the library
libcrimlab, whose one entry point `clab_jrun()` (`cli/jrun.h`) runs a
function of the package by its R name with its arguments as a JSON object
and returns its result as JSON, with R's checks and messages. The Go,
Rust, Java and JavaScript packages under `bindings/` call it, and so do
most functions of the Python package. It holds every exported function
of the R package but seven that are in R only: `frmdl()`, `lrmdl()`,
`gaopt()`, `rfimp()` and the session registry of operations presets
(`opsreg()`, `opsdel()`, `opswr()`). `plot()` of a result is R's as
well; the other plot
functions return the data they draw in every language. `plotsvg` draws
them as SVG and `plotpng` as PNG (`scale`, `dpi`, `file`), in the
package's own rasteriser and stroke font; `svgpng` turns SVG text of
these plots into PNG. `crimlab -l` lists the functions it holds and
their arguments, and `cli/test.tsv` holds the values the R package gives
for them (`dev/clref.R`), which every front end is tested against. A
warning R would give is returned in the result as `warnings`, an array of
its messages. Outside R a matrix is an array of its rows, without row or
column names, so a result names its columns as R does for an unnamed
matrix; and an argument that R takes as a function (the `stat` of
`bandx()`) has no counterpart.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

A function whose result is random takes `seed` outside R, where there is
no generator of R's to draw it from.
