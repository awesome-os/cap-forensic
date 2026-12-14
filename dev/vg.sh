#!/bin/sh
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# Runs test files of tests/testthat under valgrind (memcheck), one R
# process per file, against the crimlab installed in R's library: an
# invalid read or write, a use of an uninitialised value or a definite
# leak in any file fails the run. CRAN's valgrind check runs the examples
# and vignettes; this runs the tests, which reach far more of src/. Slow
# (some 30 times the plain run), so it is a CI job (memsafe.yml), never
# part of R CMD check. Each file's log is kept in $VGOUT (default ./vg).
#   sh dev/vg.sh test-hyq.R test-apx.R ...   these files
#   sh dev/vg.sh -s 8 3                      files 3, 11, 19, ... (from 0)
set -u
# the whole of each file, as the project's own checks run it
export NOT_CRAN=true
# Timing assertions are not meaningful under memcheck; safety assertions still run.
export CRIMLAB_MEMCHECK=1
# the leaks of the system's font and drawing libraries (dev/vg.supp)
supp=$(cd "$(dirname "$0")" && pwd)/vg.supp
cd "$(dirname "$0")/../tests/testthat" || exit 2
if [ "${1:-}" = -s ]; then
  # the test files are named test-*.R: no blank or glob in a name
  # shellcheck disable=SC2046,SC2012
  set -- $(ls test-*.R | awk -v s="$2" -v o="$3" '(NR - 1) % s == o')
fi
out=${VGOUT:-$PWD/vg}
mkdir -p "$out"
vg="valgrind --vgdb=no --leak-check=full --errors-for-leak-kinds=definite --track-origins=yes --error-exitcode=9 --suppressions=$supp"
bad=0
for f in "$@"; do
  t0=$(date +%s)
  R -d "$vg" --vanilla --slave -e "testthat::test_file('$f', package = 'crimlab', load_package = 'installed', reporter = 'summary', stop_on_failure = TRUE)" \
    > "$out/$f.log" 2>&1
  rc=$?
  echo "vg.sh: $f exit $rc, $(($(date +%s) - t0)) s"
  if [ "$rc" -ne 0 ]; then
    bad=1
    grep -E -A12 '^==[0-9]+== (Invalid|Conditional|Use of|Syscall|Mismatched|[0-9,]+ bytes in [0-9,]+ blocks are definitely)' "$out/$f.log" | head -60
    tail -5 "$out/$f.log"
  fi
done
exit "$bad"
