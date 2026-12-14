// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Filesystem metadata for custody folders. In particular, file.info() does
// not distinguish a FIFO from a regular file, and opening one to find out
// can block. lstat() answers without opening or following the entry.
#include <sys/stat.h>

#ifndef _WIN32
#include <unistd.h>
#endif

#include <Rinternals.h>

extern "C" {

// 1 regular file, 2 directory, 3 symbolic link, 0 any other type, NA on error
SEXP C_clab_r_custtyp(SEXP path) {
  if (TYPEOF(path) != STRSXP || XLENGTH(path) != 1 ||
      STRING_ELT(path, 0) == NA_STRING) {
    return Rf_ScalarInteger(NA_INTEGER);
  }
  const char *p = CHAR(STRING_ELT(path, 0));
  struct stat st;
#ifdef _WIN32
  const int rc = stat(p, &st);
#else
  const int rc = lstat(p, &st);
#endif
  if (rc != 0) return Rf_ScalarInteger(NA_INTEGER);
  int kind = 0;
  if (S_ISREG(st.st_mode)) {
    kind = 1;
  } else if (S_ISDIR(st.st_mode)) {
    kind = 2;
#ifndef _WIN32
  } else if (S_ISLNK(st.st_mode)) {
    kind = 3;
#endif
  }
  return Rf_ScalarInteger(kind);
}

}  // extern "C"
