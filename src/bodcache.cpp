// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Persistent cache IO for odtab(). On POSIX an absolute cache path is walked
// from the filesystem root (a relative one from the working directory), with
// openat(..., O_NOFOLLOW) at every component and mkdirat() for a missing one.
// The returned handle pins the parent and database directories. Reads, writes
// and the final rename are relative to it, so later path swaps have no effect.
// Downloads stay in R's private temporary folder; only verified bytes enter
// the cache. Windows uses R's old file handling, without this race protection.
#include <Rinternals.h>

#include "rchk.h"

#ifndef _WIN32
#include <cerrno>
#include <climits>
#include <cstdio>
#include <cstring>
#include <memory>
#include <fcntl.h>
#include <string>
#include <sys/stat.h>
#include <unistd.h>

namespace {

struct Fd {
  int fd = -1;
  Fd() = default;
  explicit Fd(int f) : fd(f) {}
  Fd(const Fd &) = delete;
  Fd &operator=(const Fd &) = delete;
  Fd &operator=(Fd &&o) {
    if (this != &o) {
      close();
      fd = o.fd;
      o.fd = -1;
    }
    return *this;
  }
  ~Fd() { close(); }
  int close() {
    const int old = fd;
    fd = -1;
    return old < 0 ? 0 : ::close(old);
  }
};

struct Cache {
  Fd parent;
  Fd dir;
};

std::string text(SEXP x) {
  if (TYPEOF(x) != STRSXP || XLENGTH(x) != 1 ||
      STRING_ELT(x, 0) == NA_STRING) {
    clab::fail("a cache path must be one string.");
  }
  return Rf_translateCharUTF8(STRING_ELT(x, 0));
}

std::string join(const std::string &a, const std::string &b) {
  return a + "/" + b;
}

[[noreturn]] void badir(const std::string &path) {
  clab::fail("the cache folder %s is a link or not the user's: not used",
             path.c_str());
}

[[noreturn]] void nocreate(const std::string &path) {
  clab::fail("the cache folder %s cannot be made.", path.c_str());
}

bool owned(int fd) {
  struct stat st;
  return fstat(fd, &st) == 0 && S_ISDIR(st.st_mode) &&
         st.st_uid == geteuid();
}

void leaf(const std::string &name) {
  if (name.empty() || name == "." || name == ".." ||
      name.find('/') != std::string::npos) {
    clab::fail("a cached table name must be one file name.");
  }
}

// One component, never a link. FALSE is only a missing path on a read. On a
// write, a failure to make or open a safe directory is reported instead.
bool step(int from, const std::string &name, bool create,
          const std::string &path, Fd &out) {
  const int flags = O_RDONLY | O_DIRECTORY | O_NOFOLLOW | O_CLOEXEC;
  out.fd = openat(from, name.c_str(), flags);
  if (out.fd < 0 && create && errno == ENOENT) {
    if (mkdirat(from, name.c_str(), S_IRWXU) != 0 && errno != EEXIST) {
      nocreate(path);
    }
    out.fd = openat(from, name.c_str(), flags);
  }
  if (out.fd >= 0) return true;
  if (!create && (errno == ENOENT || errno == ENOTDIR)) return false;
  if (create && errno != ELOOP) nocreate(path);
  badir(path);
}

// macOS's /var and /tmp are fixed system links to /private. Select their
// real names rather than following them; all user-supplied links are refused.
std::string rootpath(const std::string &path) {
#ifdef __APPLE__
  const std::string pre[] = {"/var", "/tmp"};
  for (const std::string &p : pre) {
    if (path == p || path.compare(0, p.size() + 1, p + "/") == 0) {
      return "/private" + path;
    }
  }
#endif
  return path;
}

// Open the cache's parent from a trusted root, making every missing component
// when create is true. Only the final parent and database directories have the
// ownership check: /, /home and other trusted ancestors are commonly root's.
bool tree(const std::string &parent, bool create, Cache &c) {
  const std::string path = rootpath(parent);
  if (path.empty()) badir(parent);
  const int flags = O_RDONLY | O_DIRECTORY | O_NOFOLLOW | O_CLOEXEC;
  Fd cur(open(path[0] == '/' ? "/" : ".", flags));
  if (cur.fd < 0) badir(parent);
  std::size_t at = 0;
  while (at < path.size()) {
    while (at < path.size() && path[at] == '/') ++at;
    const std::size_t end = path.find('/', at);
    const std::string name = path.substr(at, end - at);
    at = end == std::string::npos ? path.size() : end;
    if (name.empty() || name == ".") continue;
    if (name == "..") badir(parent);
    Fd next;
    if (!step(cur.fd, name, create, parent, next)) return false;
    cur = std::move(next);
  }
  if (!owned(cur.fd)) badir(parent);
  c.parent = std::move(cur);
  return true;
}

bool openc(const std::string &parent, const std::string &dir, bool create,
           Cache &c) {
  if (!tree(parent, create, c)) return false;
  Fd d;
  if (!step(c.parent.fd, dir, create, join(parent, dir), d)) return false;
  if (!owned(d.fd)) badir(join(parent, dir));
  c.dir = std::move(d);
  return true;
}

bool readc(Cache &c, const std::string &name, std::string &bytes) {
  Fd f(openat(c.dir.fd, name.c_str(),
              O_RDONLY | O_NOFOLLOW | O_CLOEXEC | O_NONBLOCK));
  if (f.fd < 0) {
    if (errno == ENOENT) return false;
    clab::fail("the cached table %s could not be opened safely.", name.c_str());
  }
  struct stat st;
  if (fstat(f.fd, &st) != 0 || !S_ISREG(st.st_mode)) {
    clab::fail("the cached table %s is not a regular file.", name.c_str());
  }
  if (st.st_size < 0 || st.st_size > INT_MAX) {
    clab::fail("%s is too large to check here.", name.c_str());
  }
  bytes.resize(static_cast<std::size_t>(st.st_size));
  std::size_t at = 0;
  while (at < bytes.size()) {
    const ssize_t n = read(f.fd, &bytes[at], bytes.size() - at);
    if (n > 0) {
      at += static_cast<std::size_t>(n);
    } else if (n == 0) {
      break;
    } else if (errno != EINTR) {
      clab::fail("the cached table %s could not be read.", name.c_str());
    }
  }
  bytes.resize(at);
  return true;
}

bool copy(int from, int to) {
  char buf[65536];
  for (;;) {
    const ssize_t n = read(from, buf, sizeof buf);
    if (n == 0) return true;
    if (n < 0) {
      if (errno == EINTR) continue;
      return false;
    }
    ssize_t at = 0;
    while (at < n) {
      const ssize_t w = write(to, buf + at, static_cast<std::size_t>(n - at));
      if (w > 0) {
        at += w;
      } else if (w < 0 && errno == EINTR) {
        continue;
      } else {
        return false;
      }
    }
  }
}

bool writec(Cache &c, const std::string &from, const std::string &name) {
  Fd src(open(from.c_str(), O_RDONLY | O_NOFOLLOW | O_CLOEXEC | O_NONBLOCK));
  struct stat st;
  if (src.fd < 0 || fstat(src.fd, &st) != 0 || !S_ISREG(st.st_mode)) {
    return false;
  }
  static unsigned long seq = 0;
  char tmp[80];
  Fd out;
  for (int i = 0; i < 8 && out.fd < 0; ++i) {
    std::snprintf(tmp, sizeof tmp, ".crimlab-%ld-%lu",
                  static_cast<long>(getpid()), ++seq);
    out.fd = openat(c.dir.fd, tmp,
                    O_WRONLY | O_CREAT | O_EXCL | O_NOFOLLOW | O_CLOEXEC,
                    S_IRUSR | S_IWUSR);
    if (out.fd < 0 && errno != EEXIST) return false;
  }
  if (out.fd < 0) return false;
  bool ok = copy(src.fd, out.fd);
  if (out.close() != 0) ok = false;
  if (ok && renameat(c.dir.fd, tmp, c.dir.fd, name.c_str()) != 0) ok = false;
  if (!ok) unlinkat(c.dir.fd, tmp, 0);
  return ok;
}

void final(SEXP h) {
  delete static_cast<Cache *>(R_ExternalPtrAddr(h));
  R_ClearExternalPtr(h);
}

Cache *handle(SEXP h) {
  if (TYPEOF(h) != EXTPTRSXP || R_ExternalPtrAddr(h) == nullptr) {
    clab::fail("the cache handle is closed or invalid.");
  }
  return static_cast<Cache *>(R_ExternalPtrAddr(h));
}

}  // namespace
#endif

extern "C" {

SEXP C_clab_r_odcopen(SEXP parent, SEXP dir, SEXP create) {
  clab::who = "odtab";
#ifdef _WIN32
  (void)parent;
  (void)dir;
  (void)create;
  clab::fail("native cache IO is only used on POSIX.");
#else
  const std::string p = text(parent), d = text(dir);
  leaf(d);
  std::unique_ptr<Cache> c(new Cache);
  if (!openc(p, d, Rf_asLogical(create) == TRUE, *c)) return R_NilValue;
  SEXP h = PROTECT(R_MakeExternalPtr(c.get(), R_NilValue, R_NilValue));
  R_RegisterCFinalizerEx(h, final, TRUE);
  c.release();
  UNPROTECT(1);
  return h;
#endif
}

SEXP C_clab_r_odcread(SEXP h, SEXP name) {
  clab::who = "odtab";
#ifdef _WIN32
  (void)h;
  (void)name;
  clab::fail("native cache IO is only used on POSIX.");
#else
  Cache *c = handle(h);
  const std::string n = text(name);
  leaf(n);
  std::string bytes;
  if (!readc(*c, n, bytes)) return R_NilValue;
  SEXP out = PROTECT(Rf_allocVector(RAWSXP, bytes.size()));
  if (!bytes.empty()) std::memcpy(RAW(out), bytes.data(), bytes.size());
  UNPROTECT(1);
  return out;
#endif
}

SEXP C_clab_r_odcput(SEXP h, SEXP from, SEXP name) {
  clab::who = "odtab";
#ifdef _WIN32
  (void)h;
  (void)from;
  (void)name;
  clab::fail("native cache IO is only used on POSIX.");
#else
  Cache *c = handle(h);
  const std::string f = text(from), n = text(name);
  leaf(n);
  return Rf_ScalarLogical(writec(*c, f, n) ? TRUE : FALSE);
#endif
}

SEXP C_clab_r_odcend(SEXP h) {
  clab::who = "odtab";
#ifdef _WIN32
  (void)h;
  clab::fail("native cache IO is only used on POSIX.");
#else
  if (TYPEOF(h) != EXTPTRSXP) clab::fail("the cache handle is invalid.");
  final(h);
  return R_NilValue;
#endif
}

}  // extern "C"
