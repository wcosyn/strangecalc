// SPDX-License-Identifier: GPL-2.0-or-later
// fscanf and fgets that notice short reads.
//
// The legacy readers of model and data files call fscanf/fgets and ignore the result, so a truncated or malformed file silently
// leaves variables at stale or uninitialised values. These wrappers compare the number of converted items with the number of
// conversions in the format string (known at compile time) and report a mismatch to stderr as
//   STRANGECALC_IO: <file>:<line>: fscanf converted 1 of 2 items (format "%s%lf")
// when the environment variable STRANGECALC_IO_REPORT is set. The return value is passed through unchanged.
#pragma once

#include <cstdarg>
#include <cstdio>
#include <cstdlib>

namespace strangecalc {

// Number of values a scanf format converts: conversions that are neither suppressed (%*) nor literal (%%).
constexpr int count_conversions(const char* f) {
  int n = 0;
  for (; *f; ++f) {
    if (*f != '%') continue;
    ++f;
    if (*f == '%') continue;
    if (*f == '*') continue;
    if (*f == '\0') break;
    ++n;
  }
  return n;
}

inline bool io_report_enabled() {
  static const bool on = std::getenv("STRANGECALC_IO_REPORT") != nullptr;
  return on;
}

// Loop guard. The legacy readers loop "until the terminator" or "until the keyword", and a truncated file never contains it: the read then
// fails at end of file again and again and the loop never ends (or appends data points until it overruns an array). A real file needs a few
// reads at end of file at most (a trailing blank line); more than this many in a row means the file is truncated or malformed.
constexpr long kMaxConsecutiveEofReads = 1000;

inline void note_read(std::FILE* fp, bool at_eof, const char* file, int line) {
  static std::FILE* stream = nullptr;
  static long run = 0;
  if (!at_eof) { run = 0; return; }
  if (fp != stream) { stream = fp; run = 0; }
  if (++run > kMaxConsecutiveEofReads) {
    std::fprintf(stderr, "\nERROR: unexpected end of file (read in %s:%d): the data or model file is truncated or malformed.\n", file, line);
    std::exit(1);
  }
}

inline int checked_fscanf(const char* file, int line, int expected, std::FILE* fp, const char* fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  const int got = std::vfscanf(fp, fmt, ap);
  va_end(ap);
  note_read(fp, got == EOF, file, line);
  if (got != expected && io_report_enabled())
    std::fprintf(stderr, "STRANGECALC_IO: %s:%d: fscanf converted %d of %d items (format \"%s\")\n", file, line, got, expected, fmt);
  return got;
}

inline char* checked_fgets(const char* file, int line, char* buf, int n, std::FILE* fp) {
  char* r = std::fgets(buf, n, fp);
  note_read(fp, r == nullptr, file, line);
  if (!r && io_report_enabled()) std::fprintf(stderr, "STRANGECALC_IO: %s:%d: fgets read nothing (end of file)\n", file, line);
  return r;
}

}  // namespace strangecalc

#define SC_FSCANF(fp, fmt, ...) \
  ::strangecalc::checked_fscanf(__FILE__, __LINE__, ::strangecalc::count_conversions(fmt), (fp), (fmt), ##__VA_ARGS__)
#define SC_FGETS(buf, n, fp) ::strangecalc::checked_fgets(__FILE__, __LINE__, (buf), (n), (fp))
