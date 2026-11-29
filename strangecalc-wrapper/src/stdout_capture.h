// SPDX-License-Identifier: GPL-2.0-or-later
// Keep the C-level stdout (printf, and cout while it is synchronised with stdio) quiet for the lifetime of the object, without losing it.
//
// The library prints initialisation chatter on stdout even in silent mode, so callers silence it. But it also reports many ERRORS on
// stdout ("No info about EM form factor for ... was found!", "Error opening formfactor specification file") and then calls exit(1).
// Discarding stdout to /dev/null made such a failure a process that dies without a word. StdoutCapture redirects stdout to a temporary
// file instead; at the end of its scope the captured text is dropped, but if the process exits while a capture is active (exit() from
// error_exit and friends) the captured text is replayed to stderr first, so the reason is seen.
//
// Captures nest (the shared core silences, and so does TStrangeModel::SetStrangeModel): on exit all of them are replayed, outermost first.
// This works in WebAssembly too (Emscripten's file system has dup/dup2 and tmpfile): the command-line build must print nothing but its
// table, and an error then reaches the caller on stderr, which the page's worker also reads (web/compute.js libraryError).
#pragma once

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <streambuf>
#include <vector>

#include <fcntl.h>
#ifdef _WIN32
#include <io.h>
#define SC_CAP_DUP _dup
#define SC_CAP_DUP2 _dup2
#define SC_CAP_CLOSE _close
#define SC_CAP_FILENO _fileno
#define SC_CAP_STDOUT 1
#else
#include <unistd.h>
#define SC_CAP_DUP dup
#define SC_CAP_DUP2 dup2
#define SC_CAP_CLOSE close
#define SC_CAP_FILENO fileno
#define SC_CAP_STDOUT STDOUT_FILENO
#endif

namespace strangecalc {

namespace detail {
// A stream buffer that writes through C stdio (so into the captured fd 1), used to keep std::cout quiet even when the caller has
// pointed cout at its own buffer (the Python module collects the CLI engine's output that way).
class StdioBuf : public std::streambuf {
protected:
  int_type overflow(int_type c) override { return c == traits_type::eof() ? traits_type::not_eof(c) : (std::fputc(c, stdout) == EOF ? traits_type::eof() : c); }
  std::streamsize xsputn(const char* s, std::streamsize n) override { return static_cast<std::streamsize>(std::fwrite(s, 1, static_cast<size_t>(n), stdout)); }
};
}  // namespace detail

class StdoutCapture {
public:
  StdoutCapture() {
    flush();
    saved_ = SC_CAP_DUP(SC_CAP_STDOUT);
    capture_ = std::tmpfile();
    if (saved_ >= 0 && capture_) {
      SC_CAP_DUP2(SC_CAP_FILENO(capture_), SC_CAP_STDOUT);
      old_cout_ = std::cout.rdbuf(&stdio_buf_);
      outer_ = top();
      top() = this;
      static const bool registered = (std::atexit(&StdoutCapture::replay_on_exit), true);
      (void)registered;
    }
  }
  ~StdoutCapture() {
    flush();
    if (old_cout_) std::cout.rdbuf(old_cout_);
    if (saved_ >= 0) { SC_CAP_DUP2(saved_, SC_CAP_STDOUT); SC_CAP_CLOSE(saved_); }
    if (capture_) { top() = outer_; std::fclose(capture_); }
    std::clearerr(stdout);
  }
  StdoutCapture(const StdoutCapture&) = delete;
  StdoutCapture& operator=(const StdoutCapture&) = delete;

private:
  static void flush() { std::fflush(stdout); std::cout.flush(); }
  static StdoutCapture*& top() { static StdoutCapture* t = nullptr; return t; }

  // exit() while a capture is active: show what the library said before it exited (outermost capture first)
  static void replay_on_exit() {
    std::vector<StdoutCapture*> chain;
    for (StdoutCapture* c = top(); c; c = c->outer_) chain.insert(chain.begin(), c);
    if (chain.empty()) return;
    flush();
    for (StdoutCapture* c : chain) {
      if (!c->capture_) continue;
      std::fflush(c->capture_);
      std::rewind(c->capture_);
      char buf[4096];
      size_t n;
      while ((n = std::fread(buf, 1, sizeof buf, c->capture_)) > 0) std::fwrite(buf, 1, n, stderr);
    }
    std::fflush(stderr);
  }

  detail::StdioBuf stdio_buf_;
  std::streambuf* old_cout_ = nullptr;
  int saved_ = -1;
  std::FILE* capture_ = nullptr;
  StdoutCapture* outer_ = nullptr;
};

}  // namespace strangecalc
