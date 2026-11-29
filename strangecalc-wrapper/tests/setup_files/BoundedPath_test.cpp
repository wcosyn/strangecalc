// SPDX-License-Identifier: GPL-2.0-or-later
// Unit test of the folder limits in bounded_path.h (exit code 0 = all pass).
#include <cstdio>
#include <cstring>
#include <string>

#include "bounded_path.h"

static int failed = 0;
static void check(bool ok, const char* what)
{
  std::printf("%s %s\n", ok ? "PASS" : "FAIL", what);
  if(!ok) ++failed;
}

int main()
{
  static char buf[MAX_LOCATION_STRING];

  std::memset(buf, 'x', sizeof buf);
  check(store_folder(buf, "/some/where/") && std::string(buf) == "/some/where/", "a short folder is stored with its terminator");

  const std::string atLimit(MAX_FOLDER_LENGTH, 'a'), overLimit(MAX_FOLDER_LENGTH + 1, 'a');
  check(store_folder(buf, atLimit.c_str()) && std::strlen(buf) == MAX_FOLDER_LENGTH, "a folder of exactly the limit is stored");

  std::memset(buf, 'x', sizeof buf);
  check(!store_folder(buf, overLimit.c_str()) && buf[0] == 'x' && buf[MAX_FOLDER_LENGTH + 1] == 'x',
        "a folder one character over the limit is refused and the buffer is untouched");

  // the longest append of the strcpy/strcat chains in the importers (about 525 bytes) fits after a maximal folder
  check(MAX_FOLDER_LENGTH + 525 + 1 <= MAX_LOCATION_STRING, "a maximal folder plus the longest appended path fits in a path buffer");

  std::memset(buf, 'a', sizeof buf);
  check(!folder_ok(buf), "a buffer without a terminator is refused");
  buf[MAX_FOLDER_LENGTH] = '\0';
  check(folder_ok(buf), "a buffer terminated at the limit is accepted");
  buf[MAX_FOLDER_LENGTH] = 'a';
  buf[MAX_FOLDER_LENGTH + 1] = '\0';
  check(!folder_ok(buf), "a buffer terminated one past the limit is refused");

  return failed ? 1 : 0;
}
