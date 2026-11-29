// SPDX-License-Identifier: GPL-2.0-or-later
// Limits for the folder names that enter the library from outside.
//
// The legacy code builds file names in fixed buffers of MAX_LOCATION_STRING (4096) bytes with strcpy/strcat chains of the form
//   strcpy(filename, observ->dataFolder); strcat(filename, "photo/iso."); strcat(filename, iso_char); strcat(filename, file);
// where `file` is at most EXPNAME (256) bytes and the longest chain appends about 525 bytes in total. That is safe as long as the
// folder itself is at most MAX_FOLDER_LENGTH characters, so every folder that comes from outside (the STRANGECALC_DATA
// environment variable, a folder in a model file, a folder in a ROOT file) goes through store_folder / folder_ok.
#pragma once

#include <cstddef>
#include <cstring>

#include "Structures.h"

#define MAX_FOLDER_LENGTH 2048
static_assert(MAX_FOLDER_LENGTH + 1024 <= MAX_LOCATION_STRING, "a folder plus the appended path must fit in a path buffer");

// Copy src (with its terminator) to the path buffer dest of MAX_LOCATION_STRING bytes; false (and dest untouched) if src is
// longer than MAX_FOLDER_LENGTH.
inline bool store_folder(char* dest, const char* src)
{
  const std::size_t n = std::strlen(src);
  if(n > MAX_FOLDER_LENGTH) return false;
  std::memcpy(dest, src, n + 1);
  return true;
}

// Is buf (a path buffer read from a file) terminated and at most MAX_FOLDER_LENGTH characters long?
inline bool folder_ok(const char* buf)
{
  return std::memchr(buf, '\0', MAX_FOLDER_LENGTH + 1) != nullptr;
}
