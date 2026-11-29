// SPDX-License-Identifier: GPL-2.0-or-later
// Minimal stand-ins for the ROOT basic types and macros (spike: build without ROOT)
#pragma once
typedef int Int_t; typedef unsigned int UInt_t; typedef short Short_t; typedef short Version_t;
typedef long long Long64_t; typedef double Double_t; typedef float Float_t; typedef bool Bool_t;
typedef char Char_t; typedef const char Option_t;
const Bool_t kTRUE = true, kFALSE = false;
#define ClassDef(name, id)
#define ClassImp(name)
class TRootIOCtor;   // ROOT I/O constructor tag (never instantiated here)
#include <cstdarg>
#include <cstdio>
// ROOT's message functions (TError.h)
inline void Error(const char* loc, const char* fmt, ...) { std::fprintf(stderr, "Error in <%s>: ", loc); va_list a; va_start(a, fmt); std::vfprintf(stderr, fmt, a); va_end(a); std::fputc('\n', stderr); }
inline void Warning(const char* loc, const char* fmt, ...) { std::fprintf(stderr, "Warning in <%s>: ", loc); va_list a; va_start(a, fmt); std::vfprintf(stderr, fmt, a); va_end(a); std::fputc('\n', stderr); }
inline void Info(const char* loc, const char* fmt, ...) { std::fprintf(stderr, "Info in <%s>: ", loc); va_list a; va_start(a, fmt); std::vfprintf(stderr, fmt, a); va_end(a); std::fputc('\n', stderr); }
