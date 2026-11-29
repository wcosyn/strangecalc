// SPDX-License-Identifier: GPL-2.0-or-later
// std::string-backed stand-in for the part of ROOT's TString that strangecalc uses
#pragma once
#include <string>
#include <cstring>
#include <cstdlib>
#include <iostream>
#include "Rtypes.h"
class TObjArray;

class TString {
 public:
  TString() {}
  TString(const char* s) : s_(s ? s : "") {}
  TString(const std::string& s) : s_(s) {}
  TString(char c) : s_(1, c) {}
  const char* Data() const { return s_.c_str(); }
  operator const char*() const { return s_.c_str(); }
  Int_t Length() const { return (Int_t)s_.size(); }
  Bool_t IsNull() const { return s_.empty(); }
  TString& Append(const char* s) { s_ += s; return *this; }
  TString& operator+=(const char* s) { s_ += s; return *this; }
  TString& operator+=(const TString& s) { s_ += s.s_; return *this; }
  TString& operator+=(char c) { s_ += c; return *this; }
  char operator[](Int_t i) const { return s_[i]; }
  char& operator[](Int_t i) { return s_[i]; }
  Bool_t Contains(const char* s) const { return s_.find(s) != std::string::npos; }
  Int_t Atoi() const { return std::atoi(s_.c_str()); }
  Double_t Atof() const { return std::atof(s_.c_str()); }
  TString& ReplaceAll(const char* from, const char* to) {
    const std::string f(from), t(to);
    if (f.empty()) return *this;
    for (std::size_t p = s_.find(f); p != std::string::npos; p = s_.find(f, p + t.size())) s_.replace(p, f.size(), t);
    return *this;
  }
  TString& ToLower() { for (auto& c : s_) c = (char)std::tolower((unsigned char)c); return *this; }
  TString& ToUpper() { for (auto& c : s_) c = (char)std::toupper((unsigned char)c); return *this; }
  enum ECaseCompare { kExact, kIgnoreCase };
  int CompareTo(const char* cs, ECaseCompare cmp = kExact) const {
    if (cmp == kExact) return s_.compare(cs);
    std::string a(s_), b(cs);
    for (auto& c : a) c = (char)std::tolower((unsigned char)c);
    for (auto& c : b) c = (char)std::tolower((unsigned char)c);
    return a.compare(b);
  }
  TObjArray* Tokenize(const TString& delim) const;   // caller owns the result (as in ROOT)
  const std::string& str() const { return s_; }

  friend TString operator+(const TString& a, const TString& b) { return TString(a.s_ + b.s_); }
  friend TString operator+(const TString& a, const char* b) { return TString(a.s_ + b); }
  friend TString operator+(const char* a, const TString& b) { return TString(std::string(a) + b.s_); }
  friend TString operator+(const TString& a, char b) { return TString(a.s_ + b); }
  friend bool operator==(const TString& a, const TString& b) { return a.s_ == b.s_; }
  friend bool operator==(const TString& a, const char* b) { return a.s_ == b; }
  friend bool operator!=(const TString& a, const TString& b) { return a.s_ != b.s_; }
  friend bool operator!=(const TString& a, const char* b) { return a.s_ != b; }
  friend bool operator<(const TString& a, const TString& b) { return a.s_ < b.s_; }
  friend std::ostream& operator<<(std::ostream& o, const TString& s) { return o << s.s_; }
 private:
  std::string s_;
};
