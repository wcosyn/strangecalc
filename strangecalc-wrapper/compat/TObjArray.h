// SPDX-License-Identifier: GPL-2.0-or-later
#pragma once
#include <vector>
#include "TObject.h"
#include "TObjString.h"
class TObjArray : public TObject {
 public:
  ~TObjArray() { if (owner_) for (auto* p : v_) delete p; }
  void Add(TObject* o) { v_.push_back(o); }
  TObject* At(Int_t i) const { return v_[i]; }
  Int_t GetEntries() const { return (Int_t)v_.size(); }
  Int_t GetEntriesFast() const { return GetEntries(); }
  void SetOwner(Bool_t b = true) { owner_ = b; }
 private:
  std::vector<TObject*> v_; bool owner_ = true;   // ROOT's Tokenize() result owns its strings
};
inline TObjArray* TString::Tokenize(const TString& delim) const {
  auto* arr = new TObjArray;
  std::size_t b = 0; const std::string& s = s_; const std::string d = delim.str();
  while (b < s.size()) {
    std::size_t e = s.find_first_of(d, b);
    if (e == std::string::npos) e = s.size();
    if (e > b) arr->Add(new TObjString(s.substr(b, e - b).c_str()));
    b = e + 1;
  }
  return arr;
}
