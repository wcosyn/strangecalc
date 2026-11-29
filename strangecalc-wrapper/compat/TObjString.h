// SPDX-License-Identifier: GPL-2.0-or-later
#pragma once
#include "TObject.h"
#include "TString.h"
class TObjString : public TObject {
 public:
  TObjString(const char* s = "") : s_(s) {}
  const char* GetName() const { return s_.Data(); }
  const TString& GetString() const { return s_; }
 private:
  TString s_;
};
