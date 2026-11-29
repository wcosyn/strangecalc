// SPDX-License-Identifier: GPL-2.0-or-later
#pragma once
#include "TObject.h"
#include "TString.h"
class TNamed : public TObject {
 public:
  TNamed() {}
  TNamed(const char* name, const char* title) : fName(name), fTitle(title) {}
  virtual const char* GetName() const { return fName.Data(); }
  virtual const char* GetTitle() const { return fTitle.Data(); }
  virtual void SetName(const char* n) { fName = n; }
  virtual void SetTitle(const char* t = "") { fTitle = t; }
 protected:
  TString fName, fTitle;
};
