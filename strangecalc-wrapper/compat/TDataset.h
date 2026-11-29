// SPDX-License-Identifier: GPL-2.0-or-later
// Stand-in for the one TDataset feature the calculator needs: the location of the data folder.
// (The real TDataset, a ROOT TTree-based container for experimental data, is only used for fitting.)
// Implemented in TDataset.cpp next to this file, so the compiled-in default path stays inside the library.
#pragma once
#include "TString.h"
class TDataset {
 public:
  static const TString& GetDataFolder();                // ends with '/'
  static void SetDataFolder(const TString& dataFolder);
};
