// SPDX-License-Identifier: GPL-2.0-or-later
#include "TDataset.h"
#include "strangecalc_path.h"

static TString& dataFolder()
{
  static TString folder(DATA_PATH);   // <share>/data/, honouring STRANGECALC_DATA
  return folder;
}

const TString& TDataset::GetDataFolder() { return dataFolder(); }

void TDataset::SetDataFolder(const TString& folder)
{
  dataFolder() = folder;
  if (dataFolder().Length() && dataFolder()[dataFolder().Length() - 1] != '/') dataFolder() += "/";
}
