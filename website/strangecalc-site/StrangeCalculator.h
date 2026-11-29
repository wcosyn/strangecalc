// SPDX-License-Identifier: GPL-2.0-or-later
#ifndef STRANGECALCULATOR_H
#define STRANGECALCULATOR_H

#include "KinematicVariable.h"
#include "Observable_.h"
#include <vector>
#include <string>
#include <TKinematics.h>
#include <TCalcInfo.h>
#include <TStrangeModel.h>

class TStrangeModel;

class StrangeCalculator
{
public:
  explicit StrangeCalculator(const std::string&);

  void performCalculation();

  // Static TKinematics object
  // -------------------------
  static TKinematics& kinematics()
  {
    static TKinematics kinematics("", "", 1, "w:costhkcm:qsquared", 0, 0, 0);
    return kinematics;
  }

  // Static TCalcInfo object
  // -----------------------
  static TCalcInfo& calcInfo()
  {
    static TCalcInfo calcInfo(TCalcInfo::kSilent);
    return calcInfo;
  }

private:
  int m_Precision, m_ColumnWidth, m_ColumnSeparation, m_Iso;
  bool m_SyncLists;
  TStrangeModel m_Model;
  KinematicVariable m_EnergyVar, m_AngularVar, m_Q2Var, m_ElectronVar;
  KinematicVariable *m_MainVariable;
  std::vector<KinematicVariable*> m_Variables;
  std::vector<Observable_> m_Observables;
  std::vector<KinematicVariable*>::iterator m_VarIt, m_VarItBegin, m_VarItEnd;
  std::string m_Arguments;

  bool advanceKinematics();
  void initializeModel();
  void initializeKinematics();
  void initializeObservables();
  void printHeaders();
};

#endif
