// SPDX-License-Identifier: GPL-2.0-or-later
#ifndef KINEMATICVARIABLE_H
#define KINEMATICVARIABLE_H

#include <string>
#include <vector>

class KinematicVariable
{
 public:
  enum Domain { Fixed, Range, List };

  explicit KinematicVariable(int = 0);

  // Getters
  // -------
  const std::string& getName() const { return m_Name; }
  const std::string& getHeader() const { return m_Header; }
  const std::string& getUnitHeader() const { return m_UnitHeader; }
  const double& getValue() const { return m_Value; }
  const double& getUnit() const { return m_Unit; }
  const Domain& getDomain() const { return m_Domain; }

  bool hasNextStep() const { return m_Index <= m_NumberOfSteps; } // Variable has next step?
  bool storeInfo(std::string);

  void reset() { m_Index = 0; }  // Reset index
  void advance(bool = false);

 private:
  std::string m_Name, m_Header, m_UnitHeader;
  int m_Index, m_NumberOfSteps, m_VarIndex;
  double m_Value, m_Unit, m_LowerEntry, m_UpperEntry, m_Lower, m_Upper,
    m_MinValue, m_MaxValue, m_StepSize;
  bool m_IsIndependentVariable, m_HasSteps;
  Domain m_Domain;
  std::vector<double> m_ValueList;

  void determineHeaders();
  void determineExtrema();
  void determineBounds();
};


#endif
