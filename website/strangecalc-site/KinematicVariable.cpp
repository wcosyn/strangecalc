// SPDX-License-Identifier: GPL-2.0-or-later
#include "KinematicVariable.h"
#include "StrangeCalculator.h"
#include "Util.h"
#include <TKinematics.h>
#include <TCalcInfo.h>
#include <stdlib.h>

using std::string;
using std::vector;


/***********************************************************************************************
 * Constructor
 **********************************************************************************************/
KinematicVariable::KinematicVariable(int varIndex) :
  m_Name(""),
  m_Header(""),
  m_UnitHeader(""),
  m_Index(0),
  m_NumberOfSteps(0),
  m_VarIndex(varIndex),
  m_Value(),
  m_Unit(1),
  m_LowerEntry(),
  m_UpperEntry(),
  m_Lower(),
  m_Upper(),
  m_MinValue(),
  m_MaxValue(nan("")),
  m_StepSize(),
  m_IsIndependentVariable(),
  m_HasSteps(),
  m_Domain(),
  m_ValueList()
{}


/***********************************************************************************************
 * Determine name and unit headers for specific variable
 **********************************************************************************************/
void KinematicVariable::determineHeaders()
{
  // Name headers
  // ------------
  if(!m_Name.compare("w"))
    m_Header = "W";
  else if(!m_Name.compare("wlab"))
    m_Header = "E_&#947,lab";
  else if(!m_Name.compare("wcm"))
    m_Header = "E_&#947,cm";
  else if(!m_Name.compare("costhkcm"))
    m_Header = "cos&#952_cm";
  else if(!m_Name.compare("t"))
    m_Header = "-t";
  else if(!m_Name.compare("u"))
    m_Header = "-u";
  else if(!m_Name.compare("qsquared"))
    m_Header = "Q&#178";
  else if(!m_Name.compare("epsilon"))
    m_Header = "&#949";
  else if(!m_Name.compare("electronEnergy"))
    m_Header = "E_e,lab";

  // Unit headers
  // ------------
  if(m_Unit != 1)
    m_UnitHeader = fabs(m_Unit) == 1e3 ? "(GeV)" : "(GeV&#178)";
}


/***********************************************************************************************
 * Initialize variable based on main program's arguments
 **********************************************************************************************/
bool KinematicVariable::storeInfo(string entry)
{
  if(entry.length() == 0)
    return false;

  vector<string> varInfo;
  Util::storeItems(entry, varInfo);
  
  // The checks the web front end used to do in JavaScript: a malformed variable must not index past the fields
  const bool isList = !varInfo.back().compare("list");
  if(varInfo.size() < 2)
    Util::fail("the variable '" + entry + "' needs a name and a value (name,value | name,first,last,steps:N | name,v1,v2,...,list)");
  if(isList && varInfo.size() < 3)
    Util::fail("the list for '" + varInfo[0] + "' has no values (name,v1,v2,...,list)");
  if(!isList && varInfo.size() == 3)
    Util::fail("the range for '" + varInfo[0] + "' needs name,first,last,steps:N or name,first,last,step:size");

  m_Name = varInfo[0];
  m_Domain = isList ? List : (varInfo.size() > 2 ? Range : Fixed);
  m_LowerEntry = atof(varInfo[1].c_str());
  
  // Domain option 'List'
  // --------------------
  if(m_Domain == List)
    {
      m_NumberOfSteps = varInfo.size() - 3; // m_NumberOfSteps != number of iterations
      
      for(int i = 1; i <= m_NumberOfSteps + 1; i++)
	m_ValueList.push_back(atof(varInfo[i].c_str()));
    }
  // Domain option 'Range'
  // ---------------------
  else if(m_Domain == Range)
    {
      m_UpperEntry = atof(varInfo[2].c_str());
      
      if(m_HasSteps = varInfo[3].find("steps") != string::npos)
	m_NumberOfSteps = atoi(varInfo[3].substr(varInfo[3].find(':') + 1).c_str());
      else
	m_StepSize = atof(varInfo[3].substr(varInfo[3].find(':') + 1).c_str());
    }
  // Domain option 'Fixed'
  // ---------------------
  else
    m_UpperEntry = m_LowerEntry;

  // Determine unit
  // --------------
  if(m_Name.compare("costhkcm") && m_Name.compare("epsilon"))
    m_Unit = (!m_Name.compare("qsquared") || !m_Name.compare("s") ||
	      !m_Name.compare("t") || !m_Name.compare("u") ? 1e6 : 1e3)*
      (!m_Name.compare("t") || !m_Name.compare("u") ? -1 : 1);

  m_IsIndependentVariable = !m_Name.compare("w") || !m_Name.compare("s") ||
    !m_Name.compare("costhkcm") || !m_Name.compare("qsquared") ||
    !m_Name.compare("electronEnergy") || !m_Name.compare("epsilon");

  determineHeaders();

  return true;
}


/***********************************************************************************************
 * Determine physical minimum and maximum of specific variable
 **********************************************************************************************/
void KinematicVariable::determineExtrema()
{
  if(!m_Name.compare("w"))
    m_MinValue = StrangeCalculator::kinematics().GetWMin();
  else if(!m_Name.compare("s"))
    m_MinValue = pow(StrangeCalculator::kinematics().GetWMin(), 2);
  else if(!m_Name.compare("wlab"))
    m_MinValue = StrangeCalculator::kinematics().GetWlabMin();
  else if(!m_Name.compare("wcm"))
    m_MinValue = StrangeCalculator::kinematics().GetWcmMin();
  else if(!m_Name.compare("t"))
    {
      m_MinValue = -StrangeCalculator::kinematics().GetTMin();
      m_MaxValue = -StrangeCalculator::kinematics().GetTMax();
    }
  else if(!m_Name.compare("u"))
    {
      m_MinValue = -StrangeCalculator::kinematics().GetUMin();
      m_MaxValue = -StrangeCalculator::kinematics().GetUMax();
    }
  else if(!m_Name.compare("costhkcm"))
    {
      m_MinValue = -1;
      m_MaxValue = 1;
    }
  else if(!m_Name.compare("qsquared") || !m_Name.compare("electronEnergy"))
    m_MinValue = 0;
  else if(!m_Name.compare("epsilon"))
    {
      m_MinValue = 0;
      m_MaxValue = 1;
    }

  m_MinValue /= fabs(m_Unit);
  m_MaxValue /= fabs(m_Unit);
}


/***********************************************************************************************
 * Function that alters lower and/or upper bounds in case of unphysical entries
 **********************************************************************************************/
void KinematicVariable::determineBounds()
{
  determineExtrema();

  m_Lower = m_LowerEntry < m_MinValue ? m_MinValue :
    (m_LowerEntry > m_MaxValue ? m_MaxValue : m_LowerEntry);

  if(m_Domain == Range)
    {
      m_Upper = m_UpperEntry > m_MaxValue ? m_MaxValue :
	(m_UpperEntry < m_MinValue ? m_MinValue : m_UpperEntry);

      if(!m_HasSteps)
	m_NumberOfSteps = (m_Upper - m_Lower)/m_StepSize;
      else
	if(m_Upper == m_Lower)
	  m_NumberOfSteps = 0;
	else
	  m_StepSize = (m_Upper - m_Lower)/m_NumberOfSteps;
    }
}


/***********************************************************************************************
 * Advance to next value for variable
 **********************************************************************************************/
void KinematicVariable::advance(bool initialize)
{
  if((m_Index == 0 && !m_IsIndependentVariable && m_Domain != List) || initialize)
    determineBounds();

  if(!(!initialize && m_IsIndependentVariable && m_Domain == Fixed))
    {
      m_Value = (m_Domain == List ? m_ValueList[m_Index] : m_Lower +
		 (m_NumberOfSteps == 0 ? 0 : m_StepSize*m_Index));
      
      if(!m_Name.compare("epsilon"))
        StrangeCalculator::calcInfo().SetElectroEpsilon(m_Value);
      else if(!m_Name.compare("electronEnergy"))
        StrangeCalculator::calcInfo().SetElectroBeamEnergy(m_Value*m_Unit);
      else
        StrangeCalculator::kinematics().SetVar(m_VarIndex, m_Value*m_Unit);
    }

  m_Index++;
}
