// SPDX-License-Identifier: GPL-2.0-or-later
#include "StrangeCalculator.h"
#include "Util.h"
#include <iostream>
#include <iomanip>
#include <sstream>

using std::string;
using std::vector;
using std::cout;


/***********************************************************************************************
 * Constructor
 **********************************************************************************************/
StrangeCalculator::StrangeCalculator(const string& arguments) :
  m_Precision(),
  m_ColumnWidth(),
  m_ColumnSeparation(),
  m_Iso(),
  m_SyncLists(),
  m_Model(TStrangeModel("","")),
  m_EnergyVar(KinematicVariable(1)),
  m_AngularVar(KinematicVariable(2)),
  m_Q2Var(KinematicVariable(3)),
  m_ElectronVar(KinematicVariable()),
  m_MainVariable(NULL),
  m_Variables(),
  m_Observables(),
  m_VarIt(),
  m_VarItBegin(),
  m_VarItEnd(),
  m_Arguments(arguments)
{
  m_Precision = 4;  // In a later version, this could be an option on the web page
  m_ColumnWidth = m_Precision + 7;  // 7 additional chars: e.g., 'e-01' and '-1.'
  m_ColumnSeparation = 6;

  // Required arguments (the old web front end guaranteed them; a missing one used to index past the end of a vector)
  static const char* const required[] = {"type", "iso", "model", "obs", "energy-var"};
  for(const char* key : required)
    if(Util::getValue(m_Arguments, key).empty())
      Util::fail(std::string("the argument '") + key + "=...' is missing");
  const std::string type = Util::getValue(m_Arguments, "type");
  if(type != "photo" && type != "electro")
    Util::fail("type must be 'photo' or 'electro', not '" + type + "'");
  {
    std::vector<std::string> wanted;
    Util::storeItems(Util::getValue(m_Arguments, "obs"), wanted);
    for(size_t i = 0; i < wanted.size(); i++)
      if(wanted[i] != "totcs" && Util::getValue(m_Arguments, "angular-var").empty())
        Util::fail("the observable '" + wanted[i] + "' needs an angular variable (angular-var=...)");
  }

  // kinematics() and calcInfo() are function-local statics that every StrangeCalculator uses. A standalone program constructs
  // one calculator and exits, but in a process that makes several (Python's run_cli, any embedding) the second one would inherit
  // the first one's variables, flags and observable; start each from the initial state.
  kinematics() = TKinematics("", "", 1, "w:costhkcm:qsquared", 0, 0, 0);
  calcInfo() = TCalcInfo(TCalcInfo::kSilent);

  initializeKinematics();
  initializeObservables();
  initializeModel();
}


/***********************************************************************************************
 * Initialize kinematics
 **********************************************************************************************/
void StrangeCalculator::initializeKinematics()
{
  // Store isospin channel and specify it in TKinematics object
  // ----------------------------------------------------------
  m_Iso = atoi(Util::getValue(m_Arguments, "iso").c_str());
  kinematics().SetIsospin(m_Iso);

  // Synchronized list option selected or not
  // ----------------------------------------
  m_SyncLists = !Util::getValue(m_Arguments, "sync-lists").empty();

  // Initialize kinematic variables, THIS ORDER NEEDS TO BE RETAINED !!!
  // -------------------------------------------------------------------
  if(m_ElectronVar.storeInfo(Util::getValue(m_Arguments, "electron-var")))
    m_Variables.push_back(&m_ElectronVar);

  if(m_Q2Var.storeInfo(Util::getValue(m_Arguments, "Q2-var")))
    m_Variables.push_back(&m_Q2Var);

  if(m_EnergyVar.storeInfo(Util::getValue(m_Arguments, "energy-var")))
    m_Variables.push_back(&m_EnergyVar);

  if(m_AngularVar.storeInfo(Util::getValue(m_Arguments, "angular-var")))
    m_Variables.push_back(&m_AngularVar);

  m_VarItBegin = m_Variables.begin();
  m_VarItEnd = m_Variables.end();

  // Determine main loop variable
  // ----------------------------
  if(!m_SyncLists)
    m_MainVariable = m_Variables[0];
  else
    for(m_VarIt = m_VarItBegin; !m_MainVariable && m_VarIt != m_VarItEnd; ++m_VarIt)
      if((*m_VarIt)->getDomain() == KinematicVariable::List)
        m_MainVariable = *m_VarIt;

  // Set TKinematics format
  // ----------------------
  TString kinematicsFormat = m_EnergyVar.getName() + ":" +
    (!m_AngularVar.getName().empty() ? m_AngularVar.getName() : "costhkcm") + ":qsquared";

  kinematics().SetFormat(kinematicsFormat);

  // Advance to first step in kinematic grid
  // ---------------------------------------
  for(m_VarIt = m_VarItBegin; m_VarIt != m_VarItEnd; ++m_VarIt)
    (*m_VarIt)->advance(true);
}


/***********************************************************************************************
 * Initialize observables
 **********************************************************************************************/
void StrangeCalculator::initializeObservables()
{
  // Set reaction type, isospin channel, electro normalization option,
  // and angular differential
  // -----------------------------------------------------------------
  if(Util::getValue(m_Arguments, "type") == "photo")
    calcInfo().SetPhotoproduction();
  else
    calcInfo().SetElectroproduction();

  calcInfo().SetIsospin(m_Iso);
  calcInfo().SetElectroConvention(atoi(Util::getValue(m_Arguments, "elec-norm").c_str()));

  Observable_::angDiff() = Util::getValue(m_Arguments, "ang-diff");

  if(!Observable_::angDiff().compare("Omega"))
    {
      Observable_::angDiff() = "&#937_cm";
      calcInfo().SetDsDomega();
    }
  else
    calcInfo().SetDsDt();

  // Store selected observables in m_Observables
  // -------------------------------------------
  Util::storeItems(Util::getValue(m_Arguments, "obs"), m_Observables);
}


/***********************************************************************************************
 * Initialize model
 **********************************************************************************************/
void StrangeCalculator::initializeModel()
{
  // Set correct model path
  // ----------------------
  string
    model_name(Util::getValue(m_Arguments, "model")),
    model_path(TDataset::GetDataFolder());

  model_path.replace(model_path.end() - 5, model_path.end(), "models/");
  model_path += model_name +
    (Util::getValue(m_Arguments, "pure-background").empty() ? "" : "-background") + "/iso";

  switch(m_Iso)
    {
    case 1: model_path += model_name == "VR-2014" ? "1" : "1+4"; break;
    case 2: model_path += "2+6"; break;
    case 3: model_path += "3+5"; break;
    case 8: case 10: model_path += "8+10"; break;
    default: break;
    }

  model_path += "/init/fit_specification";
  m_Model.SetStrangeModel(model_path.c_str(), TStrangeModel::kSilent);
}


/***********************************************************************************************
 * Print name and unit headers for variables and observables
 **********************************************************************************************/
void StrangeCalculator::printHeaders()
{
  // Name headers
  // ------------
  for(m_VarIt = m_VarItBegin; m_VarIt != m_VarItEnd; ++m_VarIt)
    cout << Util::column
      (m_ColumnWidth + (m_VarIt != m_VarItBegin ? m_ColumnSeparation : 0),
       (*m_VarIt)->getHeader());

  for(vector<Observable_>::iterator it = m_Observables.begin();
      it != m_Observables.end(); ++it)
    cout << Util::column(m_ColumnWidth + m_ColumnSeparation, (*it).getHeader());

  cout << "\n";


  // Unit headers
  // ------------
  for(m_VarIt = m_VarItBegin; m_VarIt != m_VarItEnd; ++m_VarIt)
    cout << Util::column
      (m_ColumnWidth + (m_VarIt != m_VarItBegin ? m_ColumnSeparation : 0),
       (*m_VarIt)->getUnitHeader());

  for(vector<Observable_>::iterator it = m_Observables.begin();
      it != m_Observables.end(); ++it)
    cout << Util::column(m_ColumnWidth + m_ColumnSeparation, (*it).getUnitHeader());

  cout << "\n";


  // Column lines
  // ------------
  int i, length = m_Variables.size() + m_Observables.size();
  string line("");

  for(i = 0; i < m_ColumnWidth - 1; ++i)
    line += "-";

  for(i = 0; i < length; ++i)
    cout << Util::column(m_ColumnWidth + (i != 0 ? m_ColumnSeparation : 0), line);

  cout << "\n";
}


/***********************************************************************************************
 * Advance 1 step in kinematic grid, return true (false) if there is a (no) next step
 **********************************************************************************************/
bool StrangeCalculator::advanceKinematics()
{
  // Loop through variables list, from bottom up (most dependent var to independent var)
  // -----------------------------------------------------------------------------------
  for(m_VarIt = m_VarItEnd - 1; m_VarIt != m_VarItBegin - 1; --m_VarIt)
    if(!(*m_VarIt)->hasNextStep())
      if(*m_VarIt != m_MainVariable)
        (*m_VarIt)->reset();
      else
        return false;
    else if(!m_SyncLists)
      break;

  if(m_VarIt == m_VarItBegin - 1)
    m_VarIt = m_VarItBegin;

  for(; m_VarIt != m_VarItEnd; ++m_VarIt)
    (*m_VarIt)->advance();

  return true;
}


/***********************************************************************************************
 * Perform requested calculation and write to cout
 **********************************************************************************************/
void StrangeCalculator::performCalculation()
{
  bool calculationFinished = false;
  double calcPoint;
  string kinematicsString("");
  std::stringstream ss;

  printHeaders();
  ss << std::scientific << std::setprecision(m_Precision);

  while(!calculationFinished)
    {
      for(m_VarIt = m_VarItBegin; m_VarIt != m_VarItEnd; ++m_VarIt)
        ss << std::setw(m_ColumnWidth + (m_VarIt != m_VarItBegin ? m_ColumnSeparation : 0))
           << (*m_VarIt)->getValue();

      if(kinematicsString.compare(ss.str()))  // Print only when kinematics differ from
        {                                     // from previous step
          kinematicsString = ss.str();

	  for(vector<Observable_>::iterator it = m_Observables.begin();
	      it != m_Observables.end(); ++it)
	    {
	      calcInfo().SetObservable((*it).getName());
	      calcPoint = m_Model.GetCalcpoint(kinematics(), &calcInfo());

	      ss << std::setw(m_ColumnWidth + m_ColumnSeparation)
		 << (std::isnan(calcPoint) || fabs(calcPoint) < STRANGEUFLOW ? 0 : calcPoint);
	    }

	  if(kinematics().IsPhysical() &&  // Print only when kinematics are physical
	     !(!m_ElectronVar.getName().compare("electronEnergy") &&
	       m_ElectronVar.getValue()*m_ElectronVar.getUnit() <
	       kinematics().GetElectroBeamEnergyMin()))
	    cout << ss.str() << "\n";
	}

      ss.str(string());  // Reset stringstream

      if(!advanceKinematics())  // Advance to next step in kinematic grid
        calculationFinished = true;
    }
}
