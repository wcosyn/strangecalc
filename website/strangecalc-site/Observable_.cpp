// SPDX-License-Identifier: GPL-2.0-or-later
#include "Observable_.h"


/***********************************************************************************************
 * Constructor
 **********************************************************************************************/
Observable_::Observable_(const std::string& name) :
  m_Name(name),
  m_Header(""),
  m_UnitHeader("")
{
  determineHeaders();
}


/***********************************************************************************************
 * Determine name and unit headers for specific observable
 **********************************************************************************************/
void Observable_::determineHeaders()
{
  // Name headers
  // ------------
  if(!m_Name.compare("totcs"))
    m_Header = "&#963";
  else if(!m_Name.compare("diffcs"))
    m_Header.append("d&#963/d").append(angDiff());
  else if(!m_Name.compare("S"))
    m_Header = "&#931";
  else if(m_Name.at(m_Name.length() - 1) == 'p' && m_Name.at(m_Name.length() - 3) == '_')
    m_Header = m_Name.substr(0, m_Name.length() - 1) + "'";
  else if((m_Name.at(0) == 'a' || m_Name.at(0) == 'h') &&
	  (m_Name.at(1) >= 49 && m_Name.at(1) <= 52))
    {
      if(m_Name.at(m_Name.length() - 1) != '2')
	m_Header.append(m_Name.at(m_Name.length() - 1) == 'R' ? "Re" : "Im")
	  .append("(").append(m_Name.substr(0, 2)).append(")");
    }
  else if(!m_Name.compare("diff_l"))
    m_Header.append("d&#963_L/d").append(angDiff());
  else if(!m_Name.compare("diff_t"))
    m_Header.append("d&#963_T/d").append(angDiff());
  else if(!m_Name.compare("diff_t+l"))
    m_Header.append("d&#963_U/d").append(angDiff());
  else if(!m_Name.compare("diff_tt_unpol"))
    m_Header.append("d&#963_TT/d").append(angDiff());
  else if(!m_Name.compare("diff_tl_unpol"))
    m_Header.append("d&#963_LT/d").append(angDiff());
  else if(!m_Name.compare("diff_tt_epol"))
    m_Header.append("d&#963_TT'/d").append(angDiff());
  else if(!m_Name.compare("diff_tl_epol"))
    m_Header.append("d&#963_LT'/d").append(angDiff());
  else if(!m_Name.compare("induced_pol_y"))
    m_Header = "P^0_y";
  else if(!m_Name.compare("induced_pol_n"))
    m_Header = "P^0_n";
  else if(!m_Name.compare("transf_pol_x"))
    m_Header = "P'_x";
  else if(!m_Name.compare("transf_pol_z"))
    m_Header = "P'_z";
  else if(!m_Name.compare("transf_pol_l"))
    m_Header = "P'_l";
  else if(!m_Name.compare("transf_pol_t"))
    m_Header = "P'_t";
  else
    m_Header = m_Name;

  // Unit headers
  // ------------
  if(!m_Name.compare("totcs"))
    m_UnitHeader = "&#956b";
  else if(!m_Name.substr(0,4).compare("diff"))
    m_UnitHeader.append("&#956b/").append(!angDiff().compare("&#937_cm") ? "sr" : "GeV&#178");

  if(m_UnitHeader.compare(""))
    m_UnitHeader = "(" + m_UnitHeader + ")";
}
