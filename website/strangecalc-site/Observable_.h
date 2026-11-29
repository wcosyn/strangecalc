// SPDX-License-Identifier: GPL-2.0-or-later
#ifndef OBSERVABLE_H
#define OBSERVABLE_H

#include <string>

class Observable_
{
 public:
  Observable_(const std::string&);

  // Getters
  // -------
  const std::string& getName() const { return m_Name; }
  const std::string& getHeader() const { return m_Header; }
  const std::string& getUnitHeader() const { return m_UnitHeader; }

  // Angular differential (d{Omega} or d{t}), is set by StrangeCalculator
  // --------------------------------------------------------------------
  static std::string& angDiff()
  {
    static std::string angularDifferential = "";
    return angularDifferential;
  }

 private:
  std::string m_Name, m_Header, m_UnitHeader;

  void determineHeaders();
};

#endif
