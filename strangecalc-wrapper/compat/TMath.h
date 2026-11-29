// SPDX-License-Identifier: GPL-2.0-or-later
#pragma once
#include <cmath>
namespace TMath { constexpr double Pi() { return 3.14159265358979323846; } inline double Abs(double x) { return std::fabs(x); }
  inline double Sqrt(double x) { return std::sqrt(x); } }
