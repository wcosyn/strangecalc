// SPDX-License-Identifier: GPL-2.0-or-later
// Framework-neutral calculator core, shared by the Python module (pybind11) and the WebAssembly module (plain C ABI).
//
// Evaluates one observable of a strangecalc model at explicit kinematic points. All grid handling, unit conversion and
// argument checking lives in the callers (Python in strangecalc/*.py, JavaScript in web/).
#pragma once

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCalcInfo.h>
#include <TKinematics.h>
#include <TStrangeModel.h>
#include <stdout_capture.h>

namespace strangecalc {

// The shared core silences the library's stdout while it initialises a model and calculates. See stdout_capture.h: what the library
// prints is captured, not discarded, and replayed to stderr if the process exits (the library's error_exit) while silenced.
using StdoutSilencer = StdoutCapture;

class CoreModel {
public:
  CoreModel(const std::string& fit_specification, int iso)
      : model_("", ""), kin_("", "", iso, "w:costhkcm:qsquared", 0., 0., 0.), calc_(TCalcInfo::kSilent), iso_(iso) {
    StdoutSilencer quiet;
    model_.SetStrangeModel(fit_specification.c_str(), TStrangeModel::kSilent);
    kin_.SetIsospin(iso);
    calc_.SetIsospin(iso);
  }

  // Evaluate one observable at n points. Variables are in TKinematics units (MeV, MeV^2; t and u negative); format names
  // the three variables, e.g. "wlab:costhkcm:qsquared". beam_energy and epsilon hold NaN where not given. Unphysical
  // points give NaN. Writes n values to out.
  void calculate(const std::string& format, size_t n, const double* v1, const double* v2, const double* v3,
                 const std::string& observable, bool electro, bool dsdomega, int elec_norm, const double* beam_energy,
                 const double* epsilon, double* out) {
    calc_ = TCalcInfo(TCalcInfo::kSilent);   // forget epsilon / beam energy of earlier calls
    calc_.SetIsospin(iso_);
    if (electro) calc_.SetElectroproduction(); else calc_.SetPhotoproduction();
    calc_.SetElectroConvention(elec_norm);
    if (dsdomega) calc_.SetDsDomega(); else calc_.SetDsDt();
    calc_.SetObservable(observable.c_str());

    StdoutSilencer quiet;
    kin_.SetFormat(format.c_str());
    for (size_t i = 0; i < n; ++i) {
      // same order as the command-line program: Q^2, energy, angle
      const bool has_beam = !std::isnan(beam_energy[i]);
      if (has_beam) calc_.SetElectroBeamEnergy(beam_energy[i]);
      if (!std::isnan(epsilon[i])) calc_.SetElectroEpsilon(epsilon[i]);
      kin_.SetVar(3, v3[i]);
      kin_.SetVar(1, v1[i]);
      kin_.SetVar(2, v2[i]);
      double value = model_.GetCalcpoint(kin_, &calc_);
      bool physical = kin_.IsPhysical();
      if (physical && has_beam && electro && beam_energy[i] < kin_.GetElectroBeamEnergyMin()) physical = false;
      // the command-line program prints NaN and underflow as 0
      if (std::isnan(value) || std::fabs(value) < STRANGEUFLOW) value = 0.0;
      out[i] = physical ? value : std::nan("");
    }
  }

private:
  TStrangeModel model_;
  TKinematics kin_;
  TCalcInfo calc_;
  int iso_;
};

}  // namespace strangecalc
