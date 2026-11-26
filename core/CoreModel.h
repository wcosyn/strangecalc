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

#include <fcntl.h>
#ifdef _WIN32
#include <io.h>
#define SC_DUP _dup
#define SC_DUP2 _dup2
#define SC_CLOSE _close
#define SC_OPEN _open
#define SC_NULL_DEVICE "NUL"
#define SC_STDOUT_FILENO 1
#else
#include <unistd.h>
#define SC_DUP dup
#define SC_DUP2 dup2
#define SC_CLOSE close
#define SC_OPEN open
#define SC_NULL_DEVICE "/dev/null"
#define SC_STDOUT_FILENO STDOUT_FILENO
#endif

#include <TCalcInfo.h>
#include <TKinematics.h>
#include <TStrangeModel.h>

namespace strangecalc {

// Send the C-level stdout (printf) to the null device for the lifetime of the object (the library prints INFO lines even
// in silent mode). In WebAssembly stdout is a JavaScript callback that the caller controls, so nothing is redirected.
class StdoutSilencer {
public:
#ifdef __EMSCRIPTEN__
  StdoutSilencer() {}
#else
  StdoutSilencer() {
    std::fflush(stdout);
    saved_ = SC_DUP(SC_STDOUT_FILENO);
    int null = SC_OPEN(SC_NULL_DEVICE, O_WRONLY);
    if (null >= 0) { SC_DUP2(null, SC_STDOUT_FILENO); SC_CLOSE(null); }
  }
  ~StdoutSilencer() {
    std::fflush(stdout);
    if (saved_ >= 0) { SC_DUP2(saved_, SC_STDOUT_FILENO); SC_CLOSE(saved_); }
  }
private:
  int saved_ = -1;
#endif
};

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
