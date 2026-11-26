// Thin pybind11 layer over the strangecalc calculator.
//
// All grid handling, unit conversion and argument checking lives in Python (strangecalc/*.py).
// This file only evaluates the model at explicit kinematic points, and can run the original
// command-line engine (StrangeCalculator) and hand back its text table.
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

#include <cmath>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>

#include <fcntl.h>
#ifdef _WIN32
#include <io.h>
#include <stdio.h>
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
#include <cstdio>
#include <cstring>
#include <vector>

#include "StrangeCalculator.h"
#include <fitting.h>
#include <io_specific.h>
#include <TCalcInfo.h>
#include <TKinematics.h>
#include <TStrangeModel.h>

namespace py = pybind11;

namespace {

// Send the C-level stdout (printf) to /dev/null for the lifetime of the object.
class StdoutSilencer {
public:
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
  int saved_;
};

class Model {
public:
  Model(const std::string& fit_specification, int iso)
      : model_("", ""), kin_("", "", iso, "w:costhkcm:qsquared", 0., 0., 0.), calc_(TCalcInfo::kSilent),
        iso_(iso) {
    StdoutSilencer quiet;   // the library prints INFO lines even in silent mode
    model_.SetStrangeModel(fit_specification.c_str(), TStrangeModel::kSilent);
    kin_.SetIsospin(iso);
    calc_.SetIsospin(iso);
  }

  // Evaluate one observable at n points. Variables are in TKinematics units (MeV, MeV^2; t and u
  // negative); format names the three variables, e.g. "wlab:costhkcm:qsquared".
  // Unphysical points give NaN.
  py::array_t<double> calculate(const std::string& format, py::array_t<double, py::array::c_style | py::array::forcecast> v1,
                                py::array_t<double, py::array::c_style | py::array::forcecast> v2,
                                py::array_t<double, py::array::c_style | py::array::forcecast> v3,
                                const std::string& observable, bool electro, bool dsdomega, int elec_norm,
                                py::array_t<double, py::array::c_style | py::array::forcecast> beam_energy,
                                py::array_t<double, py::array::c_style | py::array::forcecast> epsilon) {
    const py::ssize_t n = v1.size();
    if (v2.size() != n || v3.size() != n || beam_energy.size() != n || epsilon.size() != n)
      throw std::invalid_argument("kinematic arrays must have the same length");

    calc_ = TCalcInfo(TCalcInfo::kSilent);   // forget epsilon / beam energy of earlier calls
    calc_.SetIsospin(iso_);
    if (electro) calc_.SetElectroproduction(); else calc_.SetPhotoproduction();
    calc_.SetElectroConvention(elec_norm);
    if (dsdomega) calc_.SetDsDomega(); else calc_.SetDsDt();
    calc_.SetObservable(observable.c_str());

    StdoutSilencer quiet;
    kin_.SetFormat(format.c_str());
    py::array_t<double> out(n);
    double* res = out.mutable_data();
    const double *a = v1.data(), *b = v2.data(), *c = v3.data(), *be = beam_energy.data(), *ep = epsilon.data();
    for (py::ssize_t i = 0; i < n; ++i) {
      // same order as the command-line program: Q^2, energy, angle
      const bool has_beam = !std::isnan(be[i]);
      if (has_beam) calc_.SetElectroBeamEnergy(be[i]);
      if (!std::isnan(ep[i])) calc_.SetElectroEpsilon(ep[i]);
      kin_.SetVar(3, c[i]);
      kin_.SetVar(1, a[i]);
      kin_.SetVar(2, b[i]);
      double value = model_.GetCalcpoint(kin_, &calc_);
      bool physical = kin_.IsPhysical();
      if (physical && has_beam && electro && be[i] < kin_.GetElectroBeamEnergyMin()) physical = false;
      // the command-line program prints NaN and underflow as 0
      if (std::isnan(value) || std::fabs(value) < STRANGEUFLOW) value = 0.0;
      res[i] = physical ? value : std::nan("");
    }
    return out;
  }

private:
  TStrangeModel model_;
  TKinematics kin_;
  TCalcInfo calc_;
  int iso_;
};

// Run the original strangeCalculator on an argument string and return what it prints.
std::string run_cli(const std::string& arguments) {
  std::ostringstream captured;
  std::streambuf* old = std::cout.rdbuf(captured.rdbuf());
  try {
    StrangeCalculator calculator(arguments);
    calculator.performCalculation();
  } catch (...) {
    std::cout.rdbuf(old);
    throw;
  }
  std::cout.rdbuf(old);
  return captured.str();
}

// ---- experimental datasets ---------------------------------------------------------------------
// Same recipe as TDataset::ImportDataset: the library's own importers (databasespecification and
// getdatastructure) read the legacy text files, then TKinematics fills in all kinematic variables.

// Menu of the datasets of one isospin channel, as printed by databasespecification.
std::string dataset_menu(int iso, int first_id, const std::string& data_folder) {
  Observable* observ = new Observable();
  std::memset(observ, 0, sizeof(Observable));
  std::strncpy(observ->dataFolder, data_folder.c_str(), sizeof(observ->dataFolder) - 1);
  observ->iso.nr_iso_channels = 1;
  observ->iso.iso_channel[0] = iso;
  observ->iso.isospin = iso;
  short dummy;
  FILE* in = std::tmpfile();
  FILE* menu = std::tmpfile();
  FILE* sink = std::tmpfile();
  std::fprintf(in, "%d", first_id);
  std::fseek(in, 0, SEEK_SET);
  databasespecification(observ, &dummy, &dummy, &dummy, in, menu, sink);
  std::string text;
  std::fseek(menu, 0, SEEK_SET);
  char buf[512];
  while (std::fgets(buf, sizeof buf, menu)) text += buf;
  std::fclose(in); std::fclose(menu); std::fclose(sink);
  delete observ;
  return text;
}

py::dict load_dataset(int iso, int id, const std::string& data_folder) {
  Observable* observ = new Observable();
  std::memset(observ, 0, sizeof(Observable));
  std::strncpy(observ->dataFolder, data_folder.c_str(), sizeof(observ->dataFolder) - 1);
  observ->iso.nr_iso_channels = 1;
  observ->iso.iso_channel[0] = iso;
  observ->iso.isospin = iso;
  short dummy;
  FILE* in = std::tmpfile();
  FILE* sink = std::tmpfile();
  std::fprintf(in, "%d", id);
  std::fseek(in, 0, SEEK_SET);
  databasespecification(observ, &dummy, &dummy, &dummy, in, sink, sink);
  std::fclose(in); std::fclose(sink);
  if (observ->fit.nr_experiments[iso] != 1) {
    delete observ;
    throw std::runtime_error("dataset import did not select exactly one dataset");
  }
  std::vector<Data> points(DATAMAX);
  int n = 0;
  getdatastructure(points.data(), &n, observ, 0);
  const std::string file = observ->fit.database_info[iso][0];
  delete observ;
  if (n <= 0) throw std::runtime_error("no data points read from " + file);

  const Data& d0 = points[0];
  const bool photo = d0.photo_prod, electro = d0.electro_prod;
  std::unique_ptr<TKinematics> tk;
  if (photo) tk.reset(new TKinematics("p", "p", iso, "wlab:costhkcm:qsquared", 0., 0., 0.));
  else if (electro && d0.elec.cos_ang) tk.reset(new TKinematics("e", "e", iso, "s:costhkcm:qsquared", 0., 0., 0.));
  else if (electro) tk.reset(new TKinematics("e", "e", iso, "s:t:qsquared", 0., 0., 0.));
  else tk.reset(new TKinematics("k", "k", iso, "pklab:costhkcm:qsquared", 0., 0., 0.));

  const char* names[] = {"wlab", "wcm", "klab", "kcm", "pk", "pklab", "costhkcm", "qsquared", "w", "s",
                         "t", "u", "physical", "amplitude", "error"};
  std::vector<std::vector<double>> col(15, std::vector<double>(n));
  py::list observable;
  for (int i = 0; i < n; ++i) {
    double wlab = 0, qsq = 0, cos = 0, s = 0, t = 0, pk = 0;
    double amp, err;
    if (photo) {
      observable.append(std::string(points[i].photo.observable));
      wlab = 0.5 * (points[i].photo.emin + points[i].photo.emax);
      cos = points[i].photo.cos;
      tk->SetVar(1, wlab); tk->SetVar(2, cos);
      amp = points[i].photo.ampli; err = points[i].photo.error;
    } else if (electro) {
      observable.append(std::string(points[i].elec.observable));
      s = points[i].elec.s; qsq = points[i].elec.qsquared;
      if (points[i].elec.cos_ang) tk->SetVar(2, points[i].elec.cos); else tk->SetVar(2, points[i].elec.t);
      tk->SetVar(1, s); tk->SetVar(3, qsq);
      amp = points[i].elec.ampli; err = points[i].elec.error;
    } else {
      observable.append(std::string(points[i].kaoncap.observable));
      pk = points[i].kaoncap.pk; cos = points[i].kaoncap.cos;
      tk->SetVar(1, pk); tk->SetVar(2, cos);
      amp = points[i].kaoncap.ampli; err = points[i].kaoncap.error;
    }
    (void)t;
    double v[15] = {tk->GetWlab(), tk->GetWcm(), tk->GetKlab(), tk->GetKcm(), tk->GetPk(), tk->GetPklab(),
                    tk->GetCosthkcm(), tk->GetQsquared(), tk->GetW(), tk->GetS(), tk->GetT(), tk->GetU(),
                    tk->IsPhysical() ? 1.0 : 0.0, amp, err};
    if (photo) v[7] = qsq;  // photoproduction: real photon
    for (int c = 0; c < 15; ++c) col[c][i] = v[c];
  }
  py::dict out;
  out["file"] = file;
  out["reaction"] = photo ? "photo" : (electro ? "electro" : "kaoncapture");
  out["observable"] = observable;
  for (int c = 0; c < 15; ++c) {
    py::array_t<double> a(n);
    std::memcpy(a.mutable_data(), col[c].data(), n * sizeof(double));
    out[names[c]] = a;
  }
  if (photo) {
    out["ds_dt"] = bool(d0.photo.ds_dt);
    out["ds_du"] = bool(d0.photo.ds_du);
  } else if (electro) {
    out["ds_dt"] = bool(d0.elec.ds_dt);
    out["epsilon"] = d0.elec.eps;
    out["beam_energy"] = d0.elec.e_beam_ener;
    out["beam_energy_given"] = bool(d0.elec.beam_ener_input);
    out["cs_convention"] = int(d0.elec.cs_convention);
  }
  return out;
}

}  // namespace

PYBIND11_MODULE(_core, m) {
  m.doc() = "strangecalc C++ core";
  py::class_<Model>(m, "Model")
      .def(py::init<const std::string&, int>(), py::arg("fit_specification"), py::arg("iso"))
      .def("calculate", &Model::calculate, py::arg("format"), py::arg("v1"), py::arg("v2"), py::arg("v3"),
           py::arg("observable"), py::arg("electro"), py::arg("dsdomega"), py::arg("elec_norm"),
           py::arg("beam_energy"), py::arg("epsilon"));
  m.def("dataset_menu", &dataset_menu, py::arg("iso"), py::arg("first_id"), py::arg("data_folder"));
  m.def("load_dataset", &load_dataset, py::arg("iso"), py::arg("id"), py::arg("data_folder"));
  m.def("run_cli", &run_cli, py::arg("arguments"));
}
