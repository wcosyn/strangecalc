// SPDX-License-Identifier: GPL-2.0-or-later
// C entry points of the WebAssembly module (called from JavaScript through ccall/cwrap).
//
//   void* sc_model_new(const char* fit_specification, int iso)
//   int   sc_calculate(void* model, const char* format, int n, const double* v1, const double* v2, const double* v3,
//                      const char* observable, int electro, int dsdomega, int elec_norm,
//                      const double* beam_energy, const double* epsilon, double* out)
//   void  sc_model_free(void* model)
//
// Units and conventions are those of strangecalc::CoreModel (MeV, MeV^2). The library calls exit() on some errors; in
// WebAssembly that throws an ExitStatus into JavaScript and ends this module instance, so callers use one instance per
// request. C++ exceptions are turned into a non-zero return value.
#include <emscripten.h>

#include <cstdio>
#include <exception>

#include "CoreModel.h"

extern "C" {

EMSCRIPTEN_KEEPALIVE void* sc_model_new(const char* fit_specification, int iso) {
  try {
    return new strangecalc::CoreModel(fit_specification, iso);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "sc_model_new: %s\n", e.what());
    return nullptr;
  }
}

EMSCRIPTEN_KEEPALIVE int sc_calculate(void* model, const char* format, int n, const double* v1, const double* v2,
                                      const double* v3, const char* observable, int electro, int dsdomega,
                                      int elec_norm, const double* beam_energy, const double* epsilon, double* out) {
  try {
    static_cast<strangecalc::CoreModel*>(model)->calculate(format, static_cast<size_t>(n), v1, v2, v3, observable,
                                                           electro != 0, dsdomega != 0, elec_norm, beam_energy,
                                                           epsilon, out);
    return 0;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "sc_calculate: %s\n", e.what());
    return 1;
  }
}

EMSCRIPTEN_KEEPALIVE void sc_model_free(void* model) { delete static_cast<strangecalc::CoreModel*>(model); }

}  // extern "C"
