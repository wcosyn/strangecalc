# WebAssembly spike (phase 4)

Question: can the ROOT-free calculator run in the browser, so the web calculator needs no backend?
Answer after a time-boxed spike: **yes, and it is easy.** Nothing here is production code; it shows the build and the checks.

## What was done

All inside the official `emscripten/emsdk` image (emcc 7.0.1, Node 24):

    D=wasm/emsdk.sh                      # runs a command in the pinned emscripten/emsdk:7.0.1 container
    $D bash /src/wasm/build-gsl.sh       # GSL 2.8 as a static wasm library (about 1 minute, no patches)
    $D bash /src/wasm/build-cli.sh       # strangeCalculator for Node (NODERAWFS)
    $D bash /src/wasm/run-reference.sh   # all 107 reference cases against the 2014 binary's output
    $D bash /src/wasm/build-web.sh       # the module: strangecalc.js/.wasm/.data (factory createStrangeCalc, data packed in .data)

    # test the module under Node against the native Python module (needs `pip install .` and node in the container)
    (cd /tmp && python3 /path/to/wasm/test/make-vectors.py > wasm/work/vectors.json)
    $D node /src/wasm/test/node-test.mjs /work/build-web/wasm/strangecalc.js /work/vectors.json

## The module

`core/CoreModel.h` is the framework-neutral calculator core, shared by the Python module (`python/src/_core.cpp`, numpy
adapter) and the WebAssembly module (`wasm/src/sc_wasm.cpp`, three C functions: `sc_model_new`, `sc_calculate`,
`sc_model_free`). No printed tables are parsed. Units are MeV and MeV^2; JavaScript converts, like Python does.
`wasm/test/node-test.mjs` checks 210 cases (all 15 model channels, 9 photo observables each, and electroproduction with
epsilon and with beam energy; 2,280 values) against the native Python module at relative 1e-12, and that a library `exit()`
reaches JavaScript as an `ExitStatus` that leaves other instances usable, and that an error the library prints only on stdout is visible to the caller.

## Results

- **No source changes were needed to compile the calculator** (only CMake flags: static library, GSL location, link flags).
- **Correctness:** all **107 reference cases pass** under Node with the same tolerance as the native builds (1e-3 relative).
  In headless Chrome the browser build reproduces a reference case (worst relative difference 5e-5).
- **Speed:** WebAssembly is about 1.25x to 1.5x slower than native: 20.3 s against 16.2 s for a 12,000-point photoproduction
  request (3 observables), 2.6 s against 1.7 s for a 5,000-point electroproduction one. The API limit is 5,000 points.
- **Size to download:** `.wasm` 851 kB (225 kB gzipped), JS loader 84 kB (about 20 kB gzipped), models plus the data files
  345 kB (23 kB gzipped). Roughly 270 kB gzipped in total.
- **`exit()` is contained.** The library calls `exit(1)` on bad input. In the browser that ends only that module instance,
  with the message on stderr, and a fresh instance works afterwards. The design is one instance per request, in a web worker
  (terminating the worker also gives a timeout for free).

## Surprises and open points

- Initialising a model **loads the experimental datasets it was fitted to** (to build the chi-squared data structure), even
  for a plain calculation. Skipping this is not an option: it changes some results (channel 3, by 0.2 %), presumably through
  numerical state left by the chi-squared evaluation, so the browser build ships the files. `list-data-files.py` finds them
  for every model channel: **21 files, 35 kB** (23 kB compressed together with the models), listed in `data-files.txt`
  (all models) and `data-files.json` (per model channel, for lazy loading if the list ever grows).
- Timings inside headless Chrome were not measured (virtual time); instantiation looked like milliseconds.

## Status: phase 4 is done

All of it is in place and live at <https://wcosyn.github.io/strangecalc/>: the worker wrapper (one instance per request, chunked requests for
progress and cancelling), the page driven by the worker (`web/compute.js` ports the API's validation and grid logic), CI in the emsdk container
(the 107 reference cases under Node, the module against native Python, the page in real Chrome), and publication with Pages on every push to
`main`. The compute API is kept as an optional alternative for non-Python users.

Two details that matter if you change the build:

- **The module must be linked with `-sEXIT_RUNTIME=1`** (`wasm/CMakeLists.txt`). The library calls `exit(1)` on bad input and prints some
  of its reasons on stdout, which `stdout_capture.h` captures while a model loads; the captured text is replayed on stderr by an `atexit`
  handler, and without `EXIT_RUNTIME` Emscripten never runs it, so the message is lost. `wasm/test/node-test.mjs` checks this.
- **Rebuild from a clean build directory** when you change link flags: CMake keeps `CMAKE_EXE_LINKER_FLAGS` in its cache, and a stale value
  once hid the bug above locally while CI's clean build failed.
