# WebAssembly spike (phase 4)

Question: can the ROOT-free calculator run in the browser, so the web calculator needs no backend?
Answer after a time-boxed spike: **yes, and it is easy.** Nothing here is production code; it shows the build and the checks.

## What was done

All inside the official `emscripten/emsdk` image (emcc 7.0.1, Node 24):

    mkdir -p wasm/work
    D="docker run --rm -u $(id -u):$(id -g) -v $PWD:/src -v $PWD/wasm/work:/work -e HOME=/tmp emscripten/emsdk"
    $D bash /src/wasm/build-gsl.sh       # GSL 2.8 as a static wasm library (about 1 minute, no patches)
    $D bash /src/wasm/build-cli.sh       # strangeCalculator for Node (NODERAWFS)
    $D bash /src/wasm/run-reference.sh   # all 107 reference cases against the 2014 binary's output
    $D bash /src/wasm/build-web.sh       # browser build: factory createStrangeCalc, models and data packed in .data

`wasm/test/index.html` is a browser test (reference case, a second instance, a forced library `exit()`, an instance after
the failure); serve it next to the files of `build-web.sh` with `python3 -m http.server` and open it in Chrome.

## Results

- **No source changes were needed to compile the calculator** (only CMake flags: static library, GSL location, link flags).
- **Correctness:** all **107 reference cases pass** under Node with the same tolerance as the native builds (1e-3 relative).
  In headless Chrome the browser build reproduces a reference case (worst relative difference 5e-5).
- **Speed:** WebAssembly is about 1.25x to 1.5x slower than native: 20.3 s against 16.2 s for a 12,000-point photoproduction
  request (3 observables), 2.6 s against 1.7 s for a 5,000-point electroproduction one. The API limit is 5,000 points.
- **Size to download:** `.wasm` 851 kB (225 kB gzipped), JS loader 84 kB (about 20 kB gzipped), models plus the data files
  below 780 kB (111 kB gzipped; the models alone are 20 kB gzipped). Roughly 350 kB in total, less with lazy loading.
- **`exit()` is contained.** The library calls `exit(1)` on bad input. In the browser that ends only that module instance,
  with the message on stderr, and a fresh instance works afterwards. The design is one instance per request, in a web worker
  (terminating the worker also gives a timeout for free).

## Surprises and open points

- A calculation opens a few files of the **experimental data folder** (`data/electro/...`, `data/photo/iso.3/diff.clas.03`:
  21 small files over the 107 reference cases) even for photoproduction. The spike packs `electro/` and `photo/iso.3` whole.
  Find out why the calculator reads them (probably the kinematics of the data points) and either avoid it or load them lazily.
- The program prints text tables; the front-end would parse them into the same `{columns, rows}` structure as the API, or
  a thin embind function (like `python/src/_core.cpp`) could return arrays directly.
- Timings inside headless Chrome were not measured (virtual time); instantiation looked like milliseconds.

## What a full phase 4 still needs (my estimate: 2 to 4 days)

1. A worker wrapper: one instance per request, chunked requests for progress and cancelling, errors mapped like the API's.
2. Replace the `fetch` in `web/app.js` by the worker (the form and plots stay); reimplement the API's validation in `calc.js`.
3. Decide how the table is parsed, or write the embind entry point.
4. Lazy loading of the data files, or removing the need for them.
5. CI: build GSL and the module in the emsdk container, run the 107 cases under Node and a browser smoke test, publish with Pages.
6. Keep the compute API as an optional alternative (HTTP access for non-Python users), or retire it.
