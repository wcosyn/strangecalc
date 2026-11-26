# strangecalc web front-end

A static page (no server code) that calculates **in the browser** with WebAssembly (default) or calls the compute API in
`../api`, and plots the result with Plotly. It replaces the old `website/strangecalc-site` form (which sent raw form values to a PHP shell command and
must never be deployed again).

- `calc.js`: the logic without DOM (form state to API request, grid size, splitting the result into plots, CSV)
- `app.js`: the form and plots
- `compute.js`: the calculation without DOM: port of the API's grid and unit logic, run with an engine that evaluates points
- `engine.js`, `worker.js`: the two engines. WebAssembly runs in a web worker, one per request (a library `exit()` or a
  hang is harmless; cancel and a 120 s timeout terminate the worker). The API engine posts to `/calculate`
- `models.json`: the model catalogue, identical to the API's `GET /models` (regenerate with `wasm/make-catalogue.py`; an API
  test checks it)
- `wasm/` (generated, not in git): `strangecalc.js/.wasm/.data` from `wasm/build-web.sh`
- `config.js`: the API address. Local default `http://localhost:8000`; `?api=URL` overrides it; the Pages workflow
  writes it from the repository variable `STRANGECALC_API_URL`
- `tests/unit.html`: unit tests for `calc.js`, run in headless Chrome by CI
- `tests/compute-node.mjs`: runs `compute.js` with the real WebAssembly module under Node on `tests/requests.json` and
  compares with the API's results (`make-expected.py`); also checks that `tests/invalid-requests.json` are rejected
- `tests/e2e.py`: the page in real Chrome (Playwright): worker calculation, plot, table values against native Python, errors,
  cancel, electroproduction

Run it locally with WebAssembly (no server):

    # build the module once (see ../wasm/README.md), then
    mkdir -p web/wasm && cp wasm/work/build-web/wasm/strangecalc.* web/wasm/
    python3 -m http.server 8080 --directory web        # then open http://localhost:8080
    # add ?run=1 to calculate the default setup on load, ?engine=api to use the API instead

With the API instead:

    docker build -f Dockerfile.api -t strangecalc-api .
    docker run --rm -p 8000:8000 strangecalc-api

Not carried over from the old form: list domains and synchronized lists (a range or a fixed value per variable
only), and step size as an alternative to the number of steps.
