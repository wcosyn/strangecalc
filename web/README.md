# strangecalc web front-end

A static page (no build step, no server code) that calls the compute API in `../api` and plots the result with
Plotly. It replaces the old `website/strangecalc-site` form (which sent raw form values to a PHP shell command and
must never be deployed again).

- `calc.js`: the logic without DOM (form state to API request, grid size, splitting the result into plots, CSV)
- `app.js`: the form and plots
- `config.js`: the API address. Local default `http://localhost:8000`; `?api=URL` overrides it; the Pages workflow
  writes it from the repository variable `STRANGECALC_API_URL`
- `tests/unit.html`: unit tests for `calc.js`, run in headless Chrome by CI

Run it locally:

    docker build -f Dockerfile.api -t strangecalc-api .
    docker run --rm -p 8000:8000 strangecalc-api
    python3 -m http.server 8080 --directory web        # then open http://localhost:8080
    # add ?run=1 to calculate the default setup on load

Not carried over from the old form: list domains and synchronized lists (a range or a fixed value per variable
only), and step size as an alternative to the number of steps.
