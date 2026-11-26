#!/usr/bin/env python3
"""Browser end-to-end test of the page in WebAssembly mode (real Chrome through Playwright).

usage: e2e.py [--chrome /usr/bin/google-chrome]     (web/wasm/strangecalc.{js,wasm,data} must exist; needs `pip install playwright`)
Checks: the default calculation runs in the browser worker and plots; values agree with the native Python module when it is
importable; an invalid request gives a readable error; a running calculation can be cancelled; no page errors.
"""
import argparse, functools, http.server, os, re, sys, threading

from playwright.sync_api import sync_playwright

ap = argparse.ArgumentParser()
ap.add_argument("--chrome", default="google-chrome")
opts = ap.parse_args()
WEB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")

class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a): pass
server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=WEB))
threading.Thread(target=server.serve_forever, daemon=True).start()
base = f"http://127.0.0.1:{server.server_address[1]}/index.html"
failures = []
def check(ok, what):
    print(("PASS " if ok else "FAIL ") + what)
    if not ok: failures.append(what)

with sync_playwright() as p:
    browser = p.chromium.launch(executable_path=opts.chrome, headless=True, args=["--no-sandbox"])
    page = browser.new_page()
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on("response", lambda r: errors.append(f"{r.status} {r.url}") if r.status >= 400 else None)


    page.goto(base + "?run=1")
    page.wait_for_function("/points/.test(document.getElementById('status').textContent) || document.getElementById('status').className === 'error'", timeout=120000)
    status = page.inner_text("#status")
    check("calculated in your browser" in status and "80 points" in status, f"default run in the worker: '{status}'")
    check(page.locator(".js-plotly-plot").count() == 1, "one Plotly plot")
    page.click("#toggleTable")
    rows = page.eval_on_selector_all("#tableWrap tr", "trs => trs.map(t => [...t.querySelectorAll('td')].map(c => c.textContent))")
    data = [r for r in rows if r]
    check(len(data) == 80, "table has 80 rows")
    try:
        import numpy as np, strangecalc as sc
        m = sc.Model("rpr-2011", 1)
        x = np.linspace(0.95, 2.6, 80)
        want = m.observable("totcs", wlab=x)
        got = np.array([float(r[2]) for r in data])
        check(np.allclose(got, want, rtol=1e-6), "table values agree with native Python (7 digits shown)")
    except ImportError:
        print("SKIP comparison with Python (strangecalc not importable)")

    # an invalid request reaches the worker and comes back as a readable error
    msg = page.evaluate("""async () => {
      const r = StrangeCalcEngine.wasm({model: "nope", iso: 1, observables: ["totcs"], energy: {name: "wlab", value: 1.5}});
      try { await r.promise; return "no error"; } catch (e) { return e.message; } }""")
    check("unknown model" in msg, f"invalid request gives a readable error: '{msg}'")

    # cancel a running calculation
    msg = page.evaluate("""async () => {
      const req = {model: "rpr-2011", iso: 1, observables: ["diffcs", "P", "S", "T"], energy: {name: "wlab", value: {min: 0.9, max: 2.6, steps: 60}},
                   angle: {name: "costhkcm", value: {min: -0.95, max: 0.95, steps: 80}}};
      const r = StrangeCalcEngine.wasm(req);
      setTimeout(() => r.cancel(), 300);
      try { await r.promise; return "finished"; } catch (e) { return e.message; } }""")
    check(msg == "Cancelled.", f"a running calculation can be cancelled: '{msg}'")

    # electroproduction through the form, exactly as a user does it: switch the reaction and press Calculate. The default
    # selection must be something the library implements (switching used to leave sigma checked, which exits with an error).
    page.goto(base)
    page.wait_for_function("document.querySelectorAll('#models input').length > 0")
    page.select_option("#reaction", "electro")
    checked = page.eval_on_selector_all("#observables input:checked", "els => els.map(e => e.value)")
    check(checked == ["diff_t+l"], f"switching to electroproduction selects a valid default: {checked}")
    page.click("#go")
    page.wait_for_function("/points|rror|annot|exit/.test(document.getElementById('status').textContent)", timeout=120000)
    status = page.inner_text("#status")
    check("points" in status, f"electroproduction through the form: '{status}'")
    offered = page.eval_on_selector_all("#observables input", "els => els.map(e => e.value)")
    check("totcs" not in offered and "diffcs" not in offered and len(offered) == 13, f"electroproduction offers {len(offered)} observables, no totcs/diffcs")

    # a library failure must show the library's own message, not "Program terminated with exit(1)": force one by serving a
    # catalogue that wrongly lists totcs for electroproduction, so the request passes validation and reaches the library
    import json as _json
    cat = _json.load(open(os.path.join(WEB, "models.json")))
    cat["observables"]["electro"].append("totcs")
    page.route("**/models.json", lambda route: route.fulfill(body=_json.dumps(cat), content_type="application/json"))
    page.goto(base)
    msg = page.evaluate("""async () => {
      const r = StrangeCalcEngine.wasm({model: "rpr-2011", iso: 1, reaction: "electro", observables: ["totcs"],
                                         energy: {name: "w", value: 1.8}, qsquared: 0.5});
      try { await r.promise; return "no error"; } catch (e) { return e.message; } }""")
    check("not implemented" in msg and "exit(1)" not in msg, f"a library error shows its reason: '{msg}'")

    check(not errors, f"no page errors {errors[:3] if errors else ''}")
    browser.close()
server.shutdown()
sys.exit(1 if failures else 0)
