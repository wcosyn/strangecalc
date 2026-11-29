#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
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
        got = np.array([float(r[1]) for r in data])      # columns: E, sigma (the constant Q2 = 0 column is not shown)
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

    # units, labels and help (the maintainer's questions about the page)
    page.goto(base)
    page.wait_for_function("document.querySelectorAll('#models input').length > 0")
    page.click("#go")
    page.wait_for_function("/points/.test(document.getElementById('status').textContent)", timeout=60000)
    page.click("#toggleTable")
    head = page.eval_on_selector_all("#tableWrap th", "els => els.map(e => e.textContent)")
    check(head == ["Eγ,lab (GeV)", "σ (μb)"], f"table headers carry units, no constant Q2 column in photoproduction: {head}")
    ylab = page.eval_on_selector("#plots .plot .ytitle", "e => e.textContent") if page.locator("#plots .ytitle").count() else ""
    check("μb" in ylab, f"plot axis carries the unit: '{ylab}'")
    with page.expect_download() as dl:
        page.click("#csv")
    csv = open(dl.value.path(), encoding="utf-8").read()
    check(csv.startswith("\ufeff") and csv.splitlines()[0].lstrip("\ufeff") == '"E_γ,lab (GeV)",σ (μb)', f"CSV header with units: {csv.splitlines()[0]!r}")
    check("against" in page.inner_text("#summary") and "80 points" in page.inner_text("#summary"), f"summary: '{page.inner_text('#summary')}'")
    page.select_option("#reaction", "electro")
    labels = page.eval_on_selector_all('#var-energy .choices label', "els => els.map(e => e.textContent.trim())")
    check(any("γ*" in l for l in labels) and any(l.startswith("W") for l in labels), f"electroproduction energy labels name the virtual photon: {labels}")
    page.check('#observables input[value="diff_tl_unpol"]')
    norm = page.eval_on_selector_all('#normOptions label', "els => els.map(e => e.textContent.replace(/\\s+/g, ' ').trim())")
    check(len(norm) == 2 and norm[0] != norm[1] and "(2ε" in norm[1] and "(2ε" not in norm[0] and "√2" in norm[1], f"the two normalization options differ visibly: {norm}")
    # the digit that distinguishes the two conventions is highlighted
    hl = page.eval_on_selector_all("#normOptions .hl", "els => els.map(e => [e.textContent, getComputedStyle(e).color, getComputedStyle(e.parentElement).color])")
    check(len(hl) == 1 and hl[0][0] == "2" and hl[0][1] != hl[0][2], f"the 2 of convention 1 is highlighted (colour {hl[0][1] if hl else '?'} against {hl[0][2] if hl else '?'})")
    note = page.inner_text("#electroNote")
    check("dσU = dσT + ε dσL" in note and "not the plain sum" in note and "virtual photon" in note, "the electroproduction note explains dσ_U = dσ_T + ε dσ_L")
    norm_text = page.inner_text("#normOptions")
    check("√2 smaller" in norm_text and "√2 larger" in norm_text, "the convention text says which way the printed interference cross section moves")
    # the lepton block is only offered for observables that depend on epsilon
    page.uncheck('#observables input[value="diff_t+l"]') if page.is_checked('#observables input[value="diff_t+l"]') else None
    page.check('#observables input[value="diff_tl_epol"]')
    check(page.locator("#var-lepton").is_hidden(), "no lepton kinematics asked for the primed interference cross section")
    page.check('#observables input[value="induced_pol_y"]')
    check(page.locator("#var-lepton").is_visible(), "lepton kinematics asked for a recoil polarization")
    page.uncheck('#observables input[value="induced_pol_y"]'); page.uncheck('#observables input[value="diff_tl_epol"]'); page.check('#observables input[value="diff_t+l"]')
    # the formulas are on the page (collapsed until opened)
    check(page.locator("#electroNote details").count() == 3, "three explanations: formula and convention, flux, polarizations")
    for summary, needles in (("Flux", ["Hand", "(W² − M²)/(2M)", "equivalent photon energy", "K/K′"]),
                             ("Recoil polarizations", ["√(1−ε²)", "√(ε(1+ε))", "Every one of them depends on ε", "σ0 = RT00 + ε RL00 = dσT + ε dσL = dσU", "The denominator σ0"]),
                             ("Cross-section formula", ["√(2ε(1+ε))", "cos 2φ", "Convention 1"])):
        page.locator("#electroNote summary", has_text=summary).click()
        text = page.inner_text("#electroNote")
        check(all(n in text for n in needles), f"'{summary}' explanation shows {needles[:2]}...")
    # the energy help gives the definitions as invariants and follows the reaction
    helpe = page.inner_text("#var-energy .help")
    check("ν = P·q/M" in helpe and "(s − M² + Q²)/(2M)" in helpe and "(s − M² − Q²)/(2√s)" in helpe, f"electroproduction energy help: '{helpe[:90]}...'")
    page.select_option("#reaction", "photo")
    helpp = page.inner_text("#var-energy .help")
    check("(s − M²)/(2M)" in helpp and "ν" not in helpp, f"photoproduction energy help: '{helpp[:70]}...'")
    # a request with no physical point at all gets a clear message, not an empty plot
    page.select_option("#reaction", "photo")
    page.check('#var-energy input[value="wlab"]')
    page.fill("#energy-min", "0.1"); page.fill("#energy-max", "0.5"); page.fill("#energy-steps", "10")
    page.click("#go")
    page.wait_for_function("document.getElementById('status').textContent.length > 20 && !/Calculating/.test(document.getElementById('status').textContent)", timeout=60000)
    check(page.inner_text("#status").startswith("No physical points"), f"nothing physical: '{page.inner_text('#status')[:70]}'")

    check(not errors, f"no page errors {errors[:3] if errors else ''}")
    browser.close()
server.shutdown()
sys.exit(1 if failures else 0)
