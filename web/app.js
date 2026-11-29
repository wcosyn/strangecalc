// SPDX-License-Identifier: GPL-2.0-or-later
(function () {
  "use strict";
  const SC = window.StrangeCalc;
  const $ = (id) => document.getElementById(id);
  const API = (new URLSearchParams(location.search).get("api") || window.STRANGECALC_API || "").replace(/\/$/, "");
  let catalogue = null;   // GET /models
  let last = null;        // {request, result}

  const el = (tag, attrs = {}, html = "") => {
    const e = document.createElement(tag);
    Object.entries(attrs).forEach(([k, v]) => e.setAttribute(k, v));
    e.innerHTML = html;
    return e;
  };
  const radioValue = (name) => document.querySelector(`input[name="${name}"]:checked`).value;
  const setStatus = (msg, error = false) => { $("status").textContent = msg; $("status").className = error ? "error" : ""; };

  // --- kinematic variable widgets --------------------------------------------------------------
  // A variable is ONE physical quantity. Its radio buttons are alternative ways to express it (so they cannot conflict);
  // "Fixed" gives one value, "Range" a scan.
  const vars = {};
  const choicesOf = (id) => (typeof vars[id].choices === "function" ? vars[id].choices() : vars[id].choices);
  function renderNames(id) {
    const box = vars[id].names;
    const keep = box.querySelector("input:checked")?.value ?? vars[id].defaultName;
    box.innerHTML = "";
    for (const [key, [text]] of Object.entries(choicesOf(id))) {
      const l = el("label", {}, `<input type="radio" name="${id}-name" value="${key}"> ${text}`);
      l.querySelector("input").checked = key === keep;
      l.querySelector("input").addEventListener("change", () => { refreshUnit(id); updateSummary(); });
      box.append(l);
    }
    refreshUnit(id);
    if (typeof vars[id].help === "function") vars[id].helpEl.innerHTML = vars[id].help();
  }
  function makeVar(id, title, choices, defaults, fixedOnly = false, help = "") {
    const box = el("div", { class: "var", id: `var-${id}` });
    box.append(el("div", { class: "title" }, title));
    const helpEl = el("p", { class: "note help" }, typeof help === "function" ? help() : help);
    if (help) box.append(helpEl);
    const names = el("div", { class: "choices" });
    vars[id] = { box, choices, fixedOnly, names, defaultName: defaults.name, help, helpEl };
    if (choices) { box.append(names); }
    const mode = el("div", { class: "choices" }, (fixedOnly ? [] : ["fixed", "range"]).map((m) =>
      `<label><input type="radio" name="${id}-mode" value="${m}" ${m === defaults.mode ? "checked" : ""}> ${m[0].toUpperCase() + m.slice(1)}</label>`).join(""));
    const fixed = el("div", { class: "choices", "data-for": "fixed" },
      `<input type="number" step="any" id="${id}-value" value="${defaults.value}"> <span class="unit"></span>`);
    const range = fixedOnly ? el("div") : el("div", { class: "choices", "data-for": "range" },
      `<input type="number" step="any" id="${id}-min" value="${defaults.min}"> to <input type="number" step="any" id="${id}-max" value="${defaults.max}"> <span class="unit"></span>
       &nbsp;<label>steps <input type="number" step="1" min="1" id="${id}-steps" value="${defaults.steps}" style="width:5em"></label>`);
    box.append(mode, fixed, range);
    mode.addEventListener("change", () => refreshMode(id));
    $("vars").append(box);
    refreshMode(id);
    if (choices) renderNames(id);
  }
  function refreshMode(id) {
    const m = vars[id].fixedOnly ? "fixed" : radioValue(`${id}-mode`);
    vars[id].box.querySelectorAll("[data-for]").forEach((d) => { d.hidden = d.dataset.for !== m; });
  }
  function refreshUnit(id) {
    const unit = choicesOf(id)[radioValue(`${id}-name`)][1];
    vars[id].box.querySelectorAll(".unit").forEach((u) => { u.textContent = unit; });
  }
  function readVar(id, choices) {
    const v = (s) => $(`${id}-${s}`).value;
    return { name: choices ? radioValue(`${id}-name`) : id,
      mode: vars[id].fixedOnly ? "fixed" : radioValue(`${id}-mode`),
      value: v("value"), min: vars[id].fixedOnly ? "" : v("min"), max: vars[id].fixedOnly ? "" : v("max"),
      steps: vars[id].fixedOnly ? "" : v("steps") };
  }

  // --- form state --------------------------------------------------------------------------------
  function reaction() { return $("reaction").value; }
  function iso() { return Number(radioValue("iso")); }
  function model() { return radioValue("model"); }

  function buildIso() {
    const box = $("iso");
    const keep = box.querySelector("input:checked")?.value;
    box.innerHTML = "";
    const names = SC.REACTIONS[reaction()];
    for (const [k, text] of Object.entries(names)) {
      const l = el("label", {}, `<input type="radio" name="iso" value="${k}"> ${text}`);
      box.append(l);
    }
    const target = [...box.querySelectorAll("input")].find((i) => i.value === keep) || box.querySelector("input");
    target.checked = true;
    box.querySelectorAll("input").forEach((i) => i.addEventListener("change", buildModels));
    buildModels();
  }

  function buildModels() {
    const box = $("models");
    const keep = box.querySelector("input:checked")?.value;
    box.innerHTML = "";
    const avail = catalogue ? catalogue.models : {};
    for (const [name, info] of Object.entries(SC.MODELS)) {
      const ok = !catalogue || (avail[name] || []).includes(iso());
      const l = el("label", {}, `<input type="radio" name="model" value="${name}" ${ok ? "" : "disabled"}> ${info.label}`);
      box.append(l);
    }
    const inputs = [...box.querySelectorAll("input:not(:disabled)")];
    (inputs.find((i) => i.value === keep) || inputs[0]).checked = true;
    box.querySelectorAll("input").forEach((i) => i.addEventListener("change", refreshModel));
    refreshModel();
  }

  function refreshModel() {
    const m = model();
    const bg = catalogue && (catalogue.models[`${m}-background`] || []).includes(iso());
    $("pureBackground").disabled = catalogue ? !bg : false;
    if ($("pureBackground").disabled) $("pureBackground").checked = false;
    const refs = SC.MODELS[m].refs.map(([t, u]) => `<a href="${u}" target="_blank" rel="noopener">${t}</a>`).join(" and ");
    $("refs").innerHTML = `${SC.MODELS[m].label} model: ${refs}`;
  }

  function buildObservables() {
    const box = $("observables");
    const keep = new Set([...box.querySelectorAll("input:checked")].map((i) => i.value));
    // keep what is still offered; if nothing is left (e.g. sigma when switching to electroproduction, which has no total cross
    // section) select a sensible default for the reaction
    const offered = new Set(SC.OBSERVABLES[reaction()].flatMap(([, items]) => items.map(([n]) => n)));
    for (const k of [...keep]) if (!offered.has(k)) keep.delete(k);
    if (!keep.size) keep.add(reaction() === "photo" ? "totcs" : "diff_t+l");
    box.innerHTML = "";
    for (const [group, items] of SC.OBSERVABLES[reaction()]) {
      box.append(el("div", { class: "group" }, group));
      const row = el("div", { class: "choices" });
      for (const [name, text] of items) {
        const l = el("label", {}, `<input type="checkbox" value="${name}"> ${text}`);
        const input = l.querySelector("input");
        input.checked = keep.has(name);
        input.addEventListener("change", refreshOptions);
        row.append(l);
      }
      box.append(row);
    }
    $("asymNote").hidden = reaction() !== "photo";
    $("electroNote").hidden = reaction() !== "electro";
    refreshOptions();
  }
  function selected() { return [...$("observables").querySelectorAll("input:checked")].map((i) => i.value); }

  function refreshOptions() {
    const obs = selected();
    $("diffOptions").hidden = !obs.some((o) => SC.DIFFERENTIAL.has(o));
    $("normOptions").hidden = !obs.some((o) => SC.NORMALIZED.has(o));
    $("var-angle").hidden = !obs.some((o) => o !== "totcs");
    $("var-q2").hidden = reaction() !== "electro";
    $("var-lepton").hidden = !(reaction() === "electro" && obs.some((o) => SC.NEEDS_LEPTON.has(o)));
  }

  function formState() {
    return {
      reaction: reaction(), iso: iso(), model: model(), pureBackground: $("pureBackground").checked,
      observables: selected(), angDiff: radioValue("angDiff"), elecNorm: radioValue("elecNorm"),
      energy: readVar("energy", SC.ENERGY), angle: readVar("angle", SC.ANGLE), q2: readVar("q2"),
      lepton: { name: radioValue("lepton-name"), value: $("lepton-value").value },
    };
  }

  // --- results -----------------------------------------------------------------------------------
  function plotResults(req, result) {
    const box = $("plots");
    box.innerHTML = "";
    const rx = req.reaction || "photo";
    const nameOf = (c) => SC.htmlToText(SC.variableLabel(c, rx)[0]);
    const { xcol, panels } = SC.panels(result, req, nameOf);
    const xtitle = (c) => { const [n, u] = SC.variableLabel(c, rx); return u ? `${n} (${u})` : n; };
    if (!xcol) { box.append(el("p", { class: "note" }, "Nothing is scanned, so there is no plot; see the table.")); return; }
    const dark = matchMedia("(prefers-color-scheme: dark)").matches;
    const fg = dark ? "#e4e7ee" : "#1d2330", grid = dark ? "#2e3441" : "#e3e6ec";
    for (const p of panels) {
      const div = el("div", { class: "plot" });
      box.append(div);
      const traces = p.series.map((s) => ({ x: s.x, y: s.y, mode: "lines", name: s.name, connectgaps: false }));
      Plotly.newPlot(div, traces, {
        margin: { t: 24, r: 16, b: 48, l: 64 }, paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)",
        font: { color: fg }, xaxis: { title: { text: xtitle(xcol) }, gridcolor: grid },
        yaxis: { title: { text: SC.label(p.observable, req.ang_diff) }, gridcolor: grid },
        showlegend: p.series.length > 1 || !!p.series[0].name,
      }, { responsive: true, displaylogo: false });
    }
  }

  function showTable(result, req) {
    const t = el("table");
    const shown = SC.displayResult(result, req);
    t.innerHTML = "<tr>" + SC.columnTitles(shown, req).map((c) => `<th>${c.html}</th>`).join("") + "</tr>" +
      shown.rows.slice(0, 1000).map((r) => "<tr>" + r.map((x) => x === null ? '<td title="outside the physical region">–</td>' : `<td>${+x.toPrecision(7)}</td>`).join("") + "</tr>").join("");
    $("tableWrap").replaceChildren(t);
  }

  // --- engine -----------------------------------------------------------------------------------
  // "wasm": the calculation runs in the browser (a web worker); "api": the compute API. Default: wasm when the module is
  // published next to the page, else the API. Override with ?engine=wasm|api or window.STRANGECALC_ENGINE.
  const PARAMS = new URLSearchParams(location.search);
  let engineName = PARAMS.get("engine") || window.STRANGECALC_ENGINE || "auto";
  let running = null;   // {cancel}

  async function resolveEngine() {
    if (engineName === "auto") engineName = (await window.StrangeCalcEngine.wasmAvailable("")) ? "wasm" : "api";
    return engineName;
  }

  async function calculate(ev) {
    ev.preventDefault();
    let req;
    try { req = SC.buildRequest(formState()); } catch (e) { setStatus(e.message, true); return; }
    if (SC.gridSize(req) > (catalogue ? catalogue.limits.max_points : 5000)) { setStatus("Too many points (limit 5000).", true); return; }
    $("go").disabled = true;
    $("cancel").hidden = false;
    setStatus("Calculating…");
    try {
      const name = await resolveEngine();
      running = name === "wasm"
        ? window.StrangeCalcEngine.wasm(req, { base: "", onProgress: (f) => setStatus(`Calculating… ${Math.round(f * 100)} %`) })
        : window.StrangeCalcEngine.api(req, { apiUrl: API });
      const body = await running.promise;
      last = { req, result: body };
      $("results").hidden = false;
      const miss = SC.unphysical(body, req);
      plotResults(req, body);
      showTable(body, req);
      $("dimensionless").hidden = !req.observables.some((o) => SC.unit(o, req.ang_diff) === "");
      const where = name === "wasm" ? " (calculated in your browser)" : "";
      if (miss.allMissing === miss.total)
        setStatus("No physical points: every point is outside the physical region (below the reaction threshold, or outside the " +
          "allowed range of t or u at that energy). Try a higher energy or another angle.", true);
      else
        setStatus(`${body.rows.length} points${where}` + (miss.allMissing ? `; ${miss.allMissing} outside the physical region, left out of the plots` : "") + ".");
    } catch (e) {
      setStatus(e instanceof TypeError ? "Cannot reach the calculation server." : e.message, e.message !== "Cancelled.");
    } finally { running = null; $("go").disabled = false; $("cancel").hidden = true; }
  }

  function download() {
    if (!last) return;
    // header with units; the byte order mark makes Excel read the Greek letters as UTF-8
    const shown = SC.displayResult(last.result, last.req);
    const csv = "\ufeff" + SC.toCSV(shown, SC.columnTitles(shown, last.req).map((c) => c.text));
    const a = el("a", { href: URL.createObjectURL(new Blob([csv], { type: "text/csv;charset=utf-8" })), download: "strangecalc.csv" });
    document.body.append(a); a.click(); a.remove();
  }

  // --- what will be calculated ---------------------------------------------------------------------
  function updateSummary() {
    let text = "";
    try {
      const f = formState();
      if (f.observables.length) {
        const p = SC.describePlan(f);
        text = p.html + (p.total > (catalogue ? catalogue.limits.max_points : 5000) ? ` <b class="error">That is more than the limit of ${catalogue ? catalogue.limits.max_points : 5000} points.</b>` : "");
      } else text = "Select at least one observable.";
    } catch (e) { text = ""; }
    $("summary").innerHTML = text;
  }

  // --- start -------------------------------------------------------------------------------------
  makeVar("energy", "Energy", () => SC.energyChoices(reaction()), { name: "wlab", mode: "range", value: 1.5, min: 0.95, max: 2.6, steps: 80 }, false,
    () => SC.energyHelp(reaction()));
  makeVar("angle", "Angle", SC.ANGLE, { name: "costhkcm", mode: "fixed", value: 0, min: -1, max: 1, steps: 21 }, false,
    "Production angle of the meson. cos θ<sub>cm</sub>, t and u describe the same quantity: pick one. t and u are the " +
    "(negative) Mandelstam variables, so t = −0.3 means −t = 0.3 GeV². At a given energy only part of the range is physical; the rest is left out.");
  makeVar("q2", "Photon virtuality Q² (GeV²)", null, { mode: "fixed", value: 0.5, min: 0.1, max: 2, steps: 10 }, false,
    "Q² = −q² of the virtual photon (≥ 0).");
  makeVar("lepton", "Lepton kinematics",
    { epsilon: ["ε", ""], beam_energy: ["E<sub>e,lab</sub>", "GeV"] }, { name: "epsilon", mode: "fixed", value: 0.5 }, true,
    "Needed only by the observables that depend on ε: dσ<sub>U</sub> = dσ<sub>T</sub> + ε dσ<sub>L</sub> and the recoil polarizations (formulas under the observables). " +
    "None of the other cross sections depends on it. ε (the longitudinal-transverse polarization ratio of the virtual photon) and the beam energy E are two ways to give it: " +
    "ε = 1/(1 + 2|q|²/Q² · tan²(θ<sub>e</sub>/2)), with cos θ<sub>e</sub> = 1 − Q²/(2EE′), E′ = E − ν and |q|² = ν² + Q² (ν = (W² − M² + Q²)/(2M)). Pick one.");
  $("asymRef").textContent = SC.ASYMMETRY_REF[0];
  $("asymRef").href = SC.ASYMMETRY_REF[1];
  $("reaction").addEventListener("change", () => { buildIso(); buildObservables(); renderNames("energy"); updateSummary(); });
  $("form").addEventListener("input", updateSummary);
  $("form").addEventListener("change", updateSummary);
  $("form").addEventListener("submit", calculate);
  $("csv").addEventListener("click", download);
  $("toggleTable").addEventListener("click", () => {
    $("tableWrap").hidden = !$("tableWrap").hidden;
    $("toggleTable").textContent = $("tableWrap").hidden ? "Show table" : "Hide table";
  });
  buildIso();
  buildObservables();
  updateSummary();

  $("cancel").addEventListener("click", () => { if (running) running.cancel(); });
  // the model catalogue is a static file next to the page (identical to the API's GET /models)
  fetch("models.json").then((r) => { if (!r.ok) throw new Error(); return r.json(); })
    .catch(() => fetch(`${API}/models`).then((r) => r.json()))
    .then((c) => { catalogue = c; buildModels(); setStatus("");
      if (PARAMS.has("run")) $("form").requestSubmit(); })
    .catch(() => setStatus("Cannot load the model catalogue.", true));
})();
