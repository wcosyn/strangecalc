// SPDX-License-Identifier: GPL-2.0-or-later
// The calculation behind the web page, without DOM and without WebAssembly: a port of api/strangecalc_api/compute.py
// and the argument handling of python/strangecalc/model.py. Given a request (same JSON as POST /calculate), the model
// catalogue (same JSON as GET /models) and an engine that evaluates one observable at points, it returns
// {columns, rows} exactly like the API (NaN becomes null).
//
// engine = { open(specPath, iso) -> handle, calculate(handle, format, v1, v2, v3, observable, electro, dsdomega,
//            elecNorm, beamEnergy, epsilon) -> Float64Array, close(handle) }   (MeV and MeV^2, as in core/CoreModel.h)
(function (root) {
  "use strict";

  const ENERGY = { w: 1e3, wlab: 1e3, wcm: 1e3, s: 1e6 };
  const ANGLE = { costhkcm: 1, t: 1e6, u: 1e6 };       // t and u are the (negative) Mandelstam variables
  const ISO_DIR = { 1: "1+4", 2: "2+6", 3: "3+5", 8: "8+10", 10: "8+10" };
  const MAX_POINTS = 5000, MAX_OBSERVABLES = 12;
  const CHUNK = 250;                                    // points per engine call (progress and responsiveness)

  const isObject = (x) => x !== null && typeof x === "object" && !Array.isArray(x);
  const finite = (x) => typeof x === "number" && Number.isFinite(x);

  function axis(v) {
    if (isObject(v)) {
      // numpy.linspace, bit for bit: start + i * step, and the last point is exactly stop
      const out = new Array(v.steps);
      const step = v.steps > 1 ? (v.max - v.min) / (v.steps - 1) : 0;
      for (let i = 0; i < v.steps; i++) out[i] = i * step + v.min;
      if (v.steps > 1) out[v.steps - 1] = v.max;
      return out;
    }
    return [v];
  }

  function checkValue(v, what) {
    if (isObject(v)) {
      if (!finite(v.min) || !finite(v.max) || !Number.isInteger(v.steps) || v.steps < 1 || v.steps > MAX_POINTS)
        throw new Error(`invalid range for ${what}`);
      if (v.max < v.min) throw new Error(`max must not be smaller than min (${what})`);
      if (v.steps === 1 && v.max !== v.min) throw new Error(`steps=1 needs min == max (${what})`);
    } else if (!finite(v)) throw new Error(`invalid value for ${what}`);
  }

  // Same checks as the API (pydantic schema in schema.py plus compute.validate). Throws Error with a readable message.
  function validate(req, catalogue) {
    const models = catalogue.models;
    if (typeof req.model !== "string" || !(req.model in models))
      throw new Error(`unknown model '${req.model}'; available: ${Object.keys(models).sort().join(", ")}`);
    const folder = req.model + (req.pure_background ? "-background" : "");
    if (!(folder in models) || !models[folder].includes(req.iso))
      throw new Error(`no parameter set for model='${req.model}' iso=${req.iso}${req.pure_background ? " (pure background)" : ""}`);
    const reaction = req.reaction || "photo";
    if (reaction !== "photo" && reaction !== "electro") throw new Error("reaction must be 'photo' or 'electro'");
    const obs = req.observables;
    if (!Array.isArray(obs) || obs.length < 1 || obs.length > MAX_OBSERVABLES)
      throw new Error(`give 1 to ${MAX_OBSERVABLES} observables`);
    const bad = obs.filter((o) => !catalogue.observables[reaction].includes(o));
    if (bad.length) throw new Error(`unknown ${reaction} observable(s) ${JSON.stringify(bad)}`);
    if (!req.energy || !(req.energy.name in ENERGY))
      throw new Error(`energy variable must be one of ${Object.keys(ENERGY).join(", ")}`);
    checkValue(req.energy.value, "the energy variable");
    if (req.angle) {
      if (!(req.angle.name in ANGLE)) throw new Error(`angle variable must be one of ${Object.keys(ANGLE).join(", ")}`);
      checkValue(req.angle.value, "the angular variable");
    } else if (obs.some((o) => o !== "totcs")) throw new Error("an angle variable is required for every observable except totcs");
    checkValue(req.qsquared === undefined ? 0 : req.qsquared, "the photon virtuality");
    if (reaction === "electro" && req.epsilon != null && req.beam_energy != null)
      throw new Error("give epsilon or beam_energy, not both");
    if (req.epsilon != null && !finite(req.epsilon)) throw new Error("invalid epsilon");
    if (req.beam_energy != null && !(finite(req.beam_energy) && req.beam_energy > 0)) throw new Error("invalid beam energy");
    const n = axis(req.energy.value).length * (req.angle ? axis(req.angle.value).length : 1) *
      axis(req.qsquared === undefined ? 0 : req.qsquared).length;
    if (n > MAX_POINTS) throw new Error(`grid has ${n} points; the limit is ${MAX_POINTS}`);
  }

  // Grid and engine arguments of a request (all units converted to MeV / MeV^2).
  function plan(req, catalogue) {
    validate(req, catalogue);
    const reaction = req.reaction || "photo";
    const electro = reaction === "electro";
    const eAxis = axis(req.energy.value), aAxis = req.angle ? axis(req.angle.value) : [0];
    const qAxis = axis(req.qsquared === undefined ? 0 : req.qsquared);
    const n = eAxis.length * aAxis.length * qAxis.length;
    const colE = new Array(n), colA = new Array(n), colQ = new Array(n);
    let k = 0;                                           // energy slowest, then angle, then Q^2 (numpy meshgrid 'ij')
    for (const e of eAxis) for (const a of aAxis) for (const q of qAxis) { colE[k] = e; colA[k] = a; colQ[k] = q; k++; }
    const aName = req.angle ? req.angle.name : "costhkcm";
    const folder = req.model + (req.pure_background ? "-background" : "");
    const sub = req.model === "VR-2014" && req.iso === 1 ? "1" : ISO_DIR[req.iso];
    const fill = (x) => new Float64Array(n).fill(x);
    const beam = fill(NaN), eps = fill(NaN);
    if (electro) {
      if (req.epsilon != null) eps.fill(req.epsilon);
      if (req.beam_energy != null) beam.fill(req.beam_energy * 1e3);
    }
    return {
      n, electro, dsdomega: (req.ang_diff || "Omega") === "Omega", elecNorm: req.elec_norm || 0, iso: req.iso,
      specPath: `/share/models/${folder}/iso${sub}/init/fit_specification`,
      format: `${req.energy.name}:${aName}:qsquared`,
      columns: [req.energy.name, ...(req.angle ? [req.angle.name] : []), "qsquared", ...req.observables],
      userColumns: req.angle ? [colE, colA, colQ] : [colE, colQ],
      v1: Float64Array.from(colE, (x) => x * ENERGY[req.energy.name]),
      v2: Float64Array.from(colA, (x) => x * ANGLE[aName]),
      v3: Float64Array.from(colQ, (x) => x * 1e6),
      beam, eps, observables: req.observables,
    };
  }

  const slice = (a, i, j) => a.subarray(i, j);

  // Run a request. onProgress(fraction) is called after every chunk. Returns {columns, rows}.
  async function run(req, catalogue, engine, onProgress) {
    const p = plan(req, catalogue);
    const handle = await engine.open(p.specPath, p.iso);
    const values = [];
    try {
      const total = p.n * p.observables.length;
      let done = 0;
      for (const obs of p.observables) {
        const col = new Float64Array(p.n);
        for (let i = 0; i < p.n; i += CHUNK) {
          const j = Math.min(i + CHUNK, p.n);
          col.set(await engine.calculate(handle, p.format, slice(p.v1, i, j), slice(p.v2, i, j), slice(p.v3, i, j), obs,
            p.electro, p.dsdomega, p.elecNorm, slice(p.beam, i, j), slice(p.eps, i, j)), i);
          done += j - i;
          if (onProgress) onProgress(done / total);
        }
        values.push(col);
      }
    } finally {
      await engine.close(handle);
    }
    const rows = new Array(p.n);
    for (let i = 0; i < p.n; i++) {
      const row = [];
      for (const c of p.userColumns) row.push(c[i]);
      for (const c of values) row.push(Number.isNaN(c[i]) ? null : c[i]);
      rows[i] = row;
    }
    return { columns: p.columns, rows };
  }

  // The message to show when the library ended the instance with exit(): it prints its reason on stderr ("ERROR: <reason>", or e.g.
  // "Error in calculate_electro_observable(): Observable of type 'totcs' not implemented!") or, for some errors, on stdout
  // ("No info about EM form factor for X was found!"). Prefer a tagged ERROR line, then the last stderr lines, then stdout lines that
  // look like an error, then the exception's own text.
  function libraryError(e, stderr, stdout) {
    const clean = (a) => (a || []).map((l) => l.trim()).filter((l) => l && !/^(INFO|WARNING) in /.test(l) && !/^(=+>|#+)/.test(l));
    const err = clean(stderr), out = clean(stdout);
    const tagged = err.filter((l) => /ERROR:/.test(l));
    if (tagged.length) return tagged[tagged.length - 1].replace(/^.*ERROR:\s*/, "").trim();
    if (err.length) return err.slice(-2).join(" ");
    const said = out.filter((l) => /error|no info|not found|could not|not implemented|does not exist|unknown|invalid|was found/i.test(l));
    if (said.length) return said.slice(-2).join(" ");
    return (e && e.message) || String(e);
  }

  const api = { libraryError, validate, plan, run, axis, MAX_POINTS, MAX_OBSERVABLES, CHUNK };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.StrangeCalcCompute = api;
})(typeof self !== "undefined" ? self : globalThis);
