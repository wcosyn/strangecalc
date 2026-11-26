// Pure logic of the calculator page (no DOM), shared by app.js and the Node tests.
(function (root) {
  "use strict";

  const REACTIONS = {
    photo: {
      1: "p(γ,K⁺)Λ", 2: "p(γ,K⁺)Σ⁰", 3: "p(γ,K⁰)Σ⁺", 8: "p(γ,π⁺)n", 10: "n(γ,π⁻)p",
    },
    electro: {
      1: "p(e,e′K⁺)Λ", 2: "p(e,e′K⁺)Σ⁰", 3: "p(e,e′K⁰)Σ⁺", 8: "p(e,e′π⁺)n", 10: "n(e,e′π⁻)p",
    },
  };

  // observable name -> label (HTML for Plotly axis titles and for the form)
  const OBSERVABLES = {
    photo: [
      ["Cross sections", [["totcs", "σ"], ["diffcs", "dσ"]]],
      ["Single asymmetries", [["S", "Σ"], ["T", "T"], ["P", "P"]]],
      ["Beam-target asymmetries", [["E", "E"], ["F", "F"], ["G", "G"], ["H", "H"]]],
      ["Beam-recoil asymmetries", [["C_x", "C<sub>x</sub>"], ["C_z", "C<sub>z</sub>"], ["O_x", "O<sub>x</sub>"], ["O_z", "O<sub>z</sub>"],
        ["C_xp", "C<sub>x′</sub>"], ["C_zp", "C<sub>z′</sub>"], ["O_xp", "O<sub>x′</sub>"], ["O_zp", "O<sub>z′</sub>"]]],
      ["Target-recoil asymmetries", [["T_x", "T<sub>x</sub>"], ["T_z", "T<sub>z</sub>"], ["L_x", "L<sub>x</sub>"], ["L_z", "L<sub>z</sub>"],
        ["T_xp", "T<sub>x′</sub>"], ["T_zp", "T<sub>z′</sub>"], ["L_xp", "L<sub>x′</sub>"], ["L_zp", "L<sub>z′</sub>"]]],
      ["Transversity amplitudes (normalized)", [["a1_R", "Re a₁"], ["a1_I", "Im a₁"], ["a2_R", "Re a₂"], ["a2_I", "Im a₂"],
        ["a3_R", "Re a₃"], ["a3_I", "Im a₃"], ["a4_R", "Re a₄"], ["a4_I", "Im a₄"]]],
      ["Helicity amplitudes (normalized)", [["h1_R", "Re h₁"], ["h1_I", "Im h₁"], ["h2_R", "Re h₂"], ["h2_I", "Im h₂"],
        ["h3_R", "Re h₃"], ["h3_I", "Im h₃"], ["h4_R", "Re h₄"], ["h4_I", "Im h₄"]]],
    ],
    electro: [
      ["Cross sections", [["totcs", "σ"], ["diffcs", "dσ"]]],
      ["Non-interference cross sections", [["diff_l", "dσ<sub>L</sub>"], ["diff_t", "dσ<sub>T</sub>"], ["diff_t+l", "dσ<sub>T+L</sub>"]]],
      ["Interference cross sections", [["diff_tl_unpol", "dσ<sub>LT</sub>"], ["diff_tt_unpol", "dσ<sub>TT</sub>"],
        ["diff_tl_epol", "dσ<sub>LT′</sub>"], ["diff_tt_epol", "dσ<sub>TT′</sub>"]]],
      ["Induced recoil polarization", [["induced_pol_y", "P⁰<sub>y″</sub>"], ["induced_pol_n", "P⁰<sub>n</sub>"]]],
      ["Transferred recoil polarization", [["transf_pol_x", "P′<sub>x″</sub>"], ["transf_pol_z", "P′<sub>z″</sub>"],
        ["transf_pol_l", "P′<sub>l</sub>"], ["transf_pol_t", "P′<sub>t</sub>"]]],
    ],
  };

  const ENERGY = { w: ["W", "GeV"], wlab: ["E<sub>γ,lab</sub>", "GeV"], wcm: ["E<sub>γ,cm</sub>", "GeV"], s: ["s", "GeV²"] };
  const ANGLE = { costhkcm: ["cos θ<sub>cm</sub>", ""], t: ["t (negative)", "GeV²"], u: ["u", "GeV²"] };

  const MODELS = {
    "rpr-2011": { label: "RPR-2011", refs: [["Phys. Rev. C 86, 015212 (2012)", "https://arxiv.org/abs/1205.2195"]] },
    "rpr-2007": { label: "RPR-2007", refs: [["Phys. Rev. C 73, 045207 (2006)", "https://arxiv.org/abs/nucl-th/0510056"],
      ["Phys. Rev. C 75, 045204 (2007)", "https://arxiv.org/abs/nucl-th/0612085"]] },
    "VR-2014": { label: "VR", refs: [["Phys. Rev. C 89, 025203 (2014)", "https://arxiv.org/abs/1310.7715"],
      ["Phys. Rev. C 89, 065202 (2014)", "https://arxiv.org/abs/1404.4156"]] },
  };
  const ASYMMETRY_REF = ["Phys. Rev. C 87, 055205 (2013)", "https://arxiv.org/abs/1303.2936"];

  const DIFFERENTIAL = new Set(["diffcs", "diff_l", "diff_t", "diff_t+l", "diff_tl_unpol", "diff_tt_unpol",
    "diff_tl_epol", "diff_tt_epol"]);
  const NEEDS_LEPTON = new Set(["diff_t+l", "diff_tl_epol", "diff_tt_epol", "induced_pol_y", "induced_pol_n",
    "transf_pol_x", "transf_pol_z", "transf_pol_l", "transf_pol_t"]);
  const NORMALIZED = new Set(["diff_tl_unpol", "diff_tl_epol"]);

  function label(observable, angDiff) {
    for (const reaction of ["photo", "electro"])
      for (const [, items] of OBSERVABLES[reaction])
        for (const [name, text] of items)
          if (name === observable) {
            if (text === "dσ") return angDiff === "t" ? "dσ/dt (μb/GeV²)" : "dσ/dΩ (μb/sr)";
            if (text.startsWith("dσ")) return text + (angDiff === "t" ? "/dt" : "/dΩ");
            return text === "σ" ? "σ (μb)" : text;
          }
    return observable;
  }

  // A variable spec from form values: {mode: "fixed"|"range", value, min, max, steps}
  function variableValue(spec, what) {
    const num = (x, part) => {
      if (x === "" || x === null || x === undefined || !Number.isFinite(Number(x)))
        throw new Error(`Invalid ${part} for ${what}.`);
      return Number(x);
    };
    if (spec.mode === "fixed") return num(spec.value, "value");
    const min = num(spec.min, "initial value"), max = num(spec.max, "final value");
    const steps = Number(spec.steps);
    if (!Number.isInteger(steps) || steps < 1) throw new Error(`Invalid number of steps for ${what}.`);
    if (max < min) throw new Error(`The final value of ${what} must not be smaller than the initial value.`);
    if (steps === 1) return min;
    return { min, max, steps };
  }

  // Build the JSON body for POST /calculate from the form state, or throw an Error with a readable message.
  function buildRequest(f) {
    if (!f.observables.length) throw new Error("Select at least one observable.");
    const req = {
      model: f.model, iso: Number(f.iso), reaction: f.reaction, pure_background: !!f.pureBackground,
      observables: f.observables, ang_diff: f.angDiff, elec_norm: Number(f.elecNorm),
      energy: { name: f.energy.name, value: variableValue(f.energy, "the energy variable") },
    };
    if (f.observables.some((o) => o !== "totcs"))
      req.angle = { name: f.angle.name, value: variableValue(f.angle, "the angular variable") };
    if (f.reaction === "electro") {
      req.qsquared = variableValue(f.q2, "the photon virtuality");
      if (f.observables.some((o) => NEEDS_LEPTON.has(o))) {
        const v = f.lepton.name === "epsilon" ? "epsilon" : "beam_energy";
        const val = variableValue({ mode: "fixed", value: f.lepton.value }, "the lepton variable");
        req[v] = val;
      }
    }
    return req;
  }

  // Number of grid points the request will produce
  function gridSize(req) {
    const n = (v) => (v && typeof v === "object" ? v.steps : 1);
    return n(req.energy.value) * (req.angle ? n(req.angle.value) : 1) * n(req.qsquared);
  }

  // Which columns are scanned (more than one distinct value), in order energy, angle, qsquared
  function scannedColumns(result, req) {
    const cols = [req.energy.name, ...(req.angle ? [req.angle.name] : []), "qsquared"];
    return cols.filter((c) => new Set(result.rows.map((r) => r[result.columns.indexOf(c)])).size > 1);
  }

  // Split the result into plot panels: one per observable, x = first scanned column, one series per
  // combination of the other scanned columns. Returns [{observable, series: [{name, x, y}]}] and the x column.
  function panels(result, req) {
    const scanned = scannedColumns(result, req);
    const xcol = scanned[0] || null;
    const others = scanned.slice(1);
    const ix = (c) => result.columns.indexOf(c);
    const out = req.observables.map((observable) => {
      const groups = new Map();
      for (const row of result.rows) {
        const key = others.map((c) => `${c}=${+row[ix(c)].toPrecision(6)}`).join(", ");
        if (!groups.has(key)) groups.set(key, { name: key, x: [], y: [] });
        const g = groups.get(key);
        g.x.push(xcol ? row[ix(xcol)] : 0);
        g.y.push(row[ix(observable)]);
      }
      return { observable, series: [...groups.values()] };
    });
    return { xcol, panels: out };
  }

  function toCSV(result) {
    const lines = [result.columns.join(",")];
    for (const row of result.rows) lines.push(row.map((x) => (x === null ? "" : String(x))).join(","));
    return lines.join("\n") + "\n";
  }

  // Message from an API error response (FastAPI 422 detail is a string or a list of {loc, msg})
  function errorMessage(status, body) {
    if (status === 429) return "Too many requests; please wait a minute.";
    if (status === 504) return "The calculation took too long. Try fewer points.";
    const d = body && body.detail;
    if (typeof d === "string") return d;
    if (Array.isArray(d)) return d.map((e) => `${(e.loc || []).slice(1).join(".")}: ${e.msg}`).join("; ");
    return `The server returned an error (${status}).`;
  }

  const api = { REACTIONS, OBSERVABLES, ENERGY, ANGLE, MODELS, ASYMMETRY_REF, DIFFERENTIAL, NEEDS_LEPTON, NORMALIZED,
    label, variableValue, buildRequest, gridSize, scannedColumns, panels, toCSV, errorMessage };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.StrangeCalc = api;
})(typeof window !== "undefined" ? window : globalThis);
