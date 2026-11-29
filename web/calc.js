// SPDX-License-Identifier: GPL-2.0-or-later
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
      ["Non-interference cross sections", [["diff_l", "dσ<sub>L</sub>"], ["diff_t", "dσ<sub>T</sub>"], ["diff_t+l", "dσ<sub>U</sub>"]]],
      ["Interference cross sections", [["diff_tl_unpol", "dσ<sub>LT</sub>"], ["diff_tt_unpol", "dσ<sub>TT</sub>"],
        ["diff_tl_epol", "dσ<sub>LT′</sub>"], ["diff_tt_epol", "dσ<sub>TT′</sub>"]]],
      ["Induced recoil polarization", [["induced_pol_y", "P⁰<sub>y″</sub>"], ["induced_pol_n", "P⁰<sub>n</sub>"]]],
      ["Transferred recoil polarization", [["transf_pol_x", "P′<sub>x″</sub>"], ["transf_pol_z", "P′<sub>z″</sub>"],
        ["transf_pol_l", "P′<sub>l</sub>"], ["transf_pol_t", "P′<sub>t</sub>"]]],
    ],
  };

  const ENERGY = { w: ["W", "GeV"], wlab: ["E<sub>γ,lab</sub>", "GeV"], wcm: ["E<sub>γ,cm</sub>", "GeV"], s: ["s", "GeV²"] };
  const ANGLE = { costhkcm: ["cos θ<sub>cm</sub>", ""], t: ["t (negative)", "GeV²"], u: ["u", "GeV²"] };

  // Every kinematic variable of a request, with its unit. In electroproduction the photon is virtual, so the "photon energies"
  // are those of the virtual photon: E_lab = nu = (W^2 - M^2 + Q^2)/2M in the target rest frame and E_cm = (W^2 - M^2 - Q^2)/2W in the
  // hadronic cm frame (checked against the library: they reproduce the W-based result exactly).
  const VARIABLES = {
    w: ["W", "GeV"], s: ["s", "GeV²"], wlab: ["E<sub>γ,lab</sub>", "GeV"], wcm: ["E<sub>γ,cm</sub>", "GeV"],
    costhkcm: ["cos θ<sub>cm</sub>", ""], t: ["t", "GeV²"], u: ["u", "GeV²"],
    qsquared: ["Q²", "GeV²"], epsilon: ["ε", ""], beam_energy: ["E<sub>e,lab</sub>", "GeV"],
  };
  const VIRTUAL = { wlab: "E<sub>γ*,lab</sub>", wcm: "E<sub>γ*,cm</sub>" };

  // [html name, unit] of a variable for the given reaction
  function variableLabel(name, reaction) {
    const v = VARIABLES[name] || [name, ""];
    return [reaction === "electro" && VIRTUAL[name] ? VIRTUAL[name] : v[0], v[1]];
  }
  // The alternatives for the energy variable of a reaction (the radio buttons)
  function energyChoices(reaction) {
    return Object.fromEntries(["w", "wlab", "wcm", "s"].map((k) => [k, variableLabel(k, reaction)]));
  }
  const htmlToText = (h) => h.replace(/<sub>([^<]*)<\/sub>/g, "_$1").replace(/<[^>]+>/g, "").replace(/&nbsp;/g, " ");

  // Help text of the energy block: what the four alternatives are, as invariants. Checked against the library for every channel
  // (relative deviation 1e-15 with M the mass of the target nucleon, proton 938.272 MeV or neutron 939.565 MeV).
  function energyHelp(reaction) {
    const target = "M is the mass of the target nucleon (proton 938.272 MeV, neutron 939.565 MeV)";
    if (reaction === "electro")
      return "Energy of the <b>virtual</b> photon (four-momentum q, Q² = −q²). W is the invariant mass of the hadronic final state, s = W². " +
        "In the target rest frame E<sub>γ*,lab</sub> = ν = P·q/M = (s − M² + Q²)/(2M), with P the target four-momentum; " +
        "in the centre-of-mass frame E<sub>γ*,cm</sub> = (s − M² − Q²)/(2√s). " + target + ". " +
        "These four are different ways to give the same quantity: pick one.";
    return "Energy of the photon. W is the invariant mass, s = W². In the target rest frame E<sub>γ,lab</sub> = (s − M²)/(2M); " +
      "in the centre-of-mass frame E<sub>γ,cm</sub> = (s − M²)/(2√s). " + target + ". " +
      "These four are different ways to give the same quantity: pick one.";
  }

  // Unit of an observable: "μb", "μb/sr", "μb/GeV²", or "" for the dimensionless asymmetries, polarizations and amplitudes
  function unit(observable, angDiff) {
    if (observable === "totcs") return "μb";
    return DIFFERENTIAL.has(observable) ? (angDiff === "t" ? "μb/GeV²" : "μb/sr") : "";
  }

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
  // The observables that depend on epsilon: dsigma_U = sigma_T + eps sigma_L and the six recoil polarizations (their weights contain
  // eps). sigma_L, sigma_T, sigma_LT, sigma_TT, sigma_LT' and sigma_TT' do not (python/tests/test_model.py checks both lists).
  const NEEDS_LEPTON = new Set(["diff_t+l", "induced_pol_y", "induced_pol_n", "transf_pol_x", "transf_pol_z", "transf_pol_l", "transf_pol_t"]);
  const NORMALIZED = new Set(["diff_tl_unpol", "diff_tl_epol"]);

  function label(observable, angDiff) {
    for (const reaction of ["photo", "electro"])
      for (const [, items] of OBSERVABLES[reaction])
        for (const [name, text] of items)
          if (name === observable) {
            if (text === "dσ") return angDiff === "t" ? "dσ/dt (μb/GeV²)" : "dσ/dΩ (μb/sr)";
            if (text.startsWith("dσ")) return `${text}${angDiff === "t" ? "/dt" : "/dΩ"} (${unit(observable, angDiff)})`;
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
  function panels(result, req, titler) {
    const scanned = scannedColumns(result, req);
    const xcol = scanned[0] || null;
    const others = scanned.slice(1);
    const ix = (c) => result.columns.indexOf(c);
    const out = req.observables.map((observable) => {
      const groups = new Map();
      for (const row of result.rows) {
        const key = others.map((c) => `${titler ? titler(c) : c} = ${+row[ix(c)].toPrecision(6)}`).join(", ");
        if (!groups.has(key)) groups.set(key, { name: key, x: [], y: [] });
        const g = groups.get(key);
        g.x.push(xcol ? row[ix(xcol)] : 0);
        g.y.push(row[ix(observable)]);
      }
      return { observable, series: [...groups.values()] };
    });
    return { xcol, panels: out };
  }

  // What the table and the CSV show: the same result without the constant Q^2 = 0 column of photoproduction (a real photon)
  function displayResult(result, req) {
    if ((req.reaction || "photo") !== "photo") return result;
    const keep = result.columns.map((c, i) => (c === "qsquared" ? -1 : i)).filter((i) => i >= 0);
    return { columns: keep.map((i) => result.columns[i]), rows: result.rows.map((r) => keep.map((i) => r[i])) };
  }

  // Titles (with units) of the result columns: [{html, text}]. Variables come first, then the observables.
  function columnTitles(result, req) {
    const reaction = req.reaction || "photo", variables = new Set(Object.keys(VARIABLES));
    return result.columns.map((c) => {
      let html;
      if (variables.has(c)) { const [n, u] = variableLabel(c, reaction); html = u ? `${n} (${u})` : n; }
      else html = label(c, req.ang_diff || "Omega");
      return { html, text: htmlToText(html) };
    });
  }

  // How many points are outside the physical region (the library returns null there): rows where every observable is null,
  // and rows where only some are
  function unphysical(result, req) {
    const idx = req.observables.map((o) => result.columns.indexOf(o));
    let none = 0, some = 0;
    for (const row of result.rows) {
      const n = idx.filter((i) => row[i] === null).length;
      if (n === idx.length) none++; else if (n > 0) some++;
    }
    return { total: result.rows.length, allMissing: none, someMissing: some };
  }

  // A one-sentence description of what a form state will calculate: what is on the x axis, what is fixed, how many points.
  // `f` is the form state of app.js (strings from the inputs). Returns {html, total, scanned: [names]}.
  function describePlan(f) {
    const rx = f.reaction;
    const lepton = f.reaction === "electro" && f.observables.some((o) => NEEDS_LEPTON.has(o));
    const vars = [f.energy, ...(f.observables.some((o) => o !== "totcs") ? [f.angle] : []),
      ...(rx === "electro" ? [f.q2] : []), ...(lepton ? [{ ...f.lepton, mode: "fixed" }] : [])];
    const alias = (v) => (v.name === "q2" ? "qsquared" : v.name);
    const title = (v) => variableLabel(alias(v), rx)[0];
    const num = (x) => (x === "" || x === undefined || !Number.isFinite(Number(x)) ? "?" : String(+Number(x).toPrecision(6)));
    const unitOf = (v) => { const u = variableLabel(alias(v), rx)[1]; return u ? " " + u : ""; };
    const scanned = vars.filter((v) => v.mode === "range" && Number(v.steps) > 1);
    const fixed = vars.filter((v) => !scanned.includes(v));
    let total = 1; for (const v of scanned) total *= Math.max(1, Math.floor(Number(v.steps)) || 1);
    const what = f.observables.map((o) => label(o, f.angDiff)).join(", ");
    const fix = fixed.length ? ` Fixed: ${fixed.map((v) => `${title(v)} = ${num(v.value ?? v.min)}${unitOf(v)}`).join(", ")}.` : "";
    let html;
    if (!scanned.length) html = `A single point: ${what}.${fix}`;
    else {
      const [x, ...rest] = scanned;
      html = `${what} against ${title(x)} from ${num(x.min)} to ${num(x.max)}${unitOf(x)} (${total === Number(x.steps) ? x.steps + " points" : "grid of " + total + " points"}).`;
      if (rest.length) html += ` One curve for each value of ${rest.map((v) => `${title(v)} (${v.steps} values)`).join(" and ")}.`;
      html += fix;
    }
    return { html, total, scanned: scanned.map(alias) };
  }

  function toCSV(result, titles) {
    const lines = [(titles || result.columns).map((t) => (/[",\n]/.test(t) ? `"${t.replace(/"/g, '""')}"` : t)).join(",")];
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
    VARIABLES, displayResult, variableLabel, energyChoices, energyHelp, htmlToText, unit, columnTitles, unphysical, describePlan,
    label, variableValue, buildRequest, gridSize, scannedColumns, panels, toCSV, errorMessage };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.StrangeCalc = api;
})(typeof window !== "undefined" ? window : globalThis);
