// Runs web/compute.js with the real WebAssembly module under Node and compares with the API's results.
// usage: node compute-node.mjs <strangecalc.js> <requests.json> <expected.json> <models.json> <invalid-requests.json>
import { readFileSync } from "node:fs";
import { createRequire } from "node:module";
import { dirname, join } from "node:path";

const [, , modulePath, requestsPath, expectedPath, cataloguePath, invalidPath] = process.argv;
const require = createRequire(import.meta.url);
const factory = require(modulePath);
const compute = require(join(dirname(new URL(import.meta.url).pathname), "..", "compute.js"));
const read = (p) => JSON.parse(readFileSync(p, "utf8"));
const [requests, expected, catalogue, invalid] = [requestsPath, expectedPath, cataloguePath, invalidPath].map(read);
// WebAssembly uses musl's libm, native glibc's: last-digit differences in sin, exp, ... show up as about 1e-12 in observables with
// cancellations (polarizations). 1e-9 is still far tighter than the 1e-3 physics tolerance of the reference cases.
const RTOL = 1e-9;

async function makeEngine() {
  const stderr = [];
  const m = await factory({ locateFile: (f) => join(dirname(modulePath), f), print: () => {}, printErr: (s) => stderr.push(s),
    preRun: [(mod) => { mod.ENV.STRANGECALC_DATA = "/share"; }] });
  const fn = { open: m.cwrap("sc_model_new", "number", ["string", "number"]),
    calc: m.cwrap("sc_calculate", "number", ["number", "string", "number", "number", "number", "number", "string", "number",
      "number", "number", "number", "number", "number"]), free: m.cwrap("sc_model_free", null, ["number"]) };
  const put = (a) => { const p = m._malloc(a.length * 8); m.HEAPF64.set(a, p / 8); return p; };
  return { open: (s, i) => fn.open(s, i),
    calculate(h, f, v1, v2, v3, obs, el, ds, nm, be, ep) {
      const n = v1.length, p = [v1, v2, v3, be, ep].map(put), out = m._malloc(n * 8);
      const rc = fn.calc(h, f, n, p[0], p[1], p[2], obs, el ? 1 : 0, ds ? 1 : 0, nm, p[3], p[4], out);
      const res = Float64Array.from(m.HEAPF64.subarray(out / 8, out / 8 + n));
      p.forEach((x) => m._free(x)); m._free(out);
      if (rc) throw new Error("calculation failed");
      return res;
    }, close: (h) => fn.free(h) };
}

let failed = 0;
for (let k = 0; k < requests.length; k++) {
  const progress = [];
  const got = await compute.run(requests[k], catalogue, await makeEngine(), (f) => progress.push(f));
  const want = expected[k];
  let bad = "";
  if (JSON.stringify(got.columns) !== JSON.stringify(want.columns)) bad = `columns ${got.columns} != ${want.columns}`;
  else if (got.rows.length !== want.rows.length) bad = `${got.rows.length} rows, expected ${want.rows.length}`;
  else outer: for (let i = 0; i < want.rows.length; i++) for (let j = 0; j < want.columns.length; j++) {
    const g = got.rows[i][j], w = want.rows[i][j];
    if ((g === null) !== (w === null) || (g !== null && !(Math.abs(g - w) <= RTOL * Math.max(Math.abs(g), Math.abs(w)) + 1e-300))) {
      bad = `row ${i} ${want.columns[j]}: ${g} != ${w}`; break outer;
    }
  }
  if (!progress.length || Math.abs(progress[progress.length - 1] - 1) > 1e-12) bad ||= "progress did not end at 1";
  console.log(`${bad ? "FAIL" : "PASS"} request ${k} (${want.rows.length} rows x ${want.columns.length})${bad ? ": " + bad : ""}`);
  if (bad) failed++;
}
for (let k = 0; k < invalid.length; k++) {
  let msg = null;
  try { compute.validate(invalid[k], catalogue); } catch (e) { msg = e.message; }
  console.log(`${msg ? "PASS" : "FAIL"} invalid request ${k} rejected${msg ? ": " + msg.slice(0, 70) : ""}`);
  if (!msg) failed++;
}
process.exit(failed ? 1 : 0);
