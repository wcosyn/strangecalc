// Runs the WebAssembly module under Node on the vectors of make-vectors.py and compares with the native results.
// usage: node node-test.mjs <strangecalc.js> <vectors.json>
import { readFileSync } from "node:fs";
import { createRequire } from "node:module";
import { dirname, join } from "node:path";

const [, , modulePath, vectorsPath] = process.argv;
const require = createRequire(import.meta.url);
const factory = require(modulePath);
const cases = JSON.parse(readFileSync(vectorsPath, "utf8"));
const ISO_DIR = { 1: "1+4", 2: "2+6", 3: "3+5", 8: "8+10", 10: "8+10" };
const RTOL = 1e-12;   // same compiler flags family; WebAssembly has no fused multiply-add, native x86-64 has none either by default

async function instance() {
  const out = [], err = [];
  const m = await factory({ locateFile: (f) => join(dirname(modulePath), f), print: (s) => out.push(s), printErr: (s) => err.push(s),
    preRun: [(mod) => { mod.ENV.STRANGECALC_DATA = "/share"; }] });
  m.sc = { model_new: m.cwrap("sc_model_new", "number", ["string", "number"]),
    calculate: m.cwrap("sc_calculate", "number", ["number", "string", "number", "number", "number", "number", "string",
      "number", "number", "number", "number", "number", "number"]),
    free: m.cwrap("sc_model_free", null, ["number"]) };
  m.stdout = out; m.stderr = err;
  return m;
}
const put = (m, arr) => {
  const p = m._malloc(arr.length * 8);
  m.HEAPF64.set(Float64Array.from(arr, (x) => (x === null ? NaN : x)), p / 8);
  return p;
};

let failed = 0, values = 0;
const t0 = Date.now();
for (const c of cases) {
  const m = await instance();
  const sub = c.model === "VR-2014" && c.iso === 1 ? "1" : ISO_DIR[c.iso];
  const model = m.sc.model_new(`/share/models/${c.model}/iso${sub}/init/fit_specification`, c.iso);
  const n = c.v1.length;
  const ptrs = [c.v1, c.v2, c.v3, c.beam_energy, c.epsilon].map((a) => put(m, a));
  const outp = m._malloc(n * 8);
  const rc = m.sc.calculate(model, c.format, n, ptrs[0], ptrs[1], ptrs[2], c.observable, c.electro ? 1 : 0,
    c.dsdomega ? 1 : 0, c.elec_norm, ptrs[3], ptrs[4], outp);
  const got = Array.from(m.HEAPF64.subarray(outp / 8, outp / 8 + n));
  let bad = rc !== 0 ? `rc=${rc}` : "";
  c.expected.forEach((e, i) => {
    values++;
    const g = got[i];
    if (e === null) { if (!Number.isNaN(g)) bad ||= `point ${i}: expected NaN, got ${g}`; return; }
    if (!(Math.abs(g - e) <= RTOL * Math.max(Math.abs(g), Math.abs(e)) + 1e-300)) bad ||= `point ${i}: ${g} != ${e}`;
  });
  if (bad) { failed++; console.log(`FAIL ${c.model} iso${c.iso} ${c.electro ? "electro" : "photo"} ${c.observable}: ${bad}`); }
  m.sc.free(model);
}
console.log(`${cases.length - failed}/${cases.length} cases pass (${values} values, ${((Date.now() - t0) / 1000).toFixed(1)} s)`);

// A library exit() (bad model path) must surface as an ExitStatus and leave other instances usable.
{
  const m = await instance();
  let status = null;
  try { m.sc.model_new("/share/models/nope/iso1+4/init/fit_specification", 1); }
  catch (e) { status = e && e.name === "ExitStatus" ? e.status : `other: ${e}`; }
  const ok = status === 1 && m.stderr.some((l) => l.includes("Could not open file"));
  console.log(`${ok ? "PASS" : "FAIL"} exit() is contained (status ${status})`);
  if (!ok) failed++;
  const m2 = await instance();
  const good = m2.sc.model_new("/share/models/rpr-2011/iso1+4/init/fit_specification", 1);
  console.log(`${good ? "PASS" : "FAIL"} a fresh instance works after the failure`);
  if (!good) failed++;
}
// An error the library prints on stdout before exit(1) must be readable by the caller: stdout is captured while a model loads and
// replayed on stderr at exit (stdout_capture.h); the page's worker reads both streams (web/compute.js libraryError).
{
  const m = await instance();
  const ff = "/share/models/rpr-2011/iso1+4/init/numinput/formfactors.proton";
  m.FS.writeFile(ff, new TextDecoder().decode(m.FS.readFile(ff)).split("\n").slice(0, 3).join("\n") + "\nX\n");
  let status = null;
  try { m.sc.model_new("/share/models/rpr-2011/iso1+4/init/fit_specification", 1); }
  catch (e) { status = e && e.name === "ExitStatus" ? e.status : `other: ${e}`; }
  const ok = status === 1 && m.stderr.some((l) => l.includes("No info about EM form factor"));
  console.log(`${ok ? "PASS" : "FAIL"} a stdout-only library error is replayed on stderr for the caller (status ${status})`);
  if (!ok) failed++;
}
process.exit(failed ? 1 : 0);
