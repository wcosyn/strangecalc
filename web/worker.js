// Web worker: runs one calculation request with the WebAssembly module and posts the result.
// One worker (and so one module instance) per request: the library calls exit() on some errors, which ends the instance.
// Messages in: {req, catalogue}.  Messages out: {progress: 0..1} | {result: {columns, rows}} | {error: string}.
importScripts("wasm/strangecalc.js", "compute.js");

function friendlyError(e, stderr) {
  // The library prints its reason on stderr and then calls exit(1), either "ERROR: <reason>" or e.g.
  // "Error in calculate_electro_observable(): Observable of type 'totcs' not implemented!". Show that, not the exit text.
  const lines = stderr.map((l) => l.trim()).filter((l) => l && !/^(INFO|WARNING) in /.test(l) && !/^(=+>|#+)/.test(l));
  const tagged = lines.filter((l) => /ERROR:/.test(l));
  if (tagged.length) return tagged[tagged.length - 1].replace(/^.*ERROR:\s*/, "").trim();
  if (lines.length) return lines.slice(-2).join(" ");
  return (e && e.message) || String(e);
}

onmessage = async (event) => {
  const { req, catalogue } = event.data;
  const stderr = [];
  try {
    const m = await createStrangeCalc({
      locateFile: (f) => "wasm/" + f,
      print: () => {}, printErr: (s) => stderr.push(s),
      preRun: [(mod) => { mod.ENV.STRANGECALC_DATA = "/share"; }],
    });
    const fns = {
      open: m.cwrap("sc_model_new", "number", ["string", "number"]),
      calc: m.cwrap("sc_calculate", "number", ["number", "string", "number", "number", "number", "number", "string",
        "number", "number", "number", "number", "number", "number"]),
      free: m.cwrap("sc_model_free", null, ["number"]),
    };
    const put = (a) => { const p = m._malloc(a.length * 8); m.HEAPF64.set(a, p / 8); return p; };
    const engine = {
      open(spec, iso) {
        const h = fns.open(spec, iso);
        if (!h) throw new Error("the model could not be loaded");
        return h;
      },
      calculate(h, format, v1, v2, v3, obs, electro, dsdomega, norm, beam, eps) {
        const n = v1.length, ptrs = [v1, v2, v3, beam, eps].map(put), out = m._malloc(n * 8);
        try {
          const rc = fns.calc(h, format, n, ptrs[0], ptrs[1], ptrs[2], obs, electro ? 1 : 0, dsdomega ? 1 : 0, norm,
            ptrs[3], ptrs[4], out);
          if (rc !== 0) throw new Error("the calculation failed");
          return Float64Array.from(m.HEAPF64.subarray(out / 8, out / 8 + n));
        } finally { ptrs.forEach((p) => m._free(p)); m._free(out); }
      },
      close(h) { fns.free(h); },
    };
    const result = await StrangeCalcCompute.run(req, catalogue, engine, (f) => postMessage({ progress: f }));
    postMessage({ result });
  } catch (e) {
    postMessage({ error: friendlyError(e, stderr) });
  }
};
