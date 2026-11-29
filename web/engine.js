// SPDX-License-Identifier: GPL-2.0-or-later
// Calculation engines of the page: both return a promise of {columns, rows} for a request (the JSON of POST /calculate).
//   StrangeCalcEngine.wasm  runs in the browser, in a web worker (one per request, so a library exit() or a hang is harmless)
//   StrangeCalcEngine.api   calls the compute API
(function (root) {
  "use strict";
  const SC = root.StrangeCalc;

  const TIMEOUT_MS = 120000;
  let catalogueCache = null;

  async function catalogue(base) {
    if (!catalogueCache) {
      const r = await fetch(`${base}models.json`);
      if (!r.ok) throw new Error("models.json is missing");
      catalogueCache = await r.json();
    }
    return catalogueCache;
  }

  function wasmSupported() { return typeof Worker !== "undefined" && typeof WebAssembly !== "undefined"; }

  // Is the WebAssembly module published next to the page?
  async function wasmAvailable(base) {
    if (!wasmSupported()) return false;
    try { return (await fetch(`${base}wasm/strangecalc.wasm`, { method: "HEAD" })).ok; } catch (e) { return false; }
  }

  // Returns {promise, cancel}.
  function wasm(req, { base = "", onProgress } = {}) {
    let worker, timer, settle;
    const promise = new Promise(async (resolve, reject) => {
      settle = { resolve, reject };
      try {
        const cat = await catalogue(base);
        worker = new Worker(`${base}worker.js`);
        timer = setTimeout(() => { worker.terminate(); reject(new Error("The calculation took too long. Try fewer points.")); }, TIMEOUT_MS);
        worker.onmessage = (e) => {
          if (e.data.progress !== undefined) { if (onProgress) onProgress(e.data.progress); return; }
          clearTimeout(timer); worker.terminate();
          if (e.data.error) reject(new Error(e.data.error)); else resolve(e.data.result);
        };
        worker.onerror = (e) => { clearTimeout(timer); worker.terminate(); reject(new Error(e.message || "The calculation failed.")); };
        worker.postMessage({ req, catalogue: cat });
      } catch (e) { reject(e); }
    });
    const cancel = () => { clearTimeout(timer); if (worker) worker.terminate(); if (settle) settle.reject(new Error("Cancelled.")); };
    return { promise, cancel };
  }

  function api(req, { apiUrl = "" } = {}) {
    const controller = new AbortController();
    const promise = (async () => {
      const resp = await fetch(`${apiUrl}/calculate`, { method: "POST", headers: { "content-type": "application/json" },
        body: JSON.stringify(req), signal: controller.signal });
      const body = await resp.json().catch(() => null);
      if (!resp.ok) throw new Error(SC.errorMessage(resp.status, body));
      return body;
    })();
    return { promise, cancel: () => controller.abort() };
  }

  root.StrangeCalcEngine = { wasm, api, wasmAvailable, catalogue };
})(typeof window !== "undefined" ? window : globalThis);
