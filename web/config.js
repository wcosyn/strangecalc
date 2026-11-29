// SPDX-License-Identifier: GPL-2.0-or-later
// Where the compute API lives. The Pages workflow overwrites this file from the repository variable
// STRANGECALC_API_URL; for local use run the API (docker run -p 8000:8000 strangecalc-api) or add ?api=URL to the page.
window.STRANGECALC_API = "http://localhost:8000";
// "auto" (default): calculate in the browser when wasm/strangecalc.wasm is published next to the page, else call the API.
// Set to "wasm" or "api" to force one (or add ?engine=wasm|api to the page address).
window.STRANGECALC_ENGINE = "auto";
