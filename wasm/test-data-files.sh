#!/bin/bash
# SPDX-License-Identifier: GPL-2.0-or-later
# Guard: wasm/data-files.txt must list exactly what the library opens. Regenerates the list and fails if it changed.
set -e
cd "$(dirname "$0")/.."
cp wasm/data-files.txt /tmp/data-files.before
python3 wasm/list-data-files.py >/dev/null
diff /tmp/data-files.before wasm/data-files.txt && echo "wasm/data-files.txt is up to date"
