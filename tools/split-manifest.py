#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Classify every tracked file for the repository split (ROADMAP "Repository layout", steps 3-5).

  public   -> the minimal public repository `strangecalc`
  full     -> only `strangecalc-full` (added on top of the public content)
  private  -> stays in this private repository (history/provenance), goes to neither

Fails (exit 1) when a tracked file matches no rule, so that new files must be classified on purpose.
  tools/split-manifest.py              check, print a summary
  tools/split-manifest.py --list public   print the paths of one class (input for `git filter-repo --paths-from-file`)
"""
import subprocess, sys

# first match wins; a rule is a path prefix (directories end with "/") or an exact file name
RULES = [
    ("private", [".vscode/", "initial_plan.txt", "legacy/"]),
    ("full", ["fitting/"]),
    ("public", [
        "strangecalc-wrapper/", "core/", "python/", "api/", "web/", "wasm/", "website/strangecalc-site/", "reference/",
        "tools/", "notebooks/", ".github/", "CMakeLists.txt", "pyproject.toml", "Dockerfile", "Dockerfile.api",
        ".dockerignore", ".gitignore", "README.md", "ROADMAP.md", "CLAUDE.md", "CITATION.cff", "DATA_SOURCES.md", "LICENSE"]),
]

def classify(path):
    for cls, prefixes in RULES:
        for p in prefixes:
            if path == p or (p.endswith("/") and path.startswith(p)):
                return cls
    return None

files = subprocess.run(["git", "ls-files"], capture_output=True, text=True, check=True).stdout.splitlines()
by = {"public": [], "full": [], "private": [], None: []}
for f in files:
    by[classify(f)].append(f)

if len(sys.argv) == 3 and sys.argv[1] == "--list":
    print("\n".join(by[sys.argv[2]]))
    sys.exit(0)
for cls in ("public", "full", "private"):
    print(f"{cls:8} {len(by[cls]):5} files")
if by[None]:
    print("UNCLASSIFIED:", *by[None], sep="\n  ")
    sys.exit(1)
