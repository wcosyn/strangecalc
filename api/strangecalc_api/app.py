# SPDX-License-Identifier: GPL-2.0-or-later
"""FastAPI application: GET /models, POST /calculate (JSON or CSV)."""
from __future__ import annotations

import csv
import io
import os
import time
from collections import defaultdict, deque
from concurrent.futures import ProcessPoolExecutor, TimeoutError as FutureTimeout
from concurrent.futures.process import BrokenProcessPool
from typing import Deque, Dict

from fastapi import FastAPI, HTTPException, Query, Request
from fastapi.exceptions import RequestValidationError
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, PlainTextResponse
from pydantic import ValidationError

import strangecalc as sc
from strangecalc.model import OBSERVABLES

from . import compute
from .schema import MAX_OBSERVABLES, MAX_POINTS, CalcRequest

TIMEOUT = float(os.environ.get("STRANGECALC_TIMEOUT", "30"))          # seconds per request
WORKERS = int(os.environ.get("STRANGECALC_WORKERS", "2"))
RATE = int(os.environ.get("STRANGECALC_RATE", "30"))                   # requests per client per minute
ORIGINS = [o for o in os.environ.get("STRANGECALC_ORIGINS", "*").split(",") if o]

app = FastAPI(title="strangecalc", version=sc.__version__ if hasattr(sc, "__version__") else "10.3.0",
              description="RPR and VR kaon/pion photo- and electroproduction calculator")
app.add_middleware(CORSMiddleware, allow_origins=ORIGINS, allow_methods=["GET", "POST"], allow_headers=["*"])


@app.exception_handler(RequestValidationError)
def _invalid(request: Request, exc: RequestValidationError):
    """422 without echoing the offending input (which may be inf/nan and not serialisable, or just long)."""
    errors = [{"loc": list(e["loc"]), "msg": e["msg"]} for e in exc.errors()]
    return JSONResponse({"detail": errors}, status_code=422)


_pool: ProcessPoolExecutor | None = None
_hits: Dict[str, Deque[float]] = defaultdict(deque)


def _get_pool() -> ProcessPoolExecutor:
    global _pool
    if _pool is None:
        _pool = ProcessPoolExecutor(max_workers=WORKERS)
    return _pool


def _reset_pool() -> None:
    """Kill the workers (a hung calculation cannot be interrupted any other way) and start afresh."""
    global _pool
    if _pool is not None:
        for p in list(getattr(_pool, "_processes", {}).values()):
            p.kill()
        _pool.shutdown(wait=False, cancel_futures=True)
        _pool = None


def _rate_limit(request: Request) -> None:
    client = request.client.host if request.client else "?"
    fwd = request.headers.get("x-forwarded-for")
    if fwd and os.environ.get("STRANGECALC_TRUST_PROXY"):
        client = fwd.split(",")[0].strip()
    now = time.monotonic()
    q = _hits[client]
    while q and now - q[0] > 60:
        q.popleft()
    if len(q) >= RATE:
        raise HTTPException(429, f"rate limit: {RATE} requests per minute")
    q.append(now)
    if len(_hits) > 10000:                       # forget idle clients
        for k in [k for k, v in _hits.items() if not v or now - v[-1] > 60]:
            _hits.pop(k, None)


@app.get("/models")
def models():
    """The models, their isospin channels and the observables of each reaction."""
    return {"models": sc.model.available_models(), "observables": {k: list(v) for k, v in OBSERVABLES.items()},
            "limits": {"max_points": MAX_POINTS, "max_observables": MAX_OBSERVABLES, "timeout_s": TIMEOUT}}


@app.get("/health")
def health():
    return {"status": "ok"}


@app.post("/calculate")
def calculate(req: CalcRequest, request: Request, format: str = Query("json", pattern="^(json|csv)$")):
    _rate_limit(request)
    try:
        compute.validate(req)
    except ValueError as e:
        raise HTTPException(422, str(e))
    future = _get_pool().submit(compute.run, req.model_dump_json())
    try:
        result = future.result(timeout=TIMEOUT)
    except FutureTimeout:
        _reset_pool()
        raise HTTPException(504, f"calculation exceeded {TIMEOUT:g} s")
    except BrokenProcessPool:
        _reset_pool()
        raise HTTPException(400, "the calculation was rejected by the library for these inputs")
    except (ValueError, ValidationError) as e:
        raise HTTPException(422, str(e))
    if format == "csv":
        buf = io.StringIO()
        w = csv.writer(buf)
        w.writerow(result["columns"])
        w.writerows(["" if x is None else repr(x) for x in row] for row in result["rows"])
        return PlainTextResponse(buf.getvalue(), media_type="text/csv",
                                 headers={"Content-Disposition": "attachment; filename=strangecalc.csv"})
    return result
