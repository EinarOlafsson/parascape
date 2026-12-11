"""ParaScape live compute service (Hugging Face Space `einarolafsson/parascape-compute`).

Clusters, map and nearest neighbours of a chosen part of the paper profile for the ParaScape web page, computed by
`parascape.live_compute` (the same package code as the desktop app; the modules are vendored next to this file by
`scripts/site/deploy_compute_space.py`, which records their commit in parascape/VENDORED).

Endpoints (all but /health need the header X-ParaScape-Key = Space secret PARASCAPE_KEY):
  GET  /health            status, inputs version, queue length (no data)
  GET  /options           views, studies, methods and the paper spec, for building a request
  POST /compute           JSON spec -> gzipped JSON {"cached", "key", "result"}; one compute at a time, others queue
  GET  /cached?key=...    a stored result by key (404 when not stored)

Secrets: PARASCAPE_KEY (request key), HF_TOKEN (fine-grained: read einarolafsson/parascape-live-inputs, write
einarolafsson/parascape-live-cache). Raw inputs never leave the service: responses carry partitions, map positions
and neighbour lists only.
"""
from __future__ import annotations

import asyncio
import gzip
import hmac
import json
import multiprocessing as mp
import os
import re
import threading
import time
import traceback

from fastapi import FastAPI, Header, HTTPException, Query, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, Response

from parascape import live_compute as LC

INPUTS_REPO = os.environ.get("PARASCAPE_INPUTS_REPO", "einarolafsson/parascape-live-inputs")
CACHE_REPO = os.environ.get("PARASCAPE_CACHE_REPO", "einarolafsson/parascape-live-cache")
ORIGIN = "https://einarolafsson.github.io"
TIMEOUT_S = 120
#: the exact re-cluster (live_compute.EXACT_CONSENSUS seeds, ~7 min on 2 threads) gets its own limit, and only ONE
#: exact request may be running or waiting at a time (a second gets 409 "busy"), so they cannot pile up
EXACT_TIMEOUT_S = 900
MAX_QUEUE = 8
EXACT = {"busy": False}
LOCAL = os.environ.get("PARASCAPE_LOCAL_DIR", "/tmp/parascape")
KEY_RE = re.compile(r"^[0-9a-f]{64}$")

STATE = {"status": "starting", "error": None, "inputs": None, "started": time.time(), "ready_s": None,
         "waiting": 0, "computed": 0, "hits": 0}
LOCK = asyncio.Lock()
INDEX_LOCK = threading.Lock()


class HubCache(LC.ResultCache):
    """results/<key>.json.gz and index.jsonl in the private cache dataset (survives restarts and sleep)."""

    def __init__(self, repo: str, token: str):
        from huggingface_hub import HfApi
        self.repo, self.token, self.api = repo, token, HfApi(token=token)

    def get(self, key):
        from huggingface_hub import hf_hub_download
        from huggingface_hub.utils import EntryNotFoundError
        try:
            p = hf_hub_download(self.repo, f"results/{key}.json.gz", repo_type="dataset", token=self.token,
                                cache_dir=os.path.join(LOCAL, "hub"))
        except EntryNotFoundError:
            return None
        except Exception as error:                          # the store is a cache: a failure is a miss
            print(f"cache read failed: {type(error).__name__}", flush=True)
            return None
        with open(p, "rb") as fh:
            return fh.read()

    def put(self, key, blob, record):
        threading.Thread(target=self._put, args=(key, blob, record), daemon=True).start()

    def _put(self, key, blob, record):
        from huggingface_hub import CommitOperationAdd, hf_hub_download
        with INDEX_LOCK:
            try:
                try:
                    p = hf_hub_download(self.repo, "index.jsonl", repo_type="dataset", token=self.token,
                                        cache_dir=os.path.join(LOCAL, "hub"), force_download=True)
                    index = open(p, "rb").read()
                except Exception:
                    index = b""
                index += (json.dumps(record, sort_keys=True) + "\n").encode()
                self.api.create_commit(self.repo, repo_type="dataset", commit_message=f"result {key[:12]}",
                                       operations=[CommitOperationAdd(f"results/{key}.json.gz", blob),
                                                   CommitOperationAdd("index.jsonl", index)])
            except Exception as error:
                print(f"cache write failed: {type(error).__name__}", flush=True)


def _load():
    try:
        local = os.environ.get("PARASCAPE_LOCAL_INPUTS")      # local test: inputs and cache on disk, no Hub
        if local:
            STATE["inputs"] = LC.load_inputs(local)
            STATE["cache"] = LC.LRUCache(64, backing=LC.DirCache(os.path.join(LOCAL, "cache")))
            STATE.update(status="ready", ready_s=round(time.time() - STATE["started"], 1))
            return
        token = os.environ.get("HF_TOKEN")
        if not token:
            STATE.update(status="no_token", error="the Space secret HF_TOKEN is not set")
            return
        from huggingface_hub import snapshot_download
        d = snapshot_download(INPUTS_REPO, repo_type="dataset", token=token, local_dir=os.path.join(LOCAL, "inputs"),
                              allow_patterns=list(LC.INPUT_FILES))
        STATE["inputs"] = LC.load_inputs(d)
        disk = LC.DirCache(os.path.join(LOCAL, "cache"))
        STATE["cache"] = LC.LRUCache(64, backing=_Chain(disk, HubCache(CACHE_REPO, token)))
        STATE.update(status="ready", ready_s=round(time.time() - STATE["started"], 1))
    except Exception as error:
        STATE.update(status="error", error=f"{type(error).__name__}: {error}")
        traceback.print_exc()


class _Chain(LC.ResultCache):
    """Local disk first, then the Hub; a Hub hit is kept on disk."""

    def __init__(self, first, second):
        self.first, self.second = first, second

    def get(self, key):
        blob = self.first.get(key)
        if blob is None:
            blob = self.second.get(key)
            if blob is not None:
                self.first.put(key, blob, {"key": key, "from": "hub"})
        return blob

    def put(self, key, blob, record):
        self.first.put(key, blob, record)
        self.second.put(key, blob, record)


app = FastAPI(title="ParaScape compute", docs_url=None, redoc_url=None, openapi_url=None)
app.add_middleware(CORSMiddleware, allow_origins=[ORIGIN], allow_methods=["GET", "POST"],
                   allow_headers=["Content-Type", "X-ParaScape-Key"], max_age=3600)


@app.on_event("startup")
def _startup():
    threading.Thread(target=_load, daemon=True).start()


def _auth(key):
    want = os.environ.get("PARASCAPE_KEY", "")
    if not want or not key or not hmac.compare_digest(key.encode(), want.encode()):
        raise HTTPException(401, "missing or wrong X-ParaScape-Key")


def _ready():
    if STATE["status"] != "ready":
        raise HTTPException(503, f"service not ready: {STATE['status']}" + (f" ({STATE['error']})" if STATE["error"]
                                                                            else ""))
    return STATE["inputs"], STATE["cache"]


def _reply(blob: bytes, cached: bool, key: str) -> Response:
    body = b'{"cached":' + (b"true" if cached else b"false") + b',"key":"' + key.encode() + b'","result":' + \
        gzip.decompress(blob) + b"}"
    return Response(gzip.compress(body, compresslevel=6, mtime=0), media_type="application/json",
                    headers={"Content-Encoding": "gzip", "X-ParaScape-Cached": "true" if cached else "false"})


def _worker(spec, conn):
    try:
        conn.send(("ok", LC.encode_result(LC.compute(spec, STATE["inputs"]))))
    except LC.SpecError as error:
        conn.send(("spec", str(error)))
    except Exception as error:
        conn.send(("error", f"{type(error).__name__}: {error}"))
    finally:
        conn.close()


def _run(spec):
    """compute in a forked process so a request over its time limit can be stopped."""
    limit = EXACT_TIMEOUT_S if spec.get("consensus") == LC.EXACT_CONSENSUS else TIMEOUT_S
    ctx = mp.get_context("fork")
    a, b = ctx.Pipe(duplex=False)
    p = ctx.Process(target=_worker, args=(spec, b), daemon=True)
    p.start()
    b.close()
    if not a.poll(limit):
        p.kill()
        p.join()
        return ("timeout", f"the computation took longer than {limit} s")
    try:
        out = a.recv()
    except EOFError:
        out = ("error", "the computation stopped (out of memory?)")
    p.join()
    return out


@app.get("/health")
def health():
    inp = STATE["inputs"]
    return {"status": STATE["status"], "error": STATE["error"], "ready_after_s": STATE["ready_s"],
            "inputs_version": inp.version[:12] if inp else None, "waiting": STATE["waiting"],
            "computed": STATE["computed"], "cache_hits": STATE["hits"], "timeout_s": TIMEOUT_S,
            "exact_timeout_s": EXACT_TIMEOUT_S, "exact_busy": EXACT["busy"],
            "map_methods": LC.available_map_methods()}


@app.get("/options")
def options(x_parascape_key: str | None = Header(None)):
    _auth(x_parascape_key)
    inp, _c = _ready()
    st = inp.studies()
    st["views"] = st["views"].apply(list)
    return {"genes": len(inp.genes), "inputs_version": inp.version,
            "views": [{k: v[k] for k in ("name", "mode", "weight") if k in v} |
                      {"columns": int((inp.columns["view"] == v["name"]).sum())} for v in inp.views],
            "studies": json.loads(st.to_json(orient="records")), "algorithms": list(LC.ALGORITHMS),
            "feature_steps": list(LC.FEATURE_STEPS), "map_methods": LC.available_map_methods(),
            "map_params": {m: {p: {"low": lo, "high": hi, "default": d} for p, (_t, lo, hi, d) in ps.items()}
                           for m, ps in LC.MAP_PARAMS.items()},
            "paper_spec": LC.PAPER_SPEC, "max_knn": LC.MAX_KNN}


@app.get("/cached")
def cached(key: str = Query(...), x_parascape_key: str | None = Header(None)):
    _auth(x_parascape_key)
    _inp, cache = _ready()
    if not KEY_RE.match(key):
        raise HTTPException(400, "key must be 64 lowercase hex characters")
    blob = cache.get(key)
    if blob is None:
        raise HTTPException(404, "not stored")
    STATE["hits"] += 1
    return _reply(blob, True, key)


@app.post("/compute")
async def compute(request: Request, x_parascape_key: str | None = Header(None)):
    _auth(x_parascape_key)
    inp, cache = _ready()
    raw = await request.body()
    if len(raw) > 100_000:
        raise HTTPException(413, "spec too large")
    try:
        spec = LC.validate(json.loads(raw), inp)
    except LC.SpecError as error:
        raise HTTPException(400, str(error))
    except ValueError:
        raise HTTPException(400, "the body must be a JSON object")
    key = LC.spec_key(spec, inp.version)
    blob = await asyncio.to_thread(cache.get, key)
    if blob is not None:
        STATE["hits"] += 1
        return _reply(blob, True, key)
    if STATE["waiting"] >= MAX_QUEUE:
        raise HTTPException(503, "too many requests waiting; try again shortly")
    exact = spec.get("consensus") == LC.EXACT_CONSENSUS
    if exact and EXACT["busy"]:
        raise HTTPException(409, "busy: an exact re-cluster (about 7 min) is already running; try again later or "
                                 "use the quick re-cluster")
    if exact:
        EXACT["busy"] = True
    STATE["waiting"] += 1
    try:
        async with LOCK:                                    # one computation at a time, the rest queue
            blob = await asyncio.to_thread(cache.get, key)    # computed while this request waited?
            if blob is not None:
                STATE["hits"] += 1
                return _reply(blob, True, key)
            kind, out = await asyncio.to_thread(_run, spec)
    finally:
        STATE["waiting"] -= 1
        if exact:
            EXACT["busy"] = False
    if kind == "spec":
        raise HTTPException(400, out)
    if kind == "timeout":
        raise HTTPException(504, out)
    if kind != "ok":
        raise HTTPException(500, out)
    STATE["computed"] += 1
    cache.put(key, out, LC.index_record(LC.decode_result(out)))
    return _reply(out, False, key)


@app.exception_handler(HTTPException)
async def _http_error(_request, exc):
    return JSONResponse({"error": exc.detail}, status_code=exc.status_code)
