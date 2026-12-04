"""The browser inference (parascape/web/site_inference.js) must equal parascape/site_inference.py.

Runs both on synthetic clusterings and labels (multi-valued, thin clusters, positive-only) and compares
calls exactly and confidences to 1e-9. Skipped when no `node` is found.
"""
import json
import os
import shutil
import subprocess

import numpy as np
import pytest

from parascape import site_inference as SI

JS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "parascape", "web", "site_inference.js")
NODE = shutil.which("node") or next((p for p in (os.path.expanduser("~/anaconda3/envs/spacr-cloudflare/bin/node"),)
                                     if os.path.exists(p)), None)


def _cases():
    rng = np.random.default_rng(7)
    out = []
    for seed, nv, frac in ((1, 4, .5), (2, 9, .3), (3, 2, .8), (4, 1, .05), (5, 6, .1)):
        r = np.random.default_rng(seed)
        n = 1500
        cl = r.integers(-1, 40, n)
        base = r.integers(0, nv, 40)
        known = np.where(r.random(n) < 0.75, base[np.clip(cl, 0, 39)], r.integers(0, nv, n))
        known = np.where(r.random(n) < frac, known, -1)
        if nv == 1:
            known = np.where((cl < 4) & (r.random(n) < .5) | (r.random(n) < .01), 0, -1)
        out.append((cl.astype(int), known.astype(int), nv))
    return out


@pytest.mark.skipif(NODE is None, reason="node not available")
def test_js_equals_python(tmp_path):
    cases = []
    for cl, known, nv in _cases():   # pass JS the known values in Python's value order, as labels.json does
        vals = np.array([None if k < 0 else f"v{k}" for k in known], dtype=object)
        order = SI.infer_label(np.full(len(cl), -1), vals)["values"]
        idx = {v: i for i, v in enumerate(order)}
        cases.append((cl, np.array([idx[v] if v is not None else -1 for v in vals]), len(order), order))
    payload = [{"cl": c.tolist(), "known": k.tolist(), "nv": nv} for c, k, nv, _o in cases]
    f = tmp_path / "cases.json"
    f.write_text(json.dumps(payload))
    script = ("const {siInfer}=require(%r);const C=require(%r);"
              "console.log(JSON.stringify(C.map(c=>{const r=siInfer(c.cl,c.known,c.nv);"
              "return {i:Array.from(r.inf),c:Array.from(r.conf).map(x=>Number.isNaN(x)?null:x),s:r.status}})))"
              % (JS, str(f)))
    res = json.loads(subprocess.run([NODE, "-e", script], capture_output=True, text=True, check=True).stdout)
    for (cl, known, nv, order), js in zip(cases, res):
        vals = np.array([None if k < 0 else order[k] for k in known], dtype=object)
        py = SI.infer_label(cl, vals)
        name_of_js = dict(enumerate(order))
        py_calls = np.array([py["values"][i] if i >= 0 else None for i in py["inf"]], dtype=object)
        js_calls = np.array([name_of_js[i] if i >= 0 else None for i in js["i"]], dtype=object)
        assert (py_calls == js_calls).all(), (nv, py["calibration"]["status"], js["s"])
        pc = py["conf"]
        jc = np.array([np.nan if x is None else x for x in js["c"]], float)
        assert np.allclose(np.nan_to_num(pc, nan=-1), np.nan_to_num(jc, nan=-1), atol=1e-9)
