import json
import os
import shutil
import subprocess

import numpy as np
import pytest

from parascape import gene_set_search as GS

JS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "parascape", "web", "gene_set_search.js")
NODE = shutil.which("node") or next((p for p in (os.path.expanduser("~/anaconda3/envs/spacr-cloudflare/bin/node"),)
                                     if os.path.exists(p)), None)


def _toy(seed=0):
    r = np.random.default_rng(seed)
    n = 3000
    x, y = r.normal(size=n) * 10, r.normal(size=n) * 10
    x[100:120] = r.normal(size=20) * 0.5 + 30           # a tight group
    y[100:120] = r.normal(size=20) * 0.5
    x[r.random(n) < .05] = np.nan
    cl = r.integers(-1, 30, n)
    cl[100:120] = 7
    return x, y, cl


def test_tight_set_scores_tight():
    x, y, cl = _toy()
    tight = GS.map_spread(x, y, list(range(100, 120)))
    rand = GS.map_spread(x, y, list(range(1000, 1020)))
    assert tight["spread"] < 0.2 < 0.6 < rand["spread"]
    c = GS.clustering_together(cl, list(range(100, 120)))
    assert c["together"] == 1.0 and c["fold"] > 10


def test_ranking_prefers_the_tight_map():
    x, y, cl = _toy()
    r = np.random.default_rng(3)
    maps = {"tight": (x, y), "shuffled": (r.permutation(x), r.permutation(y))}
    assert GS.rank_maps(maps, list(range(100, 120)))[0][0] == "tight"
    parts = {"good": cl, "random": r.integers(0, 30, len(cl))}
    assert GS.rank_clusterings(parts, list(range(100, 120)))[0][0] == "good"


def test_too_few_placed_is_not_scored():
    x, y, cl = _toy()
    x2 = x.copy()
    x2[100:120] = np.nan
    assert GS.map_spread(x2, y, list(range(100, 120)))["spread"] is None


@pytest.mark.skipif(NODE is None, reason="node not available")
def test_js_equals_python(tmp_path):
    x, y, cl = _toy()
    sets = [list(range(100, 120)), list(range(1000, 1040)), [5, 6, 7, 8, 9, 2000, 2500]]
    f = tmp_path / "c.json"
    f.write_text(json.dumps({"x": [None if not np.isfinite(v) else v for v in x],
                             "y": [None if not np.isfinite(v) else v for v in y], "cl": cl.tolist(), "sets": sets}))
    script = ("const G=require(%r);const C=require(%r);console.log(JSON.stringify(C.sets.map(s=>"
              "[G.gsMapSpread(C.x,C.y,s),G.gsClusteringTogether(C.cl,s)])))" % (JS, str(f)))
    res = json.loads(subprocess.run([NODE, "-e", script], capture_output=True, text=True, check=True).stdout)
    for s, (jm, jc) in zip(sets, res):
        pm, pc = GS.map_spread(x, y, s), GS.clustering_together(cl, s)
        assert pm["placed"] == jm["placed"] and abs(pm["spread"] - jm["spread"]) < 1e-12
        assert pc["placed"] == jc["placed"]
        for k in ("together", "chance", "fold"):
            assert abs(pc[k] - jc[k]) < 1e-12
