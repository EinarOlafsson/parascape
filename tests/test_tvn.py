"""Typical variation normalisation (E24): control residuals, the shrinkage, and the arms built."""
import numpy as np
import pandas as pd

from parascape import batch_methods as BM


def _data(genes=60, seed=0):
    r = np.random.default_rng(seed)
    g = [f"g{i}" for i in range(genes)]
    axis = r.normal(size=genes); axis /= np.linalg.norm(axis)
    M, rows = {}, []
    for s in ("s1", "s2", "s3"):
        for c in ("wt", "ko"):
            mean = r.normal(5, 1, genes)
            for k in range(3):
                col = f"{s}|{c}{k}"
                M[col] = mean + axis * r.normal(0, 8) + r.normal(0, 0.05, genes)
                rows.append({"column": col, "study": s, "condition": c, "pass": True})
    return pd.DataFrame(M, index=g), pd.DataFrame(rows).set_index("column"), axis


CONTROLS = {s: [f"{s}|wt"] for s in ("s1", "s2", "s3")}


def test_residuals_are_centred_controls_only():
    M, R, _ = _data()
    E = BM.control_residuals(M, R, CONTROLS, M.index)
    assert E.shape[1] == 9 and all("|wt" in c for c in E)
    assert np.allclose(E[[c for c in E if c.startswith("s1")]].sum(axis=1), 0)


def test_tvn_shrinks_the_control_axis_and_keeps_the_rest():
    M, R, axis = _data()
    E = BM.control_residuals(M, R, CONTROLS, M.index)
    r = np.random.default_rng(1).normal(size=len(M))
    U = np.linalg.svd(E.to_numpy(), full_matrices=False)[0]
    other = r - U @ (U.T @ r)
    T = BM.tvn(pd.DataFrame({"axis": axis, "other": other}, index=M.index), E)
    assert np.linalg.norm(T["axis"]) < 0.3
    assert np.allclose(T["other"], other)


def test_tvn_without_controls_changes_nothing():
    M, _, _ = _data()
    pd.testing.assert_frame_equal(BM.tvn(M, pd.DataFrame(index=M.index)), M)


def test_every_arm_has_its_views():
    from parascape import expression_views as EV
    M, R, _ = _data()
    C, cond = EV.condition_means(M, R)
    reps = BM.tvn_representations(M, R, C, cond, M.index, CONTROLS)
    assert set(reps) == {v for a in BM.TVN_ARMS.values() for v in a[0]}
    assert all(np.isfinite(f.to_numpy()).all() for f, _s in reps.values())
