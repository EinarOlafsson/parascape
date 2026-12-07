"""The P floor of every empirical null must sit below the smallest threshold a call can need.

An empirical P is at least 1 / (draws + 1). If that floor is above the BH threshold a call needs, the call is
decided by the number of draws, not by the data: every gene at the floor passes or none does (item 101,
2026-12-06: GRA45 clients kept 718, 0, 588 or 657 genes depending on the seed at 500 draws). For each null:
family size m (the most tests the P is corrected with), the smallest call set k_min that must be decidable,
and the lowest level alpha it is tested at (the paper-wide two-stage level has been >= 0.027; 0.025 is used).
"""
import importlib.util
import os

ALPHA = 0.025
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _script_constant(path, name):
    spec = importlib.util.spec_from_file_location("x", os.path.join(ROOT, path))
    src = open(spec.origin).read()
    for line in src.splitlines():
        if line.startswith(f"{name} ="):
            return int(eval(line.split("=", 1)[1].split("#")[0]))
    raise AssertionError(name)


def _check(draws, m, k_min, label):
    floor = 1.0 / (draws + 1)
    need = ALPHA * k_min / m
    assert floor < need, f"{label}: floor {floor:.2g} >= threshold {need:.2g} ({draws} draws, m={m}, k={k_min})"


def test_seed_set_gene_null():
    from parascape import seed_sets as SS
    _check(SS.NULL_DRAWS, 8164, 82, "seed-set genes (calls of >= 1 % of the genome)")


def test_seed_set_question_control():
    from parascape import seed_sets as SS
    _check(SS.CONTROL_DRAWS, 12, 1, "seed-set questions (a single question of twelve)")


def test_seed_set_feature_background():
    from parascape import seed_set_features as SF
    _check(SF.BACKGROUND_DRAWS, 61, 1, "seed-set features (a single feature of the largest level, 61 tests)")


def test_distinguishing_permutations():
    from parascape import distinguishing as DG
    _check(DG.PERMUTATIONS, 8164, 82, "distinguishing genes (calls of >= 1 % of the genome)")


def test_pathway_tracking_null():
    for name in ("NULL_DRAWS", "LSO_NULL_DRAWS"):
        _check(_script_constant("scripts/infer_bench/fig6_compute.py", name), 10, 1, f"pathway tracking ({name})")
