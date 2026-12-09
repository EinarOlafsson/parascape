"""Recipes of module settings (instruction 98, work package 6).

A recipe is a named bundle of the settings of one module, kept as one file, that knows its module
and the version of ParaScape it was saved with. These tests mirror what spaCR guarantees for its
own recipes: a round trip, a refusal across modules, a version gap that names the settings that
have gone, a damaged file that is reported rather than ignored, an overridable folder, and a name
with awkward characters that gets a safe file without taking another recipe file.

They are not about :mod:`parascape.question_templates`, which holds the way of asking a biological
question in the Infer module. That was called a recipe until 2026-11-12; the last tests of this file
check that the old names say where they went.
"""
import json
import os

import pytest

from parascape import recipes as R


@pytest.fixture
def folder(tmp_path, monkeypatch):
    """Keep every recipe in a scratch folder so no test touches the home folder of the user."""
    root = tmp_path / "recipes"
    monkeypatch.setenv(R.RECIPE_DIR_ENV, str(root))
    return root


def make(name="Tight map", module="map", **settings):
    """A recipe with a few settings, captured the way a module captures its own."""
    return R.capture_recipe(module, name, settings or {"n_neighbors": 15, "min_dist": 0.05})


# ------------------------------------------------------------------ round trip and format
def test_a_recipe_survives_a_save_and_a_load(folder):
    recipe = R.capture_recipe("map", "Tight map", {"n_neighbors": 15, "min_dist": 0.05,
                                                  "measurements": ["a", "b"], "live": True},
                              notes="for the screen")
    path = R.save_recipe(recipe)
    assert path == str(folder / "map" / "tight-map.json")
    loaded = R.load_recipe(path)
    assert loaded.name == "Tight map" and loaded.module == "map"
    assert loaded.settings == recipe.settings
    assert loaded.notes == "for the screen"
    assert loaded.parascape_version == R.parascape_version()
    assert loaded.created and loaded.path == path
    assert [r.name for r in R.list_recipes("map")] == ["Tight map"]


def test_the_file_is_one_json_with_the_documented_keys(folder):
    path = R.save_recipe(make())
    with open(path, encoding="utf-8") as handle:
        data = json.load(handle)
    assert set(data) == {"parascape_recipe", "name", "module", "parascape_version", "created",
                         "notes", "settings"}
    assert data["parascape_recipe"] == R.FORMAT_VERSION == 1
    assert data["module"] == "map" and data["parascape_version"] == R.parascape_version()
    assert data["settings"] == {"n_neighbors": 15, "min_dist": 0.05}
    assert not any(f.startswith(".recipe-") for f in os.listdir(folder / "map")), "temp file left"


def test_the_format_version_is_not_the_application_version(folder):
    """A file written by any application version is read when its format is one this reads."""
    path = R.save_recipe(make())
    data = json.load(open(path))
    data["parascape_version"] = "9.9.9"
    json.dump(data, open(path, "w"))
    assert R.load_recipe(path).parascape_version == "9.9.9"


def test_numpy_values_and_sets_are_kept_as_plain_data(folder):
    np = pytest.importorskip("numpy")
    recipe = R.capture_recipe("map", "np", {"a": np.float64(0.5), "b": np.int64(3), "c": {"x", "y"}})
    loaded = R.load_recipe(R.save_recipe(recipe))
    assert loaded.settings == {"a": 0.5, "b": 3, "c": ["x", "y"]}


# ------------------------------------------------------------------ the refusals
def test_a_recipe_from_another_module_is_refused_and_nothing_is_written(folder):
    recipe = make(module="map")
    written = []
    with pytest.raises(R.WrongModuleError) as error:
        R.apply_recipe(recipe, "network", {"n_neighbors", "min_dist"},
                       lambda values: written.append(values) or len(values))
    assert "'map'" in str(error.value) and "'network'" in str(error.value)
    assert written == [], "a refused recipe must not be partly applied"
    with pytest.raises(R.WrongModuleError):
        R.plan_apply(recipe, "network", {"n_neighbors"})


def test_importing_a_recipe_made_in_another_module_is_refused(folder, tmp_path):
    shared = tmp_path / "from_a_colleague.json"
    R.export_recipe(make(module="map"), str(shared))
    with pytest.raises(R.WrongModuleError):
        R.import_recipe(str(shared), "network")
    assert R.list_recipes("network") == []


def test_a_version_gap_names_the_settings_the_module_no_longer_has(folder):
    recipe = R.capture_recipe(
        "map", "old", {"n_neighbors": 15, "min_dist": 0.05, "retired_b": 1, "retired_a": 2})
    recipe.parascape_version = "0.0.9.0"
    plan = R.plan_apply(recipe, "map", {"n_neighbors", "min_dist", "seed"}, running="0.0.11.0")
    assert plan.version_differs and plan.needs_confirmation
    assert plan.missing == ("retired_a", "retired_b")
    assert plan.settings == {"n_neighbors": 15, "min_dist": 0.05}
    note = plan.note()
    assert "0.0.9.0" in note and "0.0.11.0" in note
    assert "retired_a" in note and "retired_b" in note, "the settings are named, not counted"
    seen = []
    report = R.apply_recipe(recipe, "map", {"n_neighbors", "min_dist", "seed"},
                            lambda values: seen.append(values) or len(values), running="0.0.11.0")
    assert seen == [{"n_neighbors": 15, "min_dist": 0.05}], "the missing settings are not written"
    assert report.applied == 2


def test_a_missing_setting_is_reported_even_when_the_version_is_the_same(folder):
    recipe = R.capture_recipe("map", "r", {"n_neighbors": 15, "gone": 1})
    recipe.parascape_version = "1.0"
    plan = R.plan_apply(recipe, "map", {"n_neighbors"}, running="1.0")
    assert not plan.version_differs and plan.missing == ("gone",) and plan.needs_confirmation


def test_a_matching_recipe_needs_no_question(folder):
    recipe = R.capture_recipe("map", "r", {"n_neighbors": 15})
    recipe.parascape_version = "1.0"
    plan = R.plan_apply(recipe, "map", {"n_neighbors", "seed"}, running="1.0")
    assert not plan.needs_confirmation and plan.note() == ""


def test_a_damaged_file_is_reported_not_ignored(folder):
    R.save_recipe(make("Good"))
    mod = folder / "map"
    (mod / "broken.json").write_text("{not json at all", encoding="utf-8")
    (mod / "package.json").write_text(json.dumps({"name": "x", "version": "1"}), encoding="utf-8")
    (mod / "newer.json").write_text(json.dumps(
        {"parascape_recipe": 2, "module": "map", "settings": {}}), encoding="utf-8")
    (mod / "no_module.json").write_text(json.dumps(
        {"parascape_recipe": 1, "settings": {}}), encoding="utf-8")
    (mod / "no_settings.json").write_text(json.dumps(
        {"parascape_recipe": 1, "module": "map"}), encoding="utf-8")
    (mod / "binary.json").write_bytes(b"\xff\xfe\x00\x80")
    other = make("Misfiled", module="network")
    other.path = ""
    R.save_recipe(other, directory=str(mod))
    listing = R.scan_recipes("map")
    assert [r.name for r in listing.recipes] == ["Good"], "good recipes are still listed"
    reasons = {os.path.basename(p): why for p, why in listing.problems}
    assert set(reasons) == {"broken.json", "package.json", "newer.json", "no_module.json",
                            "no_settings.json", "binary.json", "misfiled.json"}
    assert "not valid JSON" in reasons["broken.json"]
    assert "not a ParaScape recipe" in reasons["package.json"]
    assert "newer" in reasons["newer.json"] and "2" in reasons["newer.json"]
    assert "module" in reasons["no_module.json"]
    assert "settings" in reasons["no_settings.json"]
    assert "'network'" in reasons["misfiled.json"]
    for why in reasons.values():
        assert why, "every problem says why"
    with pytest.raises(R.NotARecipeError) as error:
        R.load_recipe(str(mod / "broken.json"))
    assert "broken.json" in str(error.value)
    with pytest.raises(R.NotARecipeError):
        R.load_recipe(str(mod / "missing.json"))


def test_saving_never_overwrites_a_damaged_file(folder):
    mod = folder / "map"
    mod.mkdir(parents=True)
    (mod / "tight-map.json").write_text("garbage", encoding="utf-8")
    path = R.save_recipe(make("Tight map"))
    assert os.path.basename(path) == "tight-map-2.json"
    assert (mod / "tight-map.json").read_text(encoding="utf-8") == "garbage"


# ------------------------------------------------------------------ storage
def test_the_folder_override_is_honoured(tmp_path, monkeypatch):
    elsewhere = tmp_path / "shared" / "lab"
    monkeypatch.setenv(R.RECIPE_DIR_ENV, str(elsewhere))
    path = R.save_recipe(make())
    assert path.startswith(str(elsewhere / "map"))
    assert R.recipes_dir() == str(elsewhere)
    assert R.recipes_dir("map") == str(elsewhere / "map")


def test_without_an_override_the_folder_is_under_the_home_folder(tmp_path, monkeypatch):
    monkeypatch.delenv(R.RECIPE_DIR_ENV, raising=False)
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))
    assert R.recipes_dir("map", create=False) == str(tmp_path / ".parascape" / "recipes" / "map")


def test_looking_creates_no_folder(folder):
    assert R.scan_recipes("map").recipes == []
    assert R.find_recipe("map", "nothing") is None
    assert not folder.exists()


def test_each_module_has_its_own_folder_and_list(folder):
    R.save_recipe(make("A", module="map"))
    R.save_recipe(make("B", module="network"))
    assert [r.name for r in R.list_recipes("map")] == ["A"]
    assert [r.name for r in R.list_recipes("network")] == ["B"]
    assert (folder / "map").is_dir() and (folder / "network").is_dir()


# ------------------------------------------------------------------ names and file names
def test_awkward_names_give_safe_file_names_that_stay_inside_the_folder(folder):
    names = ["../../etc/passwd", "a/b\\c:d*e?f", "Café ☕ crème", "日本語", "???", "CON",
             "x" * 500, ".hidden", "tab\tname\nnewline"]
    for name in names:
        path = R.save_recipe(R.capture_recipe("map", name, {"k": 1}))
        assert os.path.dirname(path) == str(folder / "map"), name
        stem = os.path.basename(path)[:-5]
        assert stem and all(c.isalnum() or c == "-" for c in stem), (name, stem)
        assert len(stem) <= 70
        assert R.load_recipe(path).name == name.strip(), "the display name is kept verbatim"
    assert R.slug("Café ☕ crème") == "cafe-creme"
    assert R.slug("CON") == "con-recipe"
    assert R.slug("日本語").startswith("recipe-") and R.slug("日本語") != R.slug("???")
    assert not (folder / "etc").exists() and not (folder.parent / "etc").exists()


def test_names_that_slug_alike_do_not_collide(folder):
    first = R.save_recipe(R.capture_recipe("map", "Tight map", {"k": 1}))
    second = R.save_recipe(R.capture_recipe("map", "tight-map", {"k": 2}))
    third = R.save_recipe(R.capture_recipe("map", "Tight  Map!", {"k": 3}))
    assert len({first, second, third}) == 3
    by_name = {r.name: r.settings["k"] for r in R.list_recipes("map")}
    assert by_name == {"Tight map": 1, "tight-map": 2, "Tight  Map!": 3}, "nothing was overwritten"


def test_two_names_with_no_plain_letters_do_not_collide(folder):
    a = R.save_recipe(R.capture_recipe("map", "日本語", {"k": 1}))
    b = R.save_recipe(R.capture_recipe("map", "中文", {"k": 2}))
    assert a != b and len(R.list_recipes("map")) == 2


def test_saving_the_same_name_again_replaces_it(folder):
    R.save_recipe(R.capture_recipe("map", "Tight map", {"k": 1}))
    R.save_recipe(R.capture_recipe("map", "tight MAP ", {"k": 2}))
    listing = R.list_recipes("map")
    assert len(listing) == 1 and listing[0].settings == {"k": 2}


def test_a_recipe_needs_a_name_and_a_module(folder):
    with pytest.raises(R.RecipeError):
        R.capture_recipe("map", "   ", {})
    with pytest.raises(R.RecipeError):
        R.capture_recipe("", "x", {})


# ------------------------------------------------------------------ rename, delete, share
def test_rename_moves_the_file_and_refuses_a_taken_name(folder):
    a = make("A")
    R.save_recipe(a)
    b = make("B")
    R.save_recipe(b)
    with pytest.raises(R.RecipeExistsError):
        R.rename_recipe(b, "a")
    assert b.name == "B" and os.path.isfile(b.path), "a refused rename changes nothing"
    old = a.path
    new = R.rename_recipe(a, "Wider map")
    assert os.path.basename(new) == "wider-map.json" and not os.path.exists(old)
    assert sorted(r.name for r in R.list_recipes("map")) == ["B", "Wider map"]
    with pytest.raises(R.RecipeError):
        R.rename_recipe(a, "  ")


def test_rename_changing_only_the_case_keeps_one_file(folder):
    recipe = make("tight map")
    R.save_recipe(recipe)
    R.rename_recipe(recipe, "Tight Map")
    assert [r.name for r in R.list_recipes("map")] == ["Tight Map"]
    assert len(os.listdir(folder / "map")) == 1


def test_delete_removes_the_file(folder):
    recipe = make()
    R.save_recipe(recipe)
    assert R.delete_recipe(recipe) is True
    assert R.list_recipes("map") == [] and R.delete_recipe(recipe) is False


def test_sharing_is_one_file_that_another_person_can_import(folder, tmp_path, monkeypatch):
    recipe = R.capture_recipe("map", "Tight map", {"n_neighbors": 15}, notes="n")
    sent = tmp_path / "outbox" / "tight.json"
    R.export_recipe(recipe, str(sent))
    monkeypatch.setenv(R.RECIPE_DIR_ENV, str(tmp_path / "their_folder"))
    got = R.import_recipe(str(sent), "map")
    assert got.name == "Tight map" and got.settings == {"n_neighbors": 15} and got.notes == "n"
    assert [r.name for r in R.list_recipes("map")] == ["Tight map"]
    with pytest.raises(R.RecipeExistsError):
        R.import_recipe(str(sent), "map")
    again = R.import_recipe(str(sent), "map", replace=True)
    assert len(R.list_recipes("map")) == 1 and again.path


def test_importing_a_damaged_file_says_why(folder, tmp_path):
    bad = tmp_path / "bad.json"
    bad.write_text("[1, 2", encoding="utf-8")
    with pytest.raises(R.NotARecipeError) as error:
        R.import_recipe(str(bad), "map")
    assert "bad.json" in str(error.value) and "JSON" in str(error.value)


# ------------------------------------------------------------------ the panel
from PySide6 import QtCore, QtWidgets  # noqa: E402


@pytest.fixture(scope="module")
def qapp():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


# --------------------------------------------------------------------------- the old names
def test_an_old_import_from_the_recipes_of_a_question_says_where_the_name_went():
    """`parascape.recipes` used to hold the way of asking a question. Code that still imports from it
    must fail, since a settings recipe has no `run`, and the failure must say what to import."""
    with pytest.raises(ImportError, match=r"question_templates\.run"):
        from parascape.recipes import run  # noqa: F401
    with pytest.raises(ImportError, match=r"question_templates\.TemplateStore"):
        from parascape.recipes import RecipeStore  # noqa: F401


def test_every_moved_name_points_at_something_that_exists():
    """A message that sends a reader to a name that is not there is worse than no message."""
    from parascape import question_templates as Q
    for old, new in R._MOVED.items():
        assert hasattr(Q, new), f"{old} is said to have moved to {new}, which is not in question_templates"
        assert not old in dir(R), f"{old} is both here and said to have moved"


def test_a_name_that_never_existed_is_still_an_ordinary_attribute_error():
    with pytest.raises(AttributeError):
        R.no_such_thing
    assert not hasattr(R, "no_such_thing")


def test_the_word_recipe_in_this_module_has_one_meaning():
    """The class that remains under the old name is the settings recipe, which has no question."""
    assert not hasattr(R.Recipe, "question") and not hasattr(R.Recipe, "holdout")
    assert {"name", "module", "settings"} <= set(R.Recipe.__dataclass_fields__)
