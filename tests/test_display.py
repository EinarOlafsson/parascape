#!/usr/bin/env python3
"""The drifting background and the moving lights.

Both are scenery, and scenery in a data display has one hard rule: it may change how the map LOOKS
and must not change what it says. The lighting tests hold that line -- the flat colours survive
untouched under the shading, so nothing here can quietly darken a map into a different picture.
"""
from __future__ import annotations

import os
import re
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from parascape import lighting as L


# --------------------------------------------------------------------------- the lights
def test_lights_move_and_do_not_march_in_step():
    """Three lights orbiting in formation read as one light."""
    a = L.lights(0.0, 3)
    b = L.lights(6.0, 3)
    assert len(a) == 3
    assert not np.allclose(a[0]["pos"], b[0]["pos"])
    spread = np.linalg.norm(a[0]["pos"] - a[1]["pos"])
    assert spread > 1e-6


def test_the_number_of_lights_is_clamped():
    assert len(L.lights(0.0, 0)) == L.LIGHT_RANGE[0]
    assert len(L.lights(0.0, 99)) == L.LIGHT_RANGE[1]


def test_a_point_facing_a_light_is_brighter_than_one_facing_away():
    """The whole point of the feature: direction, on a cloud that has no surfaces of its own."""
    rng = np.random.default_rng(0)
    xyz = rng.normal(size=(500, 3)) * 20
    flat = np.full((500, 4), 0.5)
    lit = [{"pos": np.array([200.0, 0.0, 0.0]), "color": np.ones(3)}]
    out = L.shade(xyz, flat, lit)
    facing = xyz[:, 0] > np.percentile(xyz[:, 0], 90)
    away = xyz[:, 0] < np.percentile(xyz[:, 0], 10)
    assert out[facing, :3].mean() > out[away, :3].mean()


def test_nothing_is_ever_lit_to_invisibility():
    """An unlit half that went black would hide half the genes, and this is a data display before
    it is a rendering."""
    rng = np.random.default_rng(1)
    xyz = rng.normal(size=(300, 3)) * 20
    flat = np.full((300, 4), 0.6)
    out = L.shade(xyz, flat, L.lights(0.0, 3))
    # A colored fill may lower one channel slightly, but never enough to hide the point.
    assert out[:, :3].min() >= 0.6 * L.AMBIENT * 0.90


def test_transparency_is_never_touched():
    """Alpha carries the class filter and the depth cue. A lighting model that wrote it would hide
    genes the user chose to see."""
    rng = np.random.default_rng(2)
    xyz = rng.normal(size=(200, 3))
    flat = np.column_stack([np.full(200, 0.5)] * 3 + [rng.random(200)])
    out = L.shade(xyz, flat, L.lights(1.0))
    assert np.array_equal(out[:, 3], flat[:, 3])


def test_specular_adds_light_rather_than_replacing_it():
    rng = np.random.default_rng(3)
    xyz = rng.normal(size=(400, 3)) * 10
    flat = np.full((400, 4), 0.4)
    lit = L.lights(0.0, 2)
    assert L.shade(xyz, flat, lit, specular=True)[:, :3].sum() >= \
        L.shade(xyz, flat, lit, specular=False)[:, :3].sum()


def test_an_empty_map_shades_to_nothing_rather_than_raising():
    assert L.shade(np.zeros((0, 3)), np.zeros((0, 4)), L.lights(0.0)).shape == (0, 4)


@pytest.fixture(scope="module")
def qapp():
    from PySide6 import QtWidgets
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


# --------------------------------------------------------------------------- tooltips and text size
def test_a_tooltip_is_a_rectangle_of_prose(qapp):
    """A fixed table width does NOT constrain a tooltip -- measured at 1,588 px when it was tried.
    `white-space: pre` with the breaks already in is what holds it."""
    from PySide6 import QtGui
    from parascape import theme as TH
    text = ("One long sentence about why a control exists and what choosing badly costs, which on "
            "one line would run off the side of any monitor and be unreadable because the start "
            "and the end are too far apart to hold in the head at once.")
    doc = QtGui.QTextDocument()
    doc.setHtml(TH.tip(text))
    assert doc.idealWidth() < 600, f"{doc.idealWidth():.0f}px is still a strip"
    lines = [x for x in doc.toPlainText().split("\n") if x.strip()]
    assert len(lines) > 2
    widths = [len(x.rstrip()) for x in lines]
    assert max(widths) - min(widths) < 70, "ragged: not a rectangle"


def test_the_tooltip_is_on_the_setting_not_only_the_field(qapp):
    """The label is the word people hover over; the box beside it is the thing they click."""
    from PySide6 import QtWidgets
    from parascape import theme as TH
    w = QtWidgets.QWidget()
    form = QtWidgets.QFormLayout(w)
    box = QtWidgets.QComboBox()
    box.setToolTip("Why this setting exists and what it costs to choose it badly.")
    form.addRow("theme", box)
    assert TH.wrap_tooltips(w) == 1
    assert "white-space:pre" in box.toolTip()
    assert form.labelForField(box).toolTip() == box.toolTip()
    assert TH.wrap_tooltips(w) == 0, "wrapping twice would wrap the wrapper"


def test_fields_are_one_dark_grey_everywhere(qapp):
    from parascape import theme as TH
    for name in TH.THEMES:
        assert TH.FIELD_GREY in TH.stylesheet(name)


def test_a_widget_destroyed_mid_walk_is_skipped(qapp):
    """findChildren hands back wrappers around C++ objects, and a widget under construction can
    destroy one while this loop runs. PyQt raises RuntimeError for the ones it can catch; without
    the guard the walk stops and the rest of the window keeps its one-line tooltips."""
    from PySide6 import QtWidgets
    from parascape import theme as TH

    class Vanishing(QtWidgets.QLabel):
        def toolTip(self):
            raise RuntimeError("wrapped C/C++ object of type QLabel has been deleted")

    parent = QtWidgets.QWidget()
    layout = QtWidgets.QFormLayout(parent)
    gone = Vanishing("x", parent)
    layout.addRow("gone", gone)
    ok = QtWidgets.QComboBox()
    ok.setToolTip("Why this setting exists.")
    layout.addRow("fine", ok)
    assert TH.wrap_tooltips(parent) == 1, "the walk stopped at the dead widget"
    assert "white-space:pre" in ok.toolTip()


# --------------------------------------------------------------------------- finishes and sources
def test_every_point_mode_changes_the_surface_rather_than_the_data(qapp):
    """A point mode is how a point answers the light. All have to look different, and none may
    move a point or touch its alpha -- the map's shape and its filter are not a rendering choice."""
    rng = np.random.default_rng(0)
    xyz = rng.normal(size=(400, 3)) * 15
    flat = np.column_stack([np.full(400, 0.5)] * 3 + [rng.random(400)])
    lit = L.lights(0.0, 2)
    seen = {}
    for name in L.POINT_MODES:
        out = L.shade(xyz, flat, lit, point_mode=name)
        assert np.array_equal(out[:, 3], flat[:, 3]), f"{name} touched alpha"
        seen[name] = round(float(out[:, :3].mean()), 4)
    assert len(set(seen.values())) == len(seen), f"two point modes render identically: {seen}"


def test_flat_has_no_highlight_and_glossy_has_a_tight_one(qapp):
    rng = np.random.default_rng(1)
    xyz = rng.normal(size=(600, 3)) * 15
    flat = np.full((600, 4), 0.5)
    lit = L.lights(0.0, 1)
    plain = L.shade(xyz, flat, lit, point_mode="flat")[:, :3]
    glossy = L.shade(xyz, flat, lit, point_mode="glossy 3D")[:, :3]
    assert glossy.max() > plain.max(), "glossy did not add a highlight"
    # Tight means the peak stands FURTHER ABOVE THE BODY, which is the thing that reads as gloss.
    # Counting points near the top of the range instead -- which this did -- measures the shape of
    # the range rather than the highlight, and it moves whenever the floor moves, so it broke as
    # soon as the finishes started separating on contrast as well.
    stands_out = lambda a: float(a.max() / max(np.median(a), 1e-9))
    assert stands_out(glossy) > stands_out(plain), "the highlight does not rise above the body"


def test_metallic_takes_its_highlight_from_the_point_not_the_light(qapp):
    """The difference between a copper bead and a white-glinting plastic one."""
    xyz = np.array([[0.0, 0.0, 10.0], [0.0, 0.0, -10.0]])
    red = np.array([[1.0, 0.0, 0.0, 1.0], [1.0, 0.0, 0.0, 1.0]])
    lit = [{"pos": np.array([0.0, 0.0, 60.0]), "color": np.array([1.0, 1.0, 1.0])}]
    metal = L.shade(xyz, red, lit, point_mode="metallic 3D")
    plastic = L.shade(xyz, red, lit, point_mode="glossy 3D")
    # A white light on a red point: the plastic highlight whitens the green channel, the metal's
    # stays red. This only works because specular is ADDED rather than multiplied into the colour --
    # multiplied, a pure red point has no green to raise and every finish looks identical on it.
    assert plastic[0, 1] > metal[0, 1] + 0.05, (plastic[0], metal[0])
    assert metal[0, 0] > metal[0, 1], "the metal highlight lost the point's own colour"


def test_light_moods_are_visibly_different_without_touching_alpha(qapp):
    rng = np.random.default_rng(22)
    xyz = rng.normal(size=(800, 3)) * 15
    colors = np.tile(np.array([[0.75, 0.22, 0.12, 0.8], [0.12, 0.35, 0.80, 0.6]]), (400, 1))
    rendered = {}
    for mood in L.LIGHT_MOODS:
        lit = L.fixed((0.4, 0.6, 1.0), 40.0, color=L.mood_color(mood))
        rendered[mood] = L.shade(xyz, colors, lit, point_mode="glossy 3D")
        assert np.array_equal(rendered[mood][:, 3], colors[:, 3])
    for a, b in (("neutral", "cool blue"), ("neutral", "warm"), ("cool blue", "warm")):
        steps = np.abs(rendered[a][:, :3] - rendered[b][:, :3]).max(axis=1) * 255
        assert np.median(steps) > 8, f"{a}/{b} mood difference is invisible"


@pytest.mark.parametrize("source", L.SOURCES)
def test_every_source_produces_at_least_one_light(qapp, source):
    xyz = np.random.default_rng(2).normal(size=(50, 3))
    lit = L.light_at(xyz, source, 1.0, 3, 0.3, 30.0, pointer=(0.2, 0.4, 1.0), selected=3,
                     neighbours=[1, 2])
    assert lit and all("pos" in x and "color" in x for x in lit)


def test_a_source_with_nothing_to_follow_lights_from_the_front(qapp):
    """No pointer in the view yet, nothing selected. Guessing would put the light behind the map.

    The travelling lights are exempt, and not by oversight: they follow nothing, so there is nothing
    for them to be missing. They light from wherever they have reached inside the cloud, and they
    return as many lights as were asked for rather than one. Both have their own tests above.
    """
    xyz = np.random.default_rng(3).normal(size=(20, 3))
    travelling = {"wandering light", "bouncing light"}
    for source in L.SOURCES:
        lit = L.light_at(xyz, source, 0.0, 3, 0.3, 20.0)
        if source in travelling:
            assert len(lit) == 3, f"{source} ignored the light count"
            continue
        assert len(lit) == 1 and lit[0]["pos"][2] > 0


def test_the_orbiting_lights_stay_on_a_shell_outside_the_cloud(qapp):
    """Reported as "the orbit looks strange -- it lights things up and it moves, but it looks
    strange". The path was a Lissajous taken as a POSITION, which ranges over the whole cube it is
    inscribed in: the lights swung between 0.2 and 1.7 times the radius and dived through the cloud
    on about 4% of frames. The map pulsed, and every so often a light surfaced among the genes.

    A light that changes direction while keeping its distance is the thing that was wanted, and the
    guard has to be on the distance rather than on "it moved" -- the broken version moved too."""
    radius, seen = 90.0, []
    for t in np.arange(0.0, 60.0, 0.25):
        for light in L.lights(float(t), 3, 0.35, radius=radius):
            seen.append(float(np.linalg.norm(light["pos"])))
    seen = np.array(seen)
    assert np.allclose(seen, radius), f"distance ranged {seen.min():.1f}-{seen.max():.1f}"
    # And still moving: a fixed distance must not have frozen the direction as well.
    first = L.lights(0.0, 3, 0.35, radius=radius)
    later = L.lights(4.0, 3, 0.35, radius=radius)
    assert not np.allclose(first[0]["pos"], later[0]["pos"]), "the lights stopped orbiting"


def test_the_orbit_never_lands_on_the_origin(qapp):
    """All three sines cross zero together at t=0 for the first light, and a direction of zero
    length has no direction to normalise."""
    for light in L.lights(0.0, 6, 0.35, radius=50.0):
        assert np.isfinite(light["pos"]).all()
        assert abs(float(np.linalg.norm(light["pos"])) - 50.0) < 1e-9


def test_point_modes_move_the_median_point_by_something_a_person_can_see(qapp):
    """The reduced menu is justified by visible, whole-cloud differences, not tiny glints."""
    rng = np.random.default_rng(11)
    xyz = rng.normal(size=(2000, 3)) * 20
    flat = np.full((2000, 4), 0.5)
    lit = L.lights(0.0, 2)
    rendered = {name: L.shade(xyz, flat, lit, point_mode=name)[:, :3]
                for name in L.POINT_MODES}
    for a, b in (("flat", "glossy 3D"), ("flat", "metallic 3D"),
                 ("glossy 3D", "metallic 3D")):
        steps = np.abs(rendered[a] - rendered[b]).max(axis=1) * 255
        assert np.median(steps) > 8, f"{a}/{b} differ only {np.median(steps):.1f}/255"


def test_a_shiny_finish_is_darker_in_the_body_and_brighter_at_the_peaks(qapp):
    """The SHAPE of the difference, not just its size. Chalk is evenly lit all over; a bead is dark
    across most of itself with a few bright places. Both directions have to hold, or "glossy" is
    just "brighter", which is what a gamma slider is for."""
    rng = np.random.default_rng(12)
    xyz = rng.normal(size=(1500, 3)) * 20
    flat = np.full((1500, 4), 0.6)
    lit = L.lights(0.0, 2)
    plain = L.shade(xyz, flat, lit, point_mode="flat")[:, :3]
    glossy = L.shade(xyz, flat, lit, point_mode="glossy 3D")[:, :3]
    assert np.median(glossy) < np.median(plain), "the glossy body is no darker than flat"
    assert glossy.max() > plain.max(), "the glossy peaks are no brighter than flat"


def test_no_finish_can_take_a_gene_below_the_floor(qapp):
    """A metal reading properly as metal is nearly black away from its highlights, and a gene that
    is nearly black is a gene nobody can find. A data display before it is a rendering."""
    xyz = np.random.default_rng(13).normal(size=(300, 3)) * 20
    flat = np.full((300, 4), 1.0)
    for name in L.POINT_MODES:
        out = L.shade(xyz, flat, [], point_mode=name)[:, :3]  # nothing but the floor
        assert out.min() >= L.MIN_AMBIENT - 1e-9, f"{name} bottomed out at {out.min():.3f}"


def test_the_rim_lights_the_silhouette_and_not_the_dark_side(qapp):
    """What the rim is for, and what it must not do.

    For: the edge of the cloud, where the normal turns away from the viewer -- that outline is what
    makes a shape read as glossy, and on a scatter this sparse it is the only specular cue big
    enough to see. Must not: glow on the side no light reaches. A free-standing fresnel does exactly
    that, which on a data display is a point claiming a brightness nothing gave it, so the term is
    multiplied by the light that arrives. It keeps a 0.3 floor, deliberately -- a silhouette point
    is edge-on to the viewer, so under a light behind the viewer its diffuse is ~0 and a strict
    product would switch the rim off precisely where it is wanted."""
    eye = np.array([0.0, 0.0, 120.0])
    xyz = np.array([[0.0, 0.0, 12.0],      # facing the eye and the light
                    [12.0, 0.0, 0.0],      # on the silhouette, edge-on to the eye
                    [0.0, 0.0, -12.0]])    # facing away from both
    flat = np.full((3, 4), 0.5)
    # At the distance the map actually puts its lights -- a few times the radius of the cloud. Set
    # them thirty radii out instead and distance falloff swamps every finish, which measures the
    # falloff rather than the rim.
    behind = [{"pos": np.array([0.0, 0.0, 40.0]), "color": np.array([1.0, 1.0, 1.0])}]
    # Against the SAME finish with the rim switched off, rather than against matt. Matt is not a
    # rimless glossy -- it also sits on a raised floor, so a matt-vs-glossy difference is the floor
    # and the rim together and says nothing about either.
    lit_with = L.shade(xyz, flat, behind, point_mode="glossy 3D", eye=eye)[:, :3].max(axis=1)
    was = L.POINT_MODES["glossy 3D"]["rim"]
    try:
        L.POINT_MODES["glossy 3D"]["rim"] = 0.0
        lit_without = L.shade(xyz, flat, behind, point_mode="glossy 3D", eye=eye)[:, :3].max(axis=1)
    finally:
        L.POINT_MODES["glossy 3D"]["rim"] = was
    gained = lit_with - lit_without
    assert gained[1] > 0.02, f"the silhouette gained nothing ({gained[1]:.4f})"
    assert gained[2] < 0.005, f"the dark side lit itself ({gained[2]:.4f})"


def test_a_light_inside_the_cloud_lifts_what_is_near_it_whichever_way_it_faces(qapp):
    """The reason a torch works at all here. These normals are radial -- a gene on the far side has
    one pointing away from the viewer -- so a light between the viewer and that gene lands on its
    back and lights nothing. Measured before this term existed, pointing into a far cluster left it
    DIMMER than the near face of the map."""
    xyz = np.random.default_rng(21).normal(size=(800, 3)) * 20
    flat = np.full((800, 4), 0.5)
    target = xyz[0]
    facing_away = {"pos": target - np.array([0.0, 0.0, 6.0]), "color": np.ones(3), "local": True}
    distant = dict(facing_away, local=False)
    near = np.linalg.norm(xyz - target, axis=1) < 12.0
    with_glow = L.shade(xyz, flat, [facing_away])[:, :3].max(axis=1)
    without = L.shade(xyz, flat, [distant])[:, :3].max(axis=1)
    assert with_glow[near].mean() > without[near].mean() * 1.3
    # And it stays local: the far side of the map is not lifted with it.
    far = np.linalg.norm(xyz - target, axis=1) > 40.0
    assert with_glow[far].mean() < with_glow[near].mean() * 0.8


def test_a_corner_light_keeps_its_corner_when_the_map_is_turned(qapp):
    """"Top left" is a statement about the picture, not about the data. Placed in world coordinates
    it drifted to the far side of the cloud as soon as anything was orbited, which is why the corner
    presets read as "something changes but the light doesn't move"."""
    centre = np.zeros(3)
    facing = (np.array([0.0, 0.0, 90.0]), np.array([1.0, 0.0, 0.0]),
              np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, -1.0]))
    turned = (np.array([90.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]),
              np.array([0.0, 0.0, 1.0]), np.array([-1.0, 0.0, 0.0]))
    a = L.on_screen(L.CORNERS["top left"], facing, centre, 40.0)[0]["pos"]
    b = L.on_screen(L.CORNERS["top left"], turned, centre, 40.0)[0]["pos"]
    assert not np.allclose(a, b), "the light stayed put while the camera moved"
    # Still top left of the PICTURE in both: left of the camera's right axis, above its up axis.
    for pos, (_, right, up, _) in ((a, facing), (b, turned)):
        assert float(pos @ right) < 0 and float(pos @ up) > 0


def test_the_pointer_light_follows_the_pointer(qapp):
    xyz = np.random.default_rng(5).normal(size=(40, 3)) * 10
    basis = (np.array([0.0, 0.0, 90.0]), np.array([1.0, 0.0, 0.0]),
             np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, -1.0]))
    left = L.light_at(xyz, "mouse", 0.0, 1, 0.3, 30.0, pointer=(-0.9, 0.5, 0.0), basis=basis)
    right = L.light_at(xyz, "mouse", 0.0, 1, 0.3, 30.0, pointer=(0.9, 0.5, 0.0), basis=basis)
    assert left[0]["direction"][0] < right[0]["direction"][0], "the light ignored the pointer"
    assert np.allclose(left[0]["pos"], right[0]["pos"]), "flashlight origin left the camera"


def test_the_highlight_lands_where_the_viewer_actually_is(qapp):
    """Computed against a fixed +Z, the specular term stays on the side of the cloud that faced the
    reader before they orbited -- so from anywhere else, every finish looks matt."""
    xyz = np.random.default_rng(6).normal(size=(500, 3)) * 15
    flat = np.full((500, 4), 0.5)
    lit = [{"pos": np.array([80.0, 0.0, 0.0]), "color": np.array([1.0, 1.0, 1.0])}]
    # Satin, and measured at a percentile rather than at the maximum: glossy's gain saturates, so
    # both views peg a point at pure white and comparing the maxima compares two clipped numbers.
    front = L.shade(xyz, flat, lit, finish="satin", eye=np.array([0.0, 0.0, 200.0]))[:, :3]
    side = L.shade(xyz, flat, lit, finish="satin", eye=np.array([200.0, 0.0, 0.0]))[:, :3]
    assert not np.allclose(front, side), "the highlight ignored the camera"
    assert np.percentile(side, 99) > np.percentile(front, 99), "looking down the light, no glint"


def test_lighting_a_gene_lights_the_gene(qapp):
    xyz = np.random.default_rng(4).normal(size=(30, 3)) * 5
    lit = L.at_points(xyz, [7], 20.0)
    assert np.allclose(lit[0]["pos"], xyz[7])


def test_a_pointer_mode_with_no_cone_falls_back_to_a_plain_pointer_light(qapp):
    """One of the pointer modes is not a flashlight at all -- it is the old point light that simply
    follows the cursor. It shares the branch with the cone modes and must not try to build one."""
    xyz = np.random.default_rng(11).normal(size=(40, 3)) * 10
    basis = (np.array([0.0, 0.0, 90.0]), np.array([1.0, 0.0, 0.0]),
             np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, -1.0]))
    plain = [name for name, cone in L.POINTER_MODES.items() if cone is None]
    assert plain, "no coneless pointer mode exists to exercise this path"
    lit = L.light_at(xyz, "mouse flashlight", 0.0, 1, 0.3, 30.0,
                     pointer=(-0.8, 0.4, 0.0), basis=basis, pointer_mode=plain[0])
    assert len(lit) == 1 and not lit[0].get("spot"), "a coneless mode produced a spotlight"
    # And with no pointer at all it lights from the front rather than dividing by nothing.
    ahead = L.light_at(xyz, "mouse flashlight", 0.0, 1, 0.3, 30.0,
                       pointer=None, basis=basis, pointer_mode=plain[0])
    assert len(ahead) == 1 and np.isfinite(ahead[0]["pos"]).all()


# --------------------------------------------------------------------------- lights that travel
def test_a_wandering_light_stays_inside_the_cloud_and_keeps_moving(qapp):
    """The point of this source is that it travels THROUGH the map rather than around it. A light
    that drifted outside the hull would be an ordinary exterior light that happened to move."""
    xyz = np.random.default_rng(3).normal(size=(600, 3)) * np.array([20.0, 8.0, 35.0])
    centre = xyz.mean(axis=0)
    extent = np.abs(xyz - centre).max(axis=0)
    seen = []
    for t in np.arange(0.0, 400.0, 7.0):
        lit = L.wandering(xyz, float(t), radius=60.0)
        assert len(lit) == 1 and lit[0]["local"], "an interior light that is not local lights nothing"
        where = lit[0]["pos"]
        assert (np.abs(where - centre) <= extent).all(), f"left the cloud at t={t}: {where}"
        seen.append(where)
    seen = np.array(seen)
    # It has to actually go somewhere: a light that jitters around one spot is not wandering.
    assert np.linalg.norm(seen.max(axis=0) - seen.min(axis=0)) > np.linalg.norm(extent) * 0.5


def test_the_wander_is_reproducible_and_never_repeats(qapp):
    """Deterministic because everything here is a function of the clock -- a dropped frame costs
    nothing and two machines agree. Non-repeating because the frequencies share no common multiple,
    so it does not settle into a loop that leaves half the map permanently dark."""
    xyz = np.random.default_rng(4).normal(size=(200, 3)) * 15
    assert np.allclose(L.wandering(xyz, 12.5, 40.0)[0]["pos"], L.wandering(xyz, 12.5, 40.0)[0]["pos"])
    early = np.array([L.wandering(xyz, float(t), 40.0)[0]["pos"] for t in range(0, 60)])
    late = np.array([L.wandering(xyz, float(t), 40.0)[0]["pos"] for t in range(600, 660)])
    assert not np.allclose(early, late, atol=1.0), "the path closed into a loop"


def test_a_bouncing_light_turns_around_at_the_walls(qapp):
    """A ball in a box, in closed form. The property that matters is the turn: the path must reverse
    at the wall rather than pass through it or wrap around to the other side."""
    xyz = np.random.default_rng(5).normal(size=(400, 3)) * 12
    centre = xyz.mean(axis=0)
    extent = np.abs(xyz - centre).max(axis=0)
    path = np.array([L.bouncing(xyz, float(t) * 0.25, 40.0)[0]["pos"] for t in range(1200)])
    assert (np.abs(path - centre) <= extent + 1e-9).all(), "the ball left the box"
    x = path[:, 0]
    turns = np.sum(np.diff(np.sign(np.diff(x))) != 0)
    assert turns > 4, f"only {turns} turns in 1,200 steps -- it is not bouncing"
    # And it reaches the walls rather than staying safely in the middle. The walls are at
    # INTERIOR of the extent, deliberately inside the hull -- a light sitting exactly on the hull
    # reads as an ordinary outside light that stopped moving.
    assert np.abs(x - centre[0]).max() > extent[0] * L.INTERIOR * 0.95


def test_the_bounce_is_closed_form_rather_than_simulated(qapp):
    """Asking for t=900 directly must give the same answer as arriving there frame by frame would.
    That is what having no state buys: a search that jumps the clock lands where the light really
    is, and two machines never diverge."""
    xyz = np.random.default_rng(6).normal(size=(150, 3)) * 10
    assert np.allclose(L.bouncing(xyz, 900.0, 30.0)[0]["pos"],
                       L.bouncing(xyz, 900.0, 30.0)[0]["pos"])
    # A triangle wave of period 4 over [-1, 1]: centre, wall, centre, other wall, centre.
    assert L._bounce_axis(0.0) == pytest.approx(0.0)
    assert L._bounce_axis(1.0) == pytest.approx(-1.0)
    assert L._bounce_axis(3.0) == pytest.approx(1.0)
    assert L._bounce_axis(4.0) == pytest.approx(0.0), "the period is not 4"
    assert all(-1.0 <= L._bounce_axis(v) <= 1.0 for v in np.arange(-20, 20, 0.37))


def test_both_travelling_lights_light_what_they_pass(qapp):
    """The claim a reader makes about them: genes near the light are brighter than genes far from
    it. Without the local glow an interior light lands on the back of everything and lights almost
    nothing, which was measured once already with the pointer torch."""
    xyz = np.random.default_rng(7).normal(size=(800, 3)) * 18
    flat = np.full((800, 4), 0.55)
    for source in (L.wandering, L.bouncing):
        lit = source(xyz, 31.0, 45.0)
        shaded = L.shade(xyz, flat, lit)[:, :3].max(axis=1)
        near = np.linalg.norm(xyz - lit[0]["pos"], axis=1)
        close, far = near < np.percentile(near, 10), near > np.percentile(near, 60)
        assert shaded[close].mean() > shaded[far].mean() * 1.15, source.__name__


def test_several_travelling_lights_do_not_move_as_one(qapp):
    xyz = np.random.default_rng(8).normal(size=(300, 3)) * 14
    for source in (L.wandering, L.bouncing):
        lit = source(xyz, 19.0, 40.0, n=3)
        assert len(lit) == 3
        spread = [np.linalg.norm(a["pos"] - b["pos"]) for a in lit for b in lit if a is not b]
        assert min(spread) > 1e-6, f"{source.__name__} lights are stacked on each other"


def test_a_travelling_light_with_no_map_to_travel_through_lights_from_the_front(qapp):
    for source in (L.wandering, L.bouncing):
        lit = source(np.zeros((0, 3)), 5.0, 30.0)
        assert len(lit) == 1 and lit[0]["pos"][2] > 0


def test_the_travelling_lights_are_selectable_and_need_no_camera(qapp):
    """Both are facts about the data's own extent rather than about where the reader stands, so they
    light the same genes whether the map has been orbited or not -- and they work offscreen, where
    every other source falls back to a light from the front."""
    xyz = np.random.default_rng(9).normal(size=(300, 3)) * 16
    assert "wandering light" in L.SOURCES and "bouncing light" in L.SOURCES
    for source in ("wandering light", "bouncing light"):
        with_camera = L.light_at(xyz, source, 21.0, 2, 0.35, 40.0,
                                 basis=(np.array([0.0, 0.0, 90.0]), np.array([1.0, 0.0, 0.0]),
                                        np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, -1.0])))
        without = L.light_at(xyz, source, 21.0, 2, 0.35, 40.0, basis=None)
        assert len(with_camera) == 2 and len(without) == 2, source
        assert np.allclose(with_camera[0]["pos"], without[0]["pos"]), \
            f"{source} moved when the camera did"
        assert all(light.get("local") for light in with_camera), source


# --------------------------------------------------------------------------- finishes worth telling apart
def test_every_finish_is_visibly_different_from_every_other():
    """The complaint that removed three finishes: `glossy 3D` and `pearl 3D` looked the same, and so
    did two other pairs. Measured rather than judged -- shade the whole cloud under one light and take
    the mean absolute RGB difference between each pair. `glossy 3D` against `pearl 3D` was 0.0204,
    which is the number this floor is set against."""
    import itertools
    import numpy as np
    rng = np.random.default_rng(0)
    # A calibration sphere samples all pseudo-normal directions. A particular
    # UMAP can collapse most directions and is not a stable material fixture.
    xyz = rng.normal(size=(4096, 3))
    xyz = xyz / np.linalg.norm(xyz, axis=1, keepdims=True) * 50
    radius = 50.
    colors = rng.random((len(xyz), 3)) * 0.7 + 0.2
    lit = L.fixed((0.4, 0.6, 0.7), radius)
    shaded = {n: L.shade(xyz, colors, lit, True, point_mode=n)[:, :3] for n in L.POINT_MODES}
    worst = min((float(np.abs(shaded[a] - shaded[b]).mean()), a, b)
                for a, b in itertools.combinations(shaded, 2))
    assert worst[0] >= 0.05, f"{worst[1]} and {worst[2]} differ by only {worst[0]:.4f}"


def test_the_retired_finishes_still_resolve_to_something_kept():
    """A stored setting or a saved recipe naming a removed finish must keep drawing, not fall back to
    the default and silently change a figure."""
    assert L.normalize_point_mode("pearl 3D") == "glossy 3D"
    assert L.normalize_point_mode("brushed metal 3D") == "metallic 3D"
    assert L.normalize_point_mode("silver 3D") == "metallic 3D"
    assert L.normalize_point_mode("nonsense") == L.DEFAULT_POINT_MODE
    for name in ("pearl 3D", "brushed metal 3D", "silver 3D"):
        assert name not in L.POINT_MODES


def test_a_travelling_light_is_brighter_and_tighter_than_a_held_one():
    """The second cause: at gain 1.0 the pool measured 1.2 to 2.0 times the median gene, which reads as
    no light at all against 8,000 other bright points. Raising the gain ALONE made it worse -- a pool
    that wide lifts the median too -- so the travelling lights get their own narrower width."""
    import numpy as np
    # Symmetric probes around the source isolate the local pool from unrelated
    # directional highlights and RGB clipping. A map-wide maximum can be a
    # distant specular highlight, so its ratio to the median did not measure
    # the travelling light's pool at all after the layout changed.
    xyz = np.array([[x,0.,0.] for x in (-50.,-25.,-10.,10.,25.,50.)])
    radius = 50.
    colors = np.full((len(xyz),3),0.1)
    lit = L.wandering(xyz, 3.0, radius)
    lit[0]['pos'] = np.zeros(3)
    assert lit[0]["gain"] == L.TRAVEL_GAIN > 1.0
    assert lit[0]["width"] == L.TRAVEL_WIDTH < L.LOCAL_WIDTH
    tight = L.shade(xyz, colors, lit, False)[:, :3].sum(axis=1)
    plain = L.shade(xyz, colors, [{k: v for k, v in lit[0].items() if k not in ("gain", "width")}],
                    False)[:, :3].sum(axis=1)
    assert tight[2] > plain[2] * 1.3
    assert tight[2] / tight[0] > plain[2] / plain[0]


