"""The Navigator: one field over the animated field, answering with anything.

Each test below pins something that went wrong while building it, found by
rendering the page rather than reading the code.
"""
import pytest
from PySide6 import QtCore

from parascape import modules as MOD
from parascape import navigator as NV

GENES = [("TGME49_208830", "dense granule protein GRA16"),
         ("TGME49_223920", "rhoptry neck protein RON3"),
         ("TGME49_214320", "facilitative glucose transporter GT1")]


@pytest.fixture(autouse=True)
def _animation_on_by_default(monkeypatch):
    """These tests are about the animation, so they keep its shipped default even where CI turns it off."""
    monkeypatch.delenv("PARASCAPE_AMBIENT_DEFAULT", raising=False)

@pytest.fixture
def index():
    from parascape import help_index as HI
    return HI.static_entries()


# ------------------------------------------------------------------ the ranking


def test_questions_are_still_searchable(index):
    """Dropping the old Gene/List/Label cards first dropped the question cards with
    them, and "glucose" stopped finding the glucose question."""
    kinds = [s.kind for s in NV.suggestions("glucose", index=index)]
    assert "question" in kinds


def test_methods_and_datasets_come_from_the_same_ranking(index):
    kinds = {s.key if s.kind == "group" else s.kind
             for s in NV.suggestions("conformal", index=index)}
    assert "strategy" in kinds


def test_map_gives_a_handful_of_cards_not_two_dozen(index):
    """Einar: "there are way too many options when I type map"."""
    cards = NV.suggestions("map", genes=GENES, index=index)
    assert len(cards) <= 8, [c.title for c in cards]
    assert not any(c.kind == "panel" and c.title.lower() == "map" for c in cards), \
        "a panel repeating the module's name"
    groups = [c for c in cards if c.kind == "group"]
    assert groups and all(len(g.items) > 1 for g in groups)
    # Nothing but modules that only mention maps, and the panel named like the module,
    # is dropped: every other result is a card or inside one.
    everything = [s for s in NV.all_matches("map", genes=GENES, index=index)
                  if s.kind != "module" and not (s.kind == "panel" and s.title.lower() == "map")]
    inside = sum(len(g.items) for g in groups) + sum(1 for c in cards
                                                     if c.kind not in ("group", "module"))
    assert inside == len(everything), "grouping lost results"


def test_the_old_node_cards_do_not_come_back(index):
    """The modules replaced Gene/List/Label as the front door."""
    for s in NV.suggestions("map", index=index):
        assert not (s.kind == "gene" and s.title == "Map"), "the old Gene ▸ Map card resurfaced"


def test_an_empty_query_suggests_nothing():
    assert NV.suggestions("") == [] and NV.suggestions("   ") == []


def test_a_broken_index_does_not_break_the_field():
    def boom():
        raise RuntimeError("index unavailable")
    assert [s.kind for s in NV.suggestions("map", index=boom)][:1] == ["module"]


# ---------------------------------------------------------------- card text


def test_a_dataset_subtitle_drops_its_breadcrumb():
    """On a two-line card the slot-tree path used both lines and said nothing."""
    raw = "Slot tree ▸ Tg ▸ relational measurements ▸ host effect — host effect human K562; invasion"
    assert NV._subtitle(raw).startswith("host effect human K562")


def test_a_plain_subtitle_is_left_alone():
    assert NV._subtitle("facilitative glucose transporter GT1") == "facilitative glucose transporter GT1"


def test_clip_shortens_at_a_word_with_an_ellipsis():
    out = NV._clip("one two three four five six seven", 14)
    assert out.endswith("…") and len(out) <= 15 and " " not in out[-2:]


# --------------------------------------------------------------------- widget


@pytest.fixture
def page(qtbot, index):
    widget = NV.NavigatorPage(genes=GENES, index=index)
    qtbot.addWidget(widget)
    widget.resize(1200, 800)
    widget.show()
    return widget


def type_and_wait(page, qtbot, text):
    page.field.setText(text)
    page.refresh()


def test_typing_alone_shows_nothing_until_return(page, qtbot):
    """Einar: "when I type things in the navigator they instantly appear, they should wait
    until I hit enter"."""
    page.field.setText("rhoptry")
    page._edited("rhoptry")
    qtbot.wait(300)
    assert page._cards == [], "cards appeared before Return"
    assert "Return" in page.feedback.text()


def test_back_leaves_the_network_for_the_results(page, qtbot):
    type_and_wait(page, qtbot, "map")
    page._cards[0].click()
    page.back.click()
    assert page._path == [] and page.field.isVisible() and page._cards


def test_a_group_opens_to_its_members_and_back_returns(page, qtbot):
    type_and_wait(page, qtbot, "map")
    group = next(c for c in page._cards if c.suggestion.kind == "group")
    n = len(group.suggestion.items)
    group.click()
    assert len(page._cards) == n and page.back.isVisible()
    page.back.click()
    assert any(c.suggestion.kind == "group" for c in page._cards)


def test_reset_empties_everything(page, qtbot):
    """Einar: "navigator should be reset every time I go back to it"."""
    type_and_wait(page, qtbot, "map")
    page._cards[0].click()
    page.reset()
    assert page.field.text() == "" and page._cards == [] and page._path == []
    assert page.field.isVisible() and not page.back.isVisible()


def test_every_downstream_module_exists():
    """What follows a module is computed from the declared subjects now, so this is
    really a check that the two tables have not drifted: every key the graph answers
    with is a module the navigator can draw a card for."""
    from parascape import modules as MOD
    keys = {m.key for m in MOD.MODULES}
    for module in MOD.MODULES:
        following = MOD.downstream(module.key)
        assert set(following) <= keys, (module.key, set(following) - keys)
        assert module.key not in following, f"{module.key} follows itself"
        assert len(set(following)) == len(following), module.key


def test_every_card_icon_exists(index):
    """A missing PNG would draw an empty square, silently."""
    import os
    from parascape import modules as MOD
    for m in MOD.MODULES:
        assert os.path.isfile(NV.icon_path(NV.Suggestion("module", m.key, m.name))), m.key
    for kind in ("gene", "dataset", "question", "strategy", "guide", "panel"):
        assert os.path.isfile(NV.icon_path(NV.Suggestion(kind, "x", "x"))), kind


def test_nothing_found_says_so(page, qtbot):
    type_and_wait(page, qtbot, "zzqxnotathing")
    assert not page._cards and "Nothing here matches" in page.feedback.text()


def test_the_ai_symbol_is_a_switch_that_is_off_until_clicked(page):
    """As in spaCR: a ring whose dot is drawn only while the assistant is on."""
    assert page.ai_button.isCheckable() and not page.ai_button.isChecked()
    assert "off" in page.ai_button.toolTip()


def test_a_search_with_no_answer_offers_the_assistant_instead_of_asking_it(page, qtbot):
    """With the assistant off nothing is sent anywhere, and the page says how to turn it on."""
    type_and_wait(page, qtbot, "zzqxnotathing")
    assert page._ai_worker is None
    assert "ring" in page.feedback.text()


def test_with_the_assistant_on_a_search_with_no_answer_is_answered_below(page, qtbot, monkeypatch):
    """The answer is streamed into the details panel, the ring shows it is busy, then settles."""
    from parascape import chat
    monkeypatch.setattr(chat, "stream", lambda *a, **k: iter(["The ", "answer ", "is 42."]))
    page._ai_provider = "parascape"
    page.ai_button.setChecked(True)
    page.field.setText("zzqxnotathing")
    page.refresh()
    assert page.ai_button.busy
    qtbot.waitUntil(lambda: not page.ai_button.busy, timeout=5000)
    assert "The answer is 42." in page.details.toPlainText()


def test_turning_the_assistant_off_cancels_an_answer_in_progress(page, qtbot, monkeypatch):
    import threading
    from parascape import chat
    release = threading.Event()

    def slow(*a, **k):
        release.wait(5)
        yield "late"
    monkeypatch.setattr(chat, "stream", slow)
    page._ai_provider = "parascape"
    page.ai_button.setChecked(True)
    page.ask_ai("anything")
    assert page.ai_button.busy
    page.ai_button.setChecked(False)
    page._toggle_ai(False)
    release.set()
    assert not page.ai_button.busy and page._ai_worker is None
    qtbot.waitUntil(lambda: not page._ai_retired, timeout=5000)


def test_the_first_click_with_no_provider_asks_which_one(page, monkeypatch):
    """Not guessing a provider: choosing is also when a person agrees to what is shared."""
    asked = []
    monkeypatch.setattr(page, "choose_provider", lambda *a, **k: asked.append(True) or "")
    page._ai_provider = ""
    page.ai_button.setChecked(True)
    page._toggle_ai(True)
    assert asked and not page.ai_button.isChecked()


def test_the_provider_sets_the_colour_of_the_dot(page):
    from parascape.ai_button import PROVIDER_COLORS
    for name, colour in PROVIDER_COLORS.items():
        page.ai_button.set_provider(name)
        assert page.ai_button.color().name().upper() == colour.upper()


def test_typing_pulses_the_dot_without_sending_anything(page, qtbot):
    page.ai_button.setChecked(True)
    page._ai_provider = "parascape"
    page.field.textEdited.emit("g")
    assert page.ai_button._pulse > 0 and page._ai_worker is None


def test_escape_clears_the_field(page, qtbot):
    page.field.setText("rhoptry")
    qtbot.keyClick(page.field, QtCore.Qt.Key.Key_Escape)
    assert page.field.text() == ""


# --------------------------------------------------------------------- landing


@pytest.fixture
def landing(qtbot, index, tmp_path, monkeypatch):
    from parascape.backdrops import _compat as AC
    path = str(tmp_path / "ambient.ini")
    monkeypatch.setattr(AC, "_settings",
                        lambda: QtCore.QSettings(path, QtCore.QSettings.Format.IniFormat))
    from parascape.landing import Landing
    widget = Landing(genes=GENES, index=index)
    qtbot.addWidget(widget)
    return widget


def test_the_landing_opens_on_the_navigator(landing):
    assert landing.page == "Navigator"


def test_the_switch_reaches_the_modules(landing):
    landing.show_page("Modules")
    assert landing.page == "Modules" and landing.stack.currentWidget() is landing.home


def test_one_backdrop_serves_both_pages(landing):
    """Installing one per page would restart the animation on every switch and run
    two timers for one picture."""
    assert landing.animated
    assert landing.home.animated is False, "the tiles page must not install its own"
    before = landing._ambient
    landing.show_page("Modules")
    landing.show_page("Navigator")
    assert landing._ambient is before


def test_the_theme_can_be_changed_live(landing):
    from parascape.backdrops import engines as E
    landing.set_theme("blobs")
    assert landing.animated
    landing.set_theme(E.NO_ANIMATION)
    assert not landing.animated
    # And the page paints its own colour again. Left transparent with no backdrop
    # behind it, it would show through to whatever is underneath.
    assert landing.property("ambient") == "off"
    assert landing.home.property("ambient") == "off"
    assert not landing.stack.testAttribute(QtCore.Qt.WidgetAttribute.WA_TranslucentBackground)


# ------------------------------- instruction 98, WP9: a typed LIST of genes
LIST_TEXT = "TGME49_208830, TGME49_223920, TGME49_214320"


def test_several_identifiers_that_name_genes_are_read_as_a_list():
    """What makes something a list is that it names SEVERAL genes. One is a search, and
    three words that name none stay a search too."""
    assert NV.genes_in_text(LIST_TEXT, GENES) == [g for g, _ in GENES]
    assert NV.genes_in_text("TGME49_208830", GENES) == []
    assert NV.genes_in_text("rhoptry neck protein", GENES) == []


def test_a_pasted_list_is_recognised_however_it_was_typed():
    for text in ("TGME49_208830 TGME49_223920", "TGME49_208830\nTGME49_223920",
                 "tgme49_208830;TGME49_223920"):
        assert len(NV.genes_in_text(text, GENES)) == 2, text
    # Spelled as the table spells them, never as they were typed.
    assert NV.genes_in_text("tgme49_208830, tgme49_223920", GENES) == \
        ["TGME49_208830", "TGME49_223920"]


def test_a_list_is_said_as_a_count_never_as_its_accessions():
    """A gene is its own name; a list of forty is "40 genes"."""
    from parascape import ports as P
    assert NV.subject_words(P.GENE, "TGME49_208830") == "TGME49_208830"
    assert NV.subject_words(P.GENE_LIST, LIST_TEXT) == "3 genes"
    assert NV.subject_words(P.GENE_LIST, "") == ""


# ----------------------------------------------------- what the search ranks on (WP4)
# Einar: "the navigator should have a search bar like spacr". Typing a gene and a gene
# list already worked; what WP4 added is module names, view names, what a module DOES,
# and the words a parasitologist would use rather than the internal name. The bands are
# declared in `modules.py` beside the reason for the order between them.


def test_every_declared_view_can_be_found_by_typing_its_name():
    for module, view in MOD.views():
        found = [s for s in NV.all_matches(view.name, index=None)
                 if s.kind == "view" and s.key == view.name]
        assert found, view.name
        assert found[0].owner == module.key


def test_a_view_that_matched_is_never_silently_dropped(index):
    """Only four cards sit at the top. A view that does not win one of them falls into
    the groups below rather than being lost, which is what "grouping lost results"
    checks for the other kinds."""
    cards = NV.suggestions("expression", genes=GENES, index=index)
    reachable = set()
    for card in cards:
        reachable |= ({(card.kind, card.key)} if card.kind != "group"
                      else {(m.kind, m.key) for m in card.items})
    for s in NV.all_matches("expression", genes=GENES, index=index):
        if s.kind == "view":
            assert ("view", s.key) in reachable, s.key


def test_a_search_with_matches_shows_cards_and_never_asks_the_assistant(page, qtbot,
                                                                       monkeypatch):
    """Deliberately different from spaCR and recorded as such: only a search with NO
    match goes to the assistant."""
    asked = []
    monkeypatch.setattr(page, "ask_ai", lambda text: asked.append(text))
    page.ai_button.setChecked(True)
    type_and_wait(page, qtbot, "interactome")
    assert page._cards and not asked
    type_and_wait(page, qtbot, "zzzzzznothinghere")
    assert not page._cards and asked == ["zzzzzznothinghere"]




def test_a_gene_offers_only_modules_that_are_registered(monkeypatch):
    """Typing a gene must not offer a module that has been removed.

    The network-app change of 2026-12-08 left `modules.MODULES` holding tg_network and
    pf_network alone, while `module_offers_for_genes` still asked for "gene" by name. Every
    gene typed into the Navigator then raised KeyError("no module 'gene'") out of
    `modules.get` and the search returned nothing at all (reported 2026-12-14).
    """
    from parascape import modules as MOD
    from parascape import navigator as NV
    offers = NV.module_offers_for_genes([NV.Suggestion("gene", "TGME49_225160", "ROP18", "", "")])
    have = {m.key for m in MOD.MODULES}
    assert offers, "a matched gene should still offer the modules that do exist"
    assert all(o.key in have for o in offers)

    # and with a registry reduced to one module, the offers shrink instead of raising
    monkeypatch.setattr(MOD, "MODULES", tuple(m for m in MOD.MODULES if m.key == "tg_network"))
    few = NV.module_offers_for_genes([NV.Suggestion("gene", "TGME49_225160", "ROP18", "", "")])
    assert [o.key for o in few] == ["tg_network"]
