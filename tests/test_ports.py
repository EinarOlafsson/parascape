"""The declared subjects: the graph, the readiness answers, and the purity rule.

These exist because everything else in the interface restructure is computed
from `parascape/ports.py`. The navigator offers the modules downstream of a
gene, the tree walks the same graph, and a greyed tile carries the reason this
module produced. A wrong declaration here is not a wrong declaration in one
place; it is a wrong answer everywhere, and none of the places it goes wrong in
would obviously look wrong.

The purity test at the foot is the one that is easy to lose: `ports` is
imported by the module catalogue, and the module catalogue is imported while
the application is starting. The day somebody adds `import pandas` here for one
convenience, every launch pays for it and no test fails.
"""
import subprocess
import sys

import pytest

from parascape import ports as P


# ------------------------------------------------------------- the vocabulary

def test_every_subject_has_a_name_and_a_meaning():
    """A subject with no words for it reaches a user as a bare key."""
    for kind in P.ALL_SUBJECTS:
        assert kind in P.SUBJECT_NOTES, kind
        assert kind in P.SUBJECT_MEANINGS, kind
        assert P.SUBJECT_NOTES[kind], kind
        assert P.SUBJECT_MEANINGS[kind], kind


def test_the_short_name_of_a_subject_fits_in_a_sentence():
    """No commas and no trailing stop: these are dropped into "no X in hand"."""
    for kind, name in P.SUBJECT_NOTES.items():
        assert "," not in name, f"{kind}: {name!r} would break the sentence"
        assert not name.endswith("."), f"{kind}: {name!r}"
        assert name == name.strip()


def test_an_unknown_subject_describes_itself_rather_than_raising():
    assert P.describe_subject("no_such_subject") == "no_such_subject"
    assert P.explain_subject("no_such_subject") == "no_such_subject"


def test_every_declared_port_uses_a_subject_in_the_vocabulary():
    for key in P.known_modules():
        spec = P.module_ports(key)
        for port in spec.consumes + spec.produces:
            assert port.kind in P.ALL_SUBJECTS, f"{key}.{port.role}: {port.kind}"


def test_the_seven_subjects_einar_named_are_all_declared():
    """Instruction 98 names them: one gene, a gene list, a gene pair, a space,
    a screen, a trait, a compound. The six beyond them are additions and may be
    argued with; these seven are the requirement."""
    for kind in (P.GENE, P.GENE_LIST, P.GENE_PAIR, P.SPACE, P.SCREEN,
                 P.TRAIT, P.COMPOUND):
        assert kind in P.ALL_SUBJECTS


def test_nothing_takes_a_compound_yet_and_that_is_recorded_not_hidden():
    """A compound is in the vocabulary because Einar named it, and no module
    reads one because drug sensitivity is in ParaScape only as per-gene columns.
    If a compound module ever arrives this test is what says to update the
    docstring beside the constant rather than leave it lying."""
    assert P.consumers_of(P.COMPOUND) == ()
    assert P.producers_of(P.COMPOUND) == ()


# ------------------------------------------------------------- declarations

def test_every_module_declares_something():
    """A module with neither an input nor an output is not in the graph at all."""
    for key in P.known_modules():
        spec = P.module_ports(key)
        assert spec.consumes or spec.produces, key
        assert spec.summary, f"{key} has no summary"


def test_every_port_says_what_it_is_for():
    for key in P.known_modules():
        for port in P.module_ports(key).consumes + P.module_ports(key).produces:
            assert port.description, f"{key}.{port.role}"
            assert port.role, key


def test_roles_are_unique_inside_one_module():
    """Two ports of one kind in one module are told apart by role and nothing
    else, so a repeated role silently merges them."""
    for key in P.known_modules():
        spec = P.module_ports(key)
        roles = [p.role for p in spec.consumes + spec.produces]
        assert len(roles) == len(set(roles)), f"{key}: {roles}"


def test_module_ports_raises_on_an_unknown_key():
    with pytest.raises(P.UnknownModule):
        P.module_ports("no_such_module")


def test_registering_a_declaration_with_a_repeated_role_is_refused():
    with pytest.raises(ValueError):
        P.register_module_ports(P.ModulePorts(
            key="made_up_for_the_test",
            consumes=(P.Port(P.GENE, "same"), P.Port(P.TRAIT, "same"))))


# ------------------------------------------------------------------ the graph


def test_the_graph_functions_refuse_an_unknown_module():
    for call in (P.next_modules, P.upstream_modules, P.describe_ports):
        with pytest.raises(P.UnknownModule):
            call("no_such_module")


# ------------------------------------------------------------------ the route


def test_a_route_that_does_not_exist_is_empty_rather_than_invented():
    """Nothing produces a compound, so nothing can be routed to a module that
    would need one. Returning a plausible-looking chain would be worse."""
    P.register_module_ports(P.ModulePorts(
        key="needs_a_compound", summary="only in this test",
        consumes=(P.Port(P.COMPOUND, "compound", description="a compound"),)))
    try:
        assert P.route(P.GENE, "needs_a_compound") == ()
    finally:
        P.PORTS.pop("needs_a_compound", None)


# --------------------------------------------------------------- is it ready?


def test_a_zero_is_a_chosen_value_and_not_emptiness():
    """A trait whose value is 0 was chosen. Treating it as empty would make a
    legitimate choice look like no choice at all."""
    assert bool(P.Subject(P.TRAIT, 0))
    assert not bool(P.Subject(P.TRAIT, ""))
    assert not bool(P.Subject(P.TRAIT, []))
    assert not bool(P.Subject(P.TRAIT, None))


def test_every_problem_carries_a_fix():
    """A problem somebody cannot act on was reported to the wrong person."""
    for key in P.known_modules():
        for problem in P.check_ready(key).problems:
            assert problem.fix, f"{key}: {problem.message}"
            assert problem.message


def test_check_ready_refuses_an_unknown_module():
    with pytest.raises(P.UnknownModule):
        P.check_ready("no_such_module", P.GENE)


def test_every_module_can_be_checked_without_a_window_or_any_data():
    """A readiness answer has to cost less than the thing it protects."""
    for key in P.known_modules():
        answer = P.check_ready(key)
        assert answer.module == key
        assert isinstance(answer.ok, bool)


# ------------------------------------------------------------------ describing


def test_the_subject_listing_reads_as_a_sentence():
    assert P._listing([]) == ""
    assert P._listing(["a"]) == "a"
    assert P._listing(["a", "b"]) == "a or b"
    assert P._listing(["a", "b", "c"]) == "a, b or c"


# ----------------------------------------------------------------- the purity

def test_importing_ports_pulls_in_no_qt_and_no_scientific_stack():
    """Run in a fresh interpreter, because by the time this file runs under the
    full suite pandas and Qt are long since imported by something else and the
    check would pass whatever `ports` did.

    It matters because the module catalogue imports this, and the catalogue is
    read while the application is starting. One convenience import here is paid
    for on every launch, and nothing else would fail.
    """
    code = ("import sys, parascape.ports as P; "
            "assert P.GENE; "
            "bad = [m for m in ('PySide6', 'numpy', 'pandas', 'sklearn', 'umap', "
            "'matplotlib', 'pyqtgraph') if m in sys.modules]; "
            "print(','.join(bad))")
    done = subprocess.run([sys.executable, "-c", code],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert done.stdout.strip() == "", f"ports dragged in {done.stdout.strip()}"


def test_ports_imports_nothing_else_out_of_parascape():
    """`parascape.modules` imports THIS module, not the other way round. An
    import back the other way is a cycle, and the cycle would only show up at
    application start where it is hardest to read."""
    code = ("import sys, parascape.ports; "
            "print(','.join(sorted(m for m in sys.modules "
            "if m.startswith('parascape.') and m != 'parascape.ports')))")
    done = subprocess.run([sys.executable, "-c", code],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert done.stdout.strip() == "", f"ports imported {done.stdout.strip()}"


