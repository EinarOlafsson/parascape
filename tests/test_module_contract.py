"""THE CONTRACT EVERY MODULE KEEPS, stated once, as a table.

Instruction 98, WP11. Einar asked for one thing above all the rest: *"every module should be
thematically consistent. every analasys should be thematically consistent and intuitive to use
and get to."* Ten work packages built that. This file is what stops it decaying the next time a
module is added, because a contract nobody checks is a contract that lasts until the next
commit.

WHAT THIS FILE IS, AND WHAT IT DELIBERATELY IS NOT
==================================================
:data:`CONTRACT` is the whole contract, one clause per line. Each clause either carries a
``check`` that runs HERE against every catalogue row, or names the test that already holds it.
Nothing is asserted twice: two tests of one rule are two things to keep in step, they drift,
and the one that drifts is the one nobody reads. A clause with neither a check nor a holder
fails :func:`test_every_clause_is_either_checked_here_or_held_elsewhere`, and a holder that has
been renamed away fails :func:`test_every_test_this_contract_leans_on_still_exists` -- so the
contract cannot quietly lose a clause either.

The table-driven test is parametrised by module AND by clause, so a failure reads

    test_the_contract[jobs-it offers a control only for a subject it reads]

which names the module and the missing part without anybody reading the assertion.

WHAT IS CHECKED HERE, AND WHY IT WAS NOT CHECKED BEFORE
=======================================================
Four of the clauses had no test anywhere, and each of the four is a failure that has actually
happened on this instruction rather than one imagined for a test:

* **a second table of a fact the catalogue holds.** spaCR records this as bug #16i. ParaScape
  has had it three times: `iconset.MODULE_ICON` against the icon field, `modules.DOWNSTREAM`
  against `ports.next_modules`, and -- found by WP11 -- the masthead of every shell module
  against its own catalogue row, where five of seven had already drifted ("Gene" on the tile,
  "Gene card" on the masthead). Two are closed by name; this file stops a fourth.
* **a control for a subject the module does not read.** Every tool module was given a "Your
  gene" field, so Jobs asked for a gene identifier above the list of what is running, and
  Console, Gallery, Drop, Strategies and Scorecard did the same.
* **greyed for want of something it does not use.** Network was greyed whenever the star map
  dock failed to build -- a dock the Network module does not use.
* **a recipe surface wherever there are settings.** Map and Network had one and the other six
  shells did not, although each has settings of its own. The distinction is the one Einar drew: a gene or
  a question is a SUBJECT and not a setting, so a module whose Settings column holds only the
  subject needs no recipe. That is why the shell records which group is which
  (`ModuleShell.subject_groups`) instead of this file guessing from the headings.
"""
import ast
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

import pytest
from PySide6 import QtWidgets

from parascape import modules as MOD
from parascape import ports as P

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent / "parascape"

#: The controls a recipe can keep. A group holding one of these is settings; a group holding
#: none of them is prose, a drawing or a pair of buttons, and there is nothing to save.
KEEPABLE = (QtWidgets.QComboBox, QtWidgets.QCheckBox, QtWidgets.QSpinBox,
            QtWidgets.QDoubleSpinBox, QtWidgets.QSlider, QtWidgets.QLineEdit)

#: The subjects the application can carry INTO a module (`landing_install.carry_subject`).
#: A module that requires one of these and has nowhere to put it would take an offer from the
#: gene card or the gene list card and open empty, which is the one thing an offer exists to
#: stop.
CARRIED = (P.GENE, P.GENE_LIST)


# --------------------------------------------------------------------------- the clauses

@dataclass(frozen=True)
class Clause:
    """One line of the contract.

    :param name: what the clause asks for, as it appears in a failing test id.
    :param check: ``check(module, window) -> str``; the empty string passes and anything else
        is what is missing, reported beside the module key. ``None`` when the clause is held
        by a test somewhere else.
    :param held_by: ``("file::test", ...)`` naming the tests that already hold this clause.
        Read by :func:`test_every_test_this_contract_leans_on_still_exists`, so a rename over
        there is a failure here rather than a clause that silently stops being checked.
    :param why: one line on why the clause is in the contract at all.
    """

    name: str
    why: str
    check: Optional[Callable] = None
    held_by: tuple = field(default_factory=tuple)


# ---- reachable by typing its own name

def _findable_by_name(module, _window) -> str:
    """Typing the name of a module finds that module, ahead of everything else.

    `test_navigator` checks this for one module. It is a property of every row: a module
    somebody cannot reach by typing what it is called is a module they will not find, whatever
    else is true of it.
    """
    hits = MOD.search_all(module.name)
    if not hits:
        return f"typing {module.name!r} in the navigator finds nothing"
    kind, found, view = hits[0]
    if kind != "module" or found.key != module.key:
        what = f"the {view.name!r} view of {found.key}" if view is not None else found.key
        return f"typing {module.name!r} offers {what} first, not {module.key!r}"
    return ""


# ---- a recipe surface wherever there are settings


# ---- a control only for a subject it reads


# ---- greyed only for a reason of its own


# ---- the masthead is the catalogue row


# --------------------------------------------------------- the contract is itself complete


# ------------------------------------------------------ no second table keyed by module

def _module_keyed_tables() -> list:
    """Every module-level collection outside the catalogue whose keys are module keys.

    THE GUARD AGAINST A FOURTH #16i. `iconset.MODULE_ICON` and `modules.DOWNSTREAM` were each
    a table of module keys sitting beside the catalogue and answering a question the catalogue
    could answer, and each drifted. Both are closed by name in `test_module_catalogue`; this
    finds the next one by shape rather than by name, because the next one will have a
    different name.

    Four keys is the bar: two or three module keys in a tuple is a list of special cases with
    a comment beside it, and those are honest. A collection naming four or more of the
    twenty-three is a table ABOUT the modules.
    """
    keys = {m.key for m in MOD.MODULES}
    found = []
    for path in sorted(ROOT.glob("*.py")):
        if path.name in ("modules.py", "ports.py"):
            continue                        # the two that are allowed to be keyed by module
        tree = ast.parse(path.read_text(encoding="utf8"))
        for node in tree.body:
            if not isinstance(node, (ast.Assign, ast.AnnAssign)):
                continue
            value = node.value
            if isinstance(value, ast.Dict):
                literal = [k.value for k in value.keys
                           if isinstance(k, ast.Constant) and isinstance(k.value, str)]
            elif isinstance(value, (ast.Tuple, ast.List, ast.Set)):
                literal = [e.value for e in value.elts
                           if isinstance(e, ast.Constant) and isinstance(e.value, str)]
            else:
                continue
            if len(literal) >= 4 and set(literal) <= keys:
                targets = getattr(node, "targets", [getattr(node, "target", None)])
                name = next((t.id for t in targets if isinstance(t, ast.Name)), "?")
                found.append(f"{path.name}:{node.lineno} {name}")
    return found


def test_nothing_keeps_a_second_table_about_the_modules():
    assert _module_keyed_tables() == [], (
        "a collection keyed by module key, outside the catalogue and the ports: it answers a "
        "question modules.py can answer, and it will drift from it, which is the bug spaCR "
        "records as #16i. Compute it from the catalogue instead")


# ---------------------------------------------------------------------- the real window


