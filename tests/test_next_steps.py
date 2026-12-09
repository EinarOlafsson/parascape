"""What comes next with the thing in hand (instruction 98, WP8).

spaCR's rule, which these hold ParaScape to: an offer either works, or is shown greyed
with the reason it cannot and what would fix it. A blocked offer is never dropped --
dropping it leaves somebody with no idea the module exists.
"""
from parascape import modules as MOD
from parascape import next_steps as NS
from parascape import ports as P


def test_every_module_that_reads_a_gene_is_offered():
    """Einar: "all the modules that take 1 gene and do something should come downstream
    of the gene card module"."""
    keys = [o.module for o in NS.offers(P.GENE, "TGME49_208830", without="gene")]
    assert set(keys) == set(P.consumers_of(P.GENE)) - {"gene"}


def test_ready_offers_come_before_blocked_ones():
    offered = NS.offers(P.GENE, "TGME49_208830", without="gene")
    assert [o.ok for o in offered] == sorted((o.ok for o in offered), reverse=True)


def test_a_ready_offer_says_what_it_will_open_with():
    offer = next(o for o in NS.offers(P.GENE, "TGME49_208830", without="gene") if o.ok)
    assert "TGME49_208830" in offer.tip and offer.name in offer.tip
    assert not offer.label.endswith(NS.NOT_READY)


def test_the_row_draws_a_button_for_every_offer_and_disables_the_blocked_ones(qtbot):
    row = NS.NextSteps(P.GENE)
    qtbot.addWidget(row)
    offered = row.set_subject("TGME49_208830", without="gene")
    assert set(row.buttons) == {o.module for o in offered}
    for offer in offered:
        button = row.buttons[offer.module]
        assert button.isEnabled() is offer.ok, offer.module
        assert button.toolTip(), offer.module
    assert "TGME49_208830" in row.lead.text()


# ---------------------------------------- instruction 98, WP9: with a LIST in hand
LIST = "TGME49_208830,TGME49_223920,TGME49_214320"


def test_every_module_that_reads_a_list_is_offered():
    """Einar: "after clicking it all the moduals that come downstream of gene lists"."""
    keys = [o.module for o in NS.offers(P.GENE_LIST, LIST, without="list")]
    assert set(keys) == set(P.consumers_of(P.GENE_LIST)) - {"list"}


