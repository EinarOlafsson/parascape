"""The edge layers as an object, with what each one is measured to be worth.

Instruction 101, item C1, and Einar's correction of 2026-11-18: the network is not co-expression
drawn as a graph. Nodes carry traits and edges carry derived relationships of many KINDS, and
co-expression is one layer among thirteen. That makes the edge layer a first-class thing rather
than a view of the map, and this module is where it lives.

WHY A WEIGHT, AND WHERE IT COMES FROM. Figure 7 measured what each layer is worth by hiding a
compartment and recovering it from a gene's neighbours in that layer alone. The result is not a
ranking for its own sake: it is what makes the union usable. Taking every layer equally lets the
biggest one decide, and the biggest, `cofitness` with 88,997 edges, is WORSE than guessing the
commonest compartment, so unioning it with the 2,842 crosslinks buries them. Weighting by the
measured worth gave 54.8 per cent against 49.1 for the same genes unweighted, fitted on half the
labelled genes and scored on the other half.

The weights are RECORDED HERE WITH THEIR PROVENANCE rather than recomputed at import: they came
from one run against one release, and a number whose origin is not written down is a number
nobody can check.
"""
from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np
import pandas as pd

#: The run these weights came from, under `results/`.
MEASURED_IN = "network_layers_2026_11_18"

#: What each layer recovers above chance, measured by hiding a compartment and reading the
#: neighbours in that layer alone. Zero means it did no better than guessing the commonest answer.
WEIGHT = {
    "comention": 0.4195, "ip_ms": 0.3545, "xlms": 0.3482, "unwritten_interaction": 0.3200,
    "comention_ft": 0.3064, "orthogroup": 0.3002, "struct": 0.2103, "domain": 0.2091,
    "coexpression": 0.0963, "structural_hole": 0.0633, "cotranslation": 0.0394,
    "cofitness": 0.0000,
}

#: Re-measurements of single layers after MEASURED_IN, with their provenance. A layer listed here keeps
#: its WEIGHT unless the re-measurement changed it, and says so.
REMEASURED = {
    "cofitness": (
        "item 135, 2026-12-11, /media/carruthers/mnt2/parascape/fitness_inference_2026_12_11 "
        "(`parascape.fitness_inference`, `recover_lift`). EINAR CHOSE v2 ON 2026-12-11: the layer is now built "
        "from the 25 genome-wide conditions, raw profiles, top 0.1 % of pairs (15,779 edges; "
        "`fitness_inference.cofitness_layer`); the seven-screen layer is rebuilt with "
        "`build_edges(settings={'cofitness_profile': 'v1_7screens'})`. Why: v2 wins on pairs MEASURED in "
        "Toxoplasma and over the whole ranking (raw vs raw, fold over a shuffle of each set's own genes: STRING "
        "measured in Toxoplasma 2.35 vs 1.67 at the top 1 % and 1.68 vs 1.34 in AUPRC, crosslinks 2.75 vs 2.21 "
        "and 1.68 vs 1.50, CORUM 1.44 vs 1.28 in AUPRC). Where v2 LOSES, at the top 1 % of pairs "
        "(fold over the same shuffle, v2 raw vs v1 raw): CORUM copied by orthology 1.93 vs 2.03, KEGG same "
        "pathway (orthology) 1.66 vs 1.81, IP-MS bait-prey 2.09 vs 2.77; on the rule fixed before the run "
        "(CORUM+KEGG top 1 %) v1 whitened scored 0.94 log2 against 0.84. Worth for compartment: v1 -0.025, "
        "v2 -0.034 (accuracy 29.4 % against 32.7 % for the commonest compartment), so WEIGHT stays 0; "
        "complex -0.029, KEGG pathway +0.017."),
}

#: Built FROM the compartment labels, so it must never be used to recover a compartment.
CIRCULAR_FOR = {"compartment": ("compartment", "compartment_best", "lopit_map", "lopit_unified")}


@dataclass(frozen=True)
class Layer:
    """One kind of relationship between genes."""

    name: str
    edges: int
    weight: float

    @property
    def carries_information(self) -> bool:
        """Whether it recovered anything above guessing the commonest answer."""
        return self.weight > 0


def load(cache: str) -> dict:
    """Every edge layer of the parasite graph, as name -> (gene index a, gene index b, weight)."""
    store = np.load(os.path.join(cache, "graph.npz"), allow_pickle=True)
    names = sorted({k.rsplit("__", 1)[0] for k in store.files if "__" in k})
    return {n: (store[f"{n}__a"], store[f"{n}__b"], store[f"{n}__w"]) for n in names}


def layers(cache: str) -> list:
    """The layers with their size and their measured worth, worth first."""
    out = [Layer(name, int(len(a)), WEIGHT.get(name, 0.0))
           for name, (a, _b, _w) in load(cache).items()]
    return sorted(out, key=lambda layer: (-layer.weight, -layer.edges))


def usable_for(target: str, cache: str) -> list:
    """The layers that may be used to recover `target`, excluding any built from it.

    A layer that joins genes BECAUSE they share the label being recovered returns the label from
    itself. Figure 7 reported a perfect score from exactly that before the layer was excluded, and
    it is the one mistake here that looks like the best result.
    """
    banned = {name for name, built_from in CIRCULAR_FOR.items() if target in built_from}
    return [layer for layer in layers(cache) if layer.name not in banned]


def recover_lift(a, b, labels, known, n_genes: int) -> dict:
    """What one layer is worth for one label: hide each labelled gene's label, vote it back from its labelled
    neighbours in this layer alone, and report the accuracy minus guessing the commonest label.

    The measurement behind `WEIGHT` (`scripts/build_network_layers.recover`), as a function so a rebuilt
    layer is scored exactly as the shipped ones were."""
    from collections import Counter
    labels = np.asarray(labels, object)
    known = np.asarray(known, bool)
    nb = [[] for _ in range(n_genes)]
    for i, j in zip(a, b):
        nb[int(i)].append(int(j))
        nb[int(j)].append(int(i))
    right = answered = 0
    for i in np.flatnonzero(known):
        votes = [labels[j] for j in nb[i] if known[j] and j != i]
        if votes:
            answered += 1
            right += int(Counter(votes).most_common(1)[0][0] == labels[i])
    baseline = float(pd.Series(labels[known]).value_counts(normalize=True).max()) if known.any() else np.nan
    acc = right / answered if answered else float("nan")
    return {"edges": int(len(a)), "reached": int(sum(1 for i in np.flatnonzero(known) if nb[i])),
            "answered": answered, "right": right, "accuracy": acc, "baseline": baseline,
            "lift": acc - baseline if answered else float("nan")}


def weighted_vote(adjacency: dict, labels, known, gene: int) -> str:
    """The label a gene's neighbours give it, each layer weighted by what it is worth.

    :param adjacency: layer name -> a list of neighbour arrays, one per gene.
    :param labels: one label per gene; only those where `known` is true are read.
    :returns: the winning label, or "" when no weighted layer reaches a labelled neighbour.
    """
    tally: dict = {}
    for name, neighbours in adjacency.items():
        weight = WEIGHT.get(name, 0.0)
        if weight <= 0:
            continue
        for other in neighbours[gene]:
            if other != gene and known[other]:
                tally[labels[other]] = tally.get(labels[other], 0.0) + weight
    if not tally:
        return ""
    return max(tally.items(), key=lambda kv: kv[1])[0]
