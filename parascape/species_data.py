"""The built species caches and their columns, without Qt: what the old desktop window read its maps from.

MOVED, NOT WRITTEN (instruction 130). These lived at the top of ``parascape/app.py``, above the old desktop
window. The app is now the Navigator and the network page (`parascape.network_app`), and the old window was
removed (tag ``pre-network-app-2026-12-08`` holds it); the scripts that read a species cache
(`scripts/build_label_predictions.py`) need these and nothing of the window, so they are kept here, unchanged.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

from . import organisms
from . import organisms as _ORGANISMS
from . import paths

# Resolved rather than assumed. The cache used to be located as "the directory above the package",
# which is true in a source checkout and false in an installed wheel.
DATA = paths.data_dir()


EDGE_TYPES = [
    ("comention", "co-mention (33,924 abstracts)"),
    ("comention_ft", "co-mention (open-access full texts)"),
    ("orthogroup", "shared orthogroup"),
    ("coexpression", "co-expression (stage series)"),
    ("compartment", "shared compartment (hyperLOPIT)"),
    ("cofitness", "co-fitness (7 CRISPR screens)"),
    ("domain", "shared InterPro domain"),
    ("xlms", "crosslink MS — measured physical proximity"),
    ("ip_ms", "IP-MS — replicated pulldown of a tagged bait"),
    ("pulldown_reprocessed", "pull-down MS — re-processed public PRIDE pull-downs"),
    ("struct", "structural similarity (Foldseek TM ≥ 0.7)"),
    ("structural_hole", "structural hole (biology links them, literature does not)"),
    ("unwritten_interaction", "measured to bind, never written about"),
    # Host gene maps only (instruction 53.d; Einar 2026-11-30 "Measured PPI + coexpression").
    ("host_ppi", "measured protein interaction (STRING experiments + curated databases)"),
    ("host_coexpression", "co-expression (our host RNA-seq)"),
]


# Both co-mention types are attention-biased and both carry a corrected residual, so the attention toggle
# governs each of them. They are kept separate because they are different populations: every abstract in
# the field, versus only the papers a publisher deposited open access.
COMENTION = ("comention", "comention_ft")


# How many distinct values a column may have and still be offered as a filter category. Above this it
# is an identifier rather than a class -- orthogroup has 7,331 values, and a list that long is not a
# filter, it is a scrolling exercise.
MAX_CATEGORY_VALUES = 60


# Columns that are categorical by dtype but meaningless as a filter: provenance flags and internals.
CATEGORY_DENYLIST = {"gene_id", "product", "symbol", "orthogroup"}


def as_text(s):
    """A plain string Series with missing values as "".

    `.astype(str)` is not enough. Under pandas 3 a string column has dtype `str` and keeps NA through
    the cast, so the result mixes `str` with `nan`: sorting it raises TypeError, and the NaNs compare
    unequal to everything including themselves. Under pandas 2 the same cast produced the literal
    "nan". Neither is what the caller wants, so missing becomes "", which ABSENCE already treats as
    absence -- the same convention the held-out search uses.
    """
    return s.astype("object").where(s.notna(), "").astype(str)


#: Prefix marking a color source that is a kept clustering rather than a column.
RUN_PREFIX = "clustering: "


#: Prefix marking a numeric column shown as bins rather than as a ramp.
BIN_PREFIX = "binned: "


def numeric_columns(nodes) -> list[str]:
    """Every column that is a quantity worth binning, best first.

    A quantity binned behaves like a category, which is what makes it comparable with a clustering
    -- the comparison the color-by panel exists for. Identifiers and flags are left out: binning
    `gene_id` is not a question anybody has.
    """
    from pandas.api import types as pdt
    out = []
    for c in nodes.columns:
        if c in CATEGORY_DENYLIST:
            continue
        s = nodes[c]
        if not pdt.is_numeric_dtype(s) or pdt.is_bool_dtype(s):
            continue
        if s.notna().sum() < 30 or s.nunique(dropna=True) < 5:
            continue
        out.append(c)
    front = [c for c in ("fit_invitro_hff", "n_publications", "mean_plddt", "expr_tachy",
                         "expr_cyst") if c in out]
    return front + sorted(c for c in out if c not in front)


def category_columns(nodes) -> list[str]:
    """Every column that can serve as a filter class, best first.

    The compartment field used to be the only one, hardcoded, which meant the map could be filtered by
    the single worst-recovered property in it and by nothing else. Any column with a small number of
    repeated values is a legitimate way to slice the proteome, so the panel offers all of them and
    lets the user decide which question they are asking.
    """
    from pandas.api import types as pdt
    out = []
    for c in nodes.columns:
        if c in CATEGORY_DENYLIST:
            continue
        s = nodes[c]
        # Asked as "is it NOT a quantity", not as "is the dtype object". pandas 3 gives string columns
        # dtype `str` where pandas 2 gave `object`, so testing for object found nothing but the one
        # boolean column -- every filter category silently disappeared in a newer pandas while every
        # test went on passing against the older one.
        if pdt.is_numeric_dtype(s) and not pdt.is_bool_dtype(s):
            continue
        if pdt.is_datetime64_any_dtype(s) or pdt.is_timedelta64_dtype(s):
            continue
        n = s.nunique(dropna=True)
        if 2 <= n <= MAX_CATEGORY_VALUES:
            out.append(c)
    # compartment first because it is the historical default and what most users arrive looking for,
    # then the other measured classes, then everything else alphabetically.
    front = [c for c in ("compartment", "compartment_best", "cellcycle_phase",
                         "stage_enriched_derived", "lit_tier", "attention_depth") if c in out]
    return front + sorted(c for c in out if c not in front)


#: The parasite arms this window can open, and the cache each lives in. Instruction 39's rule is that
#: nothing is merged: one table per species, and anything crossing a boundary crosses through a bridge
#: that can be inspected and disbelieved. So this is a CHOICE of table, never a union -- one combined
#: node table would put two id spaces in one index and make "cluster 5 is 71% IMC" a claim about a
#: mixture of organisms.
#:
#: Until this existed, `load` opened `nodes.parquet` by name, and the entire Plasmodium arm -- node
#: table, graph, host bridge, 41 filled slots -- was data the browser could not open.
SPECIES = {space.species: {"nodes": space.nodes, "graph": space.graph, "code": space.code}
           for space in organisms.SPACES.values() if space.graph}


DEFAULT_SPECIES = organisms.get(_ORGANISMS.TOXOPLASMA).species


#: The host PROTEIN spaces (instruction 53, WP9; Einar, 2026-11-13): the human and mouse host protein tables,
#: keyed on UniProt accessions, each opened through one of its lenses (a layout that is a claim about what
#: makes two host proteins similar). Kept out of `SPECIES` because they are not parasite arms: no edge layers,
#: no calibration, no slots, and a window showing one never reopens by itself at start-up.
from .spaces import host_proteins as _HOST_PROTEINS


from .spaces import host_genes as _HOST_GENES


HOST_PROTEIN_SPECIES = {space.species: {"nodes": space.nodes, "code": space.code}
                        for space in _HOST_PROTEINS.SPACES.values()}


def _host_gene_spaces() -> dict:
    """code -> space for the host GENE spaces that carry a layout (human and mouse; rat and cat have none)."""
    from .spaces.human import HUMAN_SPACE
    from .spaces.mouse import MOUSE_SPACE
    return {s.code: s for s in (HUMAN_SPACE, MOUSE_SPACE) if s.graph}


#: The host GENE spaces (Ensembl gene ids), opened from their installed pack. Named "<species> genes" so the
#: menu never confuses them with the protein spaces of the same species.
HOST_GENE_SPECIES = {f"{space.species} genes": {"nodes": space.nodes, "graph": space.graph, "code": space.code}
                     for space in _host_gene_spaces().values()}


def species_code(name: str):
    """The space code of a window species (parasite arm, host protein or host gene space); None for none."""
    where = SPECIES.get(name) or HOST_PROTEIN_SPECIES.get(name) or HOST_GENE_SPECIES.get(name)
    return where["code"] if where else None


def host_space(name: str):
    """The declared space behind a host window species, or None for a parasite arm."""
    if name in HOST_PROTEIN_SPECIES:
        return _HOST_PROTEINS.get(HOST_PROTEIN_SPECIES[name]["code"])
    if name in HOST_GENE_SPECIES:
        return _host_gene_spaces()[HOST_GENE_SPECIES[name]["code"]]
    return None


def host_links_codes() -> tuple:
    """(protein space codes, gene space codes) that have a link table to carry a selection along."""
    from . import host_links
    return tuple(host_links.GENE_OF_PROTEIN), tuple(host_links.PROTEIN_OF_GENE)


def host_lens_module(name: str):
    """(module, space code) for the lens module behind a host window species, else (None, "").

    Both kinds of host space answer the same four questions -- which lenses exist, which were
    refused, what a lens is called, and what a layout records about itself -- so every caller that
    needs one of them asks here instead of testing which kind of space it has. The two modules keep
    the same names on purpose.
    """
    from .spaces import host_genes as _HOST_GENES
    if name in HOST_PROTEIN_SPECIES:
        return _HOST_PROTEINS, HOST_PROTEIN_SPECIES[name]["code"]
    if name in HOST_GENE_SPECIES:
        return _HOST_GENES, HOST_GENE_SPECIES[name]["code"]
    return None, ""


def _load_host_genes(code: str, lens: str = ""):
    """Node table and one lens layout of an installed host gene pack (instruction 53, route 1).

    The lens is the layout, and the layout is the claim the map makes, so it is chosen here rather
    than inherited: `tissue` or `parasite_facing`, the same two the host protein spaces offer.
    `host_genes.load` refuses a layout whose recorded table is not the table on disk.
    """
    from .spaces import host_genes as _HOST_GENES
    nodes, xyz, meta = _HOST_GENES.load(code, lens)
    return nodes, xyz, meta


def available_species() -> list:
    """The species whose cache is actually present, in menu order.

    Checked rather than assumed: a checkout that has never built the Plasmodium arm should offer one
    species, not offer two and fail on the second.
    """
    return [name for name, where in SPECIES.items()
            if os.path.exists(os.path.join(DATA, where["nodes"]))
            and os.path.exists(os.path.join(DATA, where["graph"]))]


def load(species: str = DEFAULT_SPECIES, lens: str = ""):
    """Load one species' built cache: node table, coordinates, edge layers and stored models.

    Raises with the command that builds the cache if it is absent, rather than letting pandas raise
    a file-not-found from inside a constructor, which tells the user nothing about what to do.
    A host protein space is loaded through `lens` (its default lens when empty), with no edge layers:
    none has been built for it, and drawing the parasite ones over host proteins would be meaningless.
    A host GENE space carries its own layers, measured PPI and co-expression (`host_edges`), when built.
    """
    if species in HOST_PROTEIN_SPECIES:
        nodes, xyz, _meta = _HOST_PROTEINS.load(HOST_PROTEIN_SPECIES[species]["code"], lens)
        return nodes, xyz, {}, pd.DataFrame()
    if species in HOST_GENE_SPECIES:
        code = HOST_GENE_SPECIES[species]["code"]
        nodes, xyz, _meta = _load_host_genes(code, lens)
        from . import host_edges
        return nodes, xyz, host_edges.load(code, nodes), pd.DataFrame()
    where = SPECIES.get(species) or SPECIES[DEFAULT_SPECIES]
    npz, pq = os.path.join(DATA, where["graph"]), os.path.join(DATA, where["nodes"])
    if not (os.path.exists(npz) and os.path.exists(pq)):
        raise SystemExit("No cached graph. Run:  python -m parascape.build_graph")
    nodes = pd.read_parquet(pq)
    if where["code"] == _ORGANISMS.TOXOPLASMA:
        from .structure_catalog import attach_features
        nodes = attach_features(nodes, os.path.join(DATA, "af3_features.parquet"))
    z = np.load(npz)
    if "gene_ids" in z.files and not np.array_equal(z["gene_ids"].astype(str), nodes.gene_id.astype(str)):
        raise ValueError("graph gene order does not match the node table; rebuild the graph cache")
    xyz = z["xyz"].astype(np.float32)
    edges = {}
    for k, _ in EDGE_TYPES:
        if f"{k}__a" in z.files:
            # `r` is the attention-corrected residual, and only the co-mention layers have one --
            # every other layer's weight IS its strength. The Toxoplasma builder happens to write `r`
            # for all of them, so indexing it unconditionally worked there and raised KeyError on the
            # first graph built by anything else, which is what the Plasmodium arm is.
            edges[k] = {"a": z[f"{k}__a"], "b": z[f"{k}__b"], "w": z[f"{k}__w"],
                        "r": z[f"{k}__r"] if f"{k}__r" in z.files else z[f"{k}__w"]}
    # Optional: the crosslink model table, which says how a measured interaction is thought to happen.
    mp = os.path.join(DATA, "crosslink_models.parquet")
    models = pd.read_parquet(mp) if os.path.exists(mp) else pd.DataFrame()
    return nodes, xyz, edges, models

