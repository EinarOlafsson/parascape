"""Data for the FIRST Plasmodium falciparum 3D7 network page of the ParaScape site (instruction 109).

Einar, 2026-12-04: "Have you made the plasmodium web page resource with the current data we already
have?" This writes the P. falciparum page's data in the SAME formats the T. gondii network page reads
(`scripts/build_network_site_data.py`, `scripts/build_network_browser_data.py`,
`scripts/site/build_site_inference.py`), from the data that already exists:

  data-2026-11-18-slots/pf_nodes.parquet   5,720 Pf3D7 genes x 168 columns
  data-2026-11-18-slots/pf_graph.npz       the packaged 3-D layout and the edge layers
  data-2026-11-18-slots/plasmodb_identity.tsv   gene names

Written under --out (the site's protected/parascape-network-pf/assets):

  sealed/nodes.json.gz          gene table, columnar: ids, names, products, two maps, the default
                                cluster, and the gene-card fields (each one named column, never an
                                inference; missing stays null so the page says "not measured")
  sealed/network.json.gz        per gene its scored links with the per-layer breakdown (same scoring
                                as build_network_browser_data.py: per-layer rank, summed over the
                                layers that say two genes act together)
  sealed/labels.json            labels honestly derivable from existing columns, with sources
  sealed/clusterings/           cluster_all (the documented ParaScape clustering of all information)
                                at three resolutions; the page infers labels from them with
                                parascape/web/site_inference.js
  sealed/profile_knn.json.gz    each gene's 10 most similar integrated profiles (cosine, cluster_all's
                                whitened embedding)
  sealed/site_inference.js, sealed/gene_set_search.js   copies of parascape/web (the tested JS)

**The maps.** The default is the packaged layout of pf_graph.npz (UMAP, 3 components, recipe
`balanced-display` in its layout_metadata), shown on its first two principal axes -- a rotation of
that layout, nothing refitted. The alternative refits the SAME recipe with two components
(`embedding.embed`), because a 3-D layout seen flat lets clusters overlap.

**Edges.** Layers that say two genes act together are scored (co-expression, co-translation, IP-MS,
crosslinking MS, co-mention); layers that say two genes RESEMBLE each other (shared domain, same
orthogroup, and here `struct`, which for P. falciparum is TM-align similarity of AlphaFold models,
`plasmodium.structure_similarity`) are kept in the breakdown and never scored.

**Labels.** Only what a column already says: the schizont hyperLOPIT niche (Chisholm et al. 2026),
ExportPred tier, P. berghei PlasmoGEM blood-stage phenotype carried by the screen's own ortholog
column, signal peptide, transmembrane helices, EC class, and the stage call derived from the Su
seven-stage expression. No piggyBac class is made: Zhang et al. 2018 give scores (MIS, MFS), shown as
numbers and as a map colour, not a cut invented here.

**Clustering.** `cluster_all.cluster_all` with its defaults (Leiden CPM, 15 neighbours, 5-seed
consensus), no extra views (no protein-language or 3Di files exist for P. falciparum yet) and the
table's published expression columns. The columns the labels are read from are excluded so a label
is never its own input: lopit_pf_svm_score, the P. berghei transfer columns and n_tm.

    python -I scripts/plasmodium/build_pf_site_data.py --out SITE/protected/parascape-network-pf/assets
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from parascape import cluster_all as CA  # noqa: E402
from parascape import embedding as EMB  # noqa: E402
from parascape import site_inference as SI  # noqa: E402
from scripts.site import build_site_inference as BSI  # noqa: E402

DATA = "/media/carruthers/mnt1/parascape_data/data-2026-11-18-slots"
NODES = os.path.join(DATA, "pf_nodes.parquet")
GRAPH = os.path.join(DATA, "pf_graph.npz")
IDENTITY = os.path.join(DATA, "plasmodb_identity.tsv")

#: Same split as scripts/build_network_browser_data.py; `struct` is resemblance for P. falciparum.
STRONG = ("xlms", "ip_ms", "coexpression", "cotranslation", "comention")
WEAK = ("domain", "orthogroup", "struct")
LITERATURE = ("comention",)
LAYER_LABEL = {"xlms": "crosslinking MS", "ip_ms": "IP-MS", "coexpression": "co-expression",
               "cotranslation": "co-translation", "comention": "co-mentioned in papers",
               "domain": "shared domain", "orthogroup": "same orthogroup",
               "struct": "similar predicted structure (TM-align)"}

#: column -> (short key, kind) for the gene card.
FIELDS = {
    "length": ("len", "int"), "has_signal_peptide": ("sp", "bool"), "n_tm": ("ntm", "int"),
    "export_pred_tier": ("ex", "int"), "lopit_pf_location": ("lopit", "str"),
    "lopit_pf_svm_score": ("lps", "f2"), "interpro_ids": ("ipr", "str"), "ec_number": ("ec", "str"),
    "mean_plddt": ("pl", "f1"), "plddt_fraction_confident": ("plc", "f2"), "plddt_fraction_very_high": ("plv", "f2"),
    "alphafold_accession": ("af", "str"),
    "piggybac_mis": ("mis", "f2"), "piggybac_mfs": ("mfs", "f2"),
    "pb_transferred_phenotype": ("pbp", "str"), "pb_transferred_growth_rate": ("pbg", "f2"),
    "expr_ring": ("er", "l2"), "expr_early_trophozoite": ("eet", "l2"), "expr_late_trophozoite": ("elt", "l2"),
    "expr_schizont": ("esz", "l2"), "expr_gametocyte_ii": ("eg2", "l2"), "expr_gametocyte_v": ("eg5", "l2"),
    "expr_ookinete": ("eok", "l2"),
    "polysomal_ring": ("pr", "l2"), "polysomal_trophozoite": ("pt", "l2"), "polysomal_schizont": ("ps", "l2"),
    "steady_state_ring": ("sr", "l2"), "steady_state_trophozoite": ("st", "l2"), "steady_state_schizont": ("ss", "l2"),
    "snp_nonsynonymous": ("snn", "int"), "snp_synonymous": ("sns", "int"), "dnds_plasmodium": ("dnd", "f2"),
    "orthogroup": ("og", "str"),
}

ZHANG = {"name": "piggyBac saturation mutagenesis of P. falciparum NF54",
         "citation": "Zhang M et al., Uncovering the essential genes of the human malaria parasite Plasmodium "
                     "falciparum by saturation mutagenesis. Science 2018;360:eaap7847", "pmid": "29724925", "url": ""}
SU = "Su seven-stage RNA-seq as served by PlasmoDB (the report does not state the normalisation); bars are log2(value + 1)"

#: The gene card, read by the page section by section (kinds: int, yesno, text, num, export, ipr, bars).
CARD = [
    {"h": "General", "rows": [
        ["Length", "len", "int", " aa"], ["Signal peptide", "sp", "yesno", " (PlasmoDB)"],
        ["Transmembrane helices", "ntm", "int", " (PlasmoDB, TMHMM)"],
        ["Export (ExportPred)", "ex", "export", ""],
        ["hyperLOPIT niche", "lopit", "text", " (schizont, Chisholm et al. 2026)"],
        ["SVM score", "lps", "num", ""],
        ["EC number", "ec", "text", ""], ["Domains (InterPro)", "ipr", "ipr", ""],
        ["Orthogroup (OrthoMCL)", "og", "text", ""]]},
    {"h": "Essentiality", "rows": [
        ["piggyBac MIS", "mis", "num", " (0 to 1; low = resists disruption)"],
        ["piggyBac MFS", "mfs", "num", " (low = fitness cost)"],
        ["P. berghei phenotype", "pbp", "text", " (PlasmoGEM, by the screen's ortholog)"],
        ["P. berghei growth rate", "pbg", "num", " (relative)"]],
     "note": "piggyBac scores: Zhang et al., Science 2018 (blood stage, in culture). P. berghei: Bushell et al., Cell 2017 (barcoded knockouts in mice)."},
    {"h": "Expression", "bars": [["Ring", "er"], ["Early trophozoite", "eet"], ["Late trophozoite", "elt"],
                                 ["Schizont", "esz"], ["Gametocyte II", "eg2"], ["Gametocyte V", "eg5"],
                                 ["Ookinete", "eok"]], "max": 12, "note": SU + "."},
    {"h": "Translation", "bars": [["Polysomal, ring", "pr"], ["Polysomal, trophozoite", "pt"], ["Polysomal, schizont", "ps"],
                                  ["Steady state, ring", "sr"], ["Steady state, trophozoite", "st"],
                                  ["Steady state, schizont", "ss"]], "max": 12,
     "note": "Polysomal (on ribosomes) and steady-state mRNA from the same experiment, as served by PlasmoDB; log2(value + 1)."},
    {"h": "Variation", "rows": [["Non-synonymous SNPs", "snn", "int", ""], ["Synonymous SNPs", "sns", "int", ""],
                                ["dN/dS across Plasmodium", "dnd", "num", ""]],
     "note": "SNP counts across the sequenced strains in PlasmoDB."},
]

EXPORT_TIER = {0: "not exported (ExportPred score below 1)", 1: "score 1 to 5", 2: "score 5 to 10",
               3: "exported (score 10 or more, the default)"}


def _clean(v, kind):
    if v is None or (isinstance(v, float) and not np.isfinite(v)) or (v is pd.NA):
        return None
    try:
        if pd.isna(v):
            return None
    except (TypeError, ValueError):
        pass
    if kind == "int":
        return int(v)
    if kind == "bool":
        return 1 if bool(v) else 0
    if kind == "f2":
        return round(float(v), 2)
    if kind == "f1":
        return round(float(v), 1)
    if kind == "l2":
        return round(float(np.log2(float(v) + 1.0)), 2) if float(v) >= 0 else None
    s = str(v).strip()
    return s if s and s.lower() not in ("nan", "none") else None


def _pca2(xyz: np.ndarray) -> np.ndarray:
    """The layout on its own first two principal axes: a rotation, nothing refitted."""
    c = xyz - xyz.mean(axis=0)
    _u, _s, vt = np.linalg.svd(c, full_matrices=False)
    return c @ vt[:2].T


def maps(nodes: pd.DataFrame, g) -> tuple:
    xyz = np.asarray(g["xyz"], float)
    meta = json.loads(str(g["layout_metadata"]))
    a = _pca2(xyz)
    spec = EMB.EmbeddingSpec.from_dict({**meta["recipe"], "n_components": 2})
    Y, _names, rows, X = EMB.embed(nodes, spec, log=print, return_matrix=True)[:4]
    import hashlib
    same = hashlib.sha256(np.ascontiguousarray(X).tobytes()).hexdigest() == meta.get("matrix_sha256")
    print(f"refit matrix identical to the packaged layout's: {same}")
    b = np.full((len(nodes), 2), np.nan)
    b[np.asarray(rows)] = np.asarray(Y)[:, :2]
    return a, b, meta, same


def labels(nodes: pd.DataFrame) -> tuple:
    """(rows for labels.json, {name: values}) -- only what existing columns already say."""
    protein = nodes["length"].notna()
    out, values = [], {}

    def add(name, short, route, evidence, v, sources, display=None):
        v = np.asarray(v, dtype=object)
        r = SI.infer_label(np.zeros(len(v), int) - 1, v)
        values[name] = v
        out.append({"name": name, "short": short, "route": route, "evidence": evidence, "values": r["values"],
                    "display": [display.get(x, x) if display else x for x in r["values"]],
                    "known": r["known"].tolist(), "sources": sources})

    lop = nodes["lopit_pf_location"].where(nodes["lopit_pf_location"].notna(), None)
    add("hyperLOPIT niche (P. falciparum schizont)", "hyperLOPIT niche · measured", "measured", "observed",
        lop.to_numpy(object),
        [{"name": "Spatial proteome of the P. falciparum schizont (hyperLOPIT, 24 niches)",
          "citation": "Chisholm SA et al., Nat Commun 2026;17:6192", "pmid": "42218142", "url": ""}])
    tier = nodes["export_pred_tier"].map(lambda t: EXPORT_TIER.get(int(t)) if pd.notna(t) else None).where(protein, None)
    add("export to the erythrocyte (ExportPred)", "Export to the red cell · protein sequence (ExportPred)",
        "protein sequence", "predicted from the signal sequence and PEXEL motif", tier.to_numpy(object),
        [{"name": "ExportPred, as served by PlasmoDB (searched at score 1, 5 and 10)",
          "citation": "Sargeant TJ et al., Lineage-specific expansion of proteins exported to erythrocytes in "
                      "malaria parasites. Genome Biol 2006;7:R12", "pmid": "16507167", "url": ""}])
    pb = nodes["pb_transferred_phenotype"].where(nodes["pb_transferred_phenotype"].notna(), None)
    pb = pb.map(lambda x: None if x is None or str(x) == "Insufficient data" else x)
    add("blood-stage essentiality (P. berghei, copied by orthology)",
        "Blood-stage essentiality · copied via the screen's ortholog (PlasmoGEM)", "protein sequence",
        "copied by orthology", pb.to_numpy(object),
        [{"name": "PlasmoGEM barcoded knockouts of P. berghei, carried to P. falciparum by the screen's own ortholog column",
          "citation": "Bushell E et al., Functional profiling of a Plasmodium genome reveals an abundance of "
                      "essential genes. Cell 2017;170:260-272", "pmid": "28708996", "url": ""}])
    sp = nodes["has_signal_peptide"].map(lambda b: "signal peptide" if bool(b) else "no signal peptide").where(protein, None)
    add("signal peptide", "Signal peptide · protein sequence (PlasmoDB)", "protein sequence", "predicted from sequence",
        sp.to_numpy(object), [{"name": "PlasmoDB gene attributes (SignalP)", "citation": "", "pmid": "",
                               "url": "https://plasmodb.org"}])
    tm = nodes["n_tm"].map(lambda n: None if pd.isna(n) else ("no transmembrane helix" if n == 0 else
                                                               "1 transmembrane helix" if n == 1 else "2 or more"))
    add("transmembrane helices", "Transmembrane helices · protein sequence (PlasmoDB)", "protein sequence",
        "predicted from sequence", tm.to_numpy(object),
        [{"name": "PlasmoDB gene attributes (TMHMM)", "citation": "", "pmid": "", "url": "https://plasmodb.org"}])
    ec = nodes["ec_number"].map(lambda x: f"EC {str(x)[0]}" if isinstance(x, str) and x[:1].isdigit() else None)
    add("enzymatic function (EC class)", "Enzyme class · protein sequence (PlasmoDB EC)", "protein sequence",
        "observed", ec.to_numpy(object),
        [{"name": "Enzyme classification (PlasmoDB)", "citation": "Alvarez-Jarreta J et al., VEuPathDB: the "
          "eukaryotic pathogen, vector and host bioinformatics resource center in 2023. Nucleic Acids Res 2024",
          "pmid": "37994701", "url": ""}], display=BSI.EC)
    st = nodes["stage_enriched_derived"].where(nodes["stage_enriched_derived"].notna(), None)
    add("stage", "Life-cycle stage · derived from expression", "measured",
        "derived from the stage expression columns (cellcycle.stage_enrichment; not an independent measurement)",
        st.to_numpy(object), [{"name": "Su seven-stage RNA-seq (PlasmoDB)", "citation": "", "pmid": "",
                               "url": "https://plasmodb.org"}])
    return out, values


def network(g, genes: np.ndarray, top: int = 15) -> dict:
    from scipy.stats import rankdata
    edge: dict = {}
    for L in STRONG + WEAK:
        if f"{L}__a" not in g.files:
            continue
        a, b, w = g[f"{L}__a"], g[f"{L}__b"], np.asarray(g[f"{L}__w"], float)
        rk = (rankdata(w) - 1) / max(len(w) - 1, 1) if len(w) else w
        for i, j, raw, r in zip(a, b, w, rk):
            if i == j:
                continue
            key = (int(i), int(j)) if i < j else (int(j), int(i))
            edge.setdefault(key, {})[L] = (float(raw), float(r))
    adj: dict = {}
    for (i, j), ev in edge.items():
        support = sum(1 for L in ev if L in STRONG)
        if support == 0:
            continue
        rec = {"s": round(sum(r for L, (_w, r) in ev.items() if L in STRONG), 4), "k": support,
               "ms": round(sum(r for L, (_w, r) in ev.items() if L in STRONG and L not in LITERATURE), 4),
               "mk": sum(1 for L in ev if L in STRONG and L not in LITERATURE),
               "e": {L: round(v[0], 4) for L, v in sorted(ev.items())}}
        adj.setdefault(i, []).append((j, rec))
        adj.setdefault(j, []).append((i, rec))
    out = {}
    for idx, gene in enumerate(genes):
        rows = adj.get(idx, [])
        by_all = sorted(rows, key=lambda t: (-t[1]["s"], -t[1]["k"]))[:top]
        by_meas = sorted([r for r in rows if r[1]["mk"] > 0], key=lambda t: (-t[1]["ms"], -t[1]["mk"]))[:top]
        seen, nb = set(), []
        for j, r in by_all + by_meas:
            if j not in seen:
                seen.add(j)
                nb.append((j, r))
        out[str(gene)] = [{"g": str(genes[j]), **r} for j, r in sorted(nb, key=lambda t: -t[1]["s"])]
    return {"adj": out, "meta": {
        "genes": int(len(genes)), "genes_with_links": sum(1 for v in out.values() if v),
        "edges_scored": sum(len(v) for v in out.values()) // 2, "top_per_gene": top,
        "strong_layers": [L for L in STRONG if f"{L}__a" in g.files],
        "weak_layers": [L for L in WEAK if f"{L}__a" in g.files], "literature_layers": list(LITERATURE),
        "layer_label": LAYER_LABEL,
        "note": ("An edge is scored by how many independent layers support it. Layers that only say two genes "
                 "RESEMBLE each other -- shared domain, same orthogroup, similar predicted structure -- are "
                 "shown but never scored.")}}


#: Columns a label is read from: kept out of the clustering so a label is never its own input.
LABEL_SOURCES = ("lopit_pf_svm_score", "pb_transferred_growth_rate", "pb_transfer_confidence",
                 "pb_transferred_liver_log2fc", "n_tm")


def cluster_names(cl: np.ndarray, values: dict) -> dict:
    """A cluster named by the hyperLOPIT niche at least half of its known members share (>= 3 known); a name
    two clusters share carries the cluster size. Other clusters stay unnamed ("cluster k" on the page)."""
    out, size = {}, {}
    for c in np.unique(cl[cl >= 0]):
        m = cl == c
        v = pd.Series(values["hyperLOPIT niche (P. falciparum schizont)"][m]).dropna()
        if len(v) >= 3 and v.value_counts().iloc[0] / len(v) >= 0.5:
            out[str(int(c))] = str(v.value_counts().index[0])
            size[str(int(c))] = int(m.sum())
    from collections import Counter
    shared = Counter(out.values())
    return {c: (f"{nm}, {size[c]} genes" if shared[nm] > 1 else nm) for c, nm in out.items()}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    sealed = os.path.join(a.out, "sealed")
    for d in (sealed, os.path.join(sealed, "clusterings")):
        os.makedirs(d, exist_ok=True)
    nodes = pd.read_parquet(NODES)
    g = np.load(GRAPH, allow_pickle=True)
    genes = np.asarray(g["gene_ids"]).astype(str)
    if not (genes == nodes["gene_id"].astype(str).to_numpy()).all():
        raise SystemExit("pf_graph gene order differs from pf_nodes")
    ident = pd.read_csv(IDENTITY, sep="\t").drop_duplicates("gene_id").set_index("gene_id")

    # labels and clusterings
    rows, values = labels(nodes)
    json.dump({"genes": len(genes), "labels": rows}, open(os.path.join(sealed, "labels.json"), "w"),
              separators=(",", ":"))
    index, default_cl, emb = [], None, None
    data_note = None
    for res, is_default in ((0.005, True), (0.0025, False), (0.01, False)):
        r = CA.cluster_all(nodes, extras={}, expression=(), labels={}, shuffles=0, exclude=LABEL_SOURCES,
                           method="leiden_cpm", resolution=res)
        cl = np.asarray(r.partition, int).copy()
        # only proteins get calls: a non-coding gene (no protein length) is clustered but given no cluster here,
        # so the page never infers a signal peptide or a niche for an rRNA
        cl[nodes["length"].isna().to_numpy()] = -1
        used = [v for v in r.views if r.weights.get(v, 0) > 0]
        cols = sum(len(r.views[v]) for v in used)
        data_note = (f"Data used: {cols} measured columns in {len(used)} kinds of information "
                     f"({', '.join(CA.VIEW_NAMES.get(v, v) for v in used)}; cluster_all default weights). "
                     "Other combinations: not yet available for Plasmodium.")
        meta = {"id": "parascape" if is_default else f"all__leiden_cpm__k15__r{res}",
                "name": "ParaScape clusters" if is_default else f"Leiden (CPM), all information, resolution {res}",
                "input": "ParaScape" if is_default else "all", "algorithm": "ParaScape" if is_default else "leiden_cpm",
                "input_name": "ParaScape" if is_default else "all information, PCA-whitened",
                "algorithm_name": "ParaScape" if is_default else "Leiden (CPM)",
                "setting": f"ParaScape default: Leiden CPM, 15 neighbours, resolution {res}" if is_default
                else f"15 neighbours, resolution {res}",
                "settings": "cluster_all defaults (5-seed consensus), all P. falciparum information; "
                            "non-coding genes are left out of the clusters, so nothing is inferred for them",
                "default": is_default, "data_note": data_note,
                "labels_among_inputs": ["stage (derived from the expression columns that are clustered)"]}
        index.append(BSI.write_clustering(sealed, cl, cluster_names(cl, values), meta, values, rows, check=True))
        print(json.dumps({k: index[-1][k] for k in ("id", "clusters", "clustered", "largest")}), flush=True)
        if is_default:
            default_cl = cl
            emb = np.zeros((len(genes), r.embedding.shape[1]))
            emb[np.asarray(r.rows)] = r.embedding
    json.dump(index, open(os.path.join(sealed, "clusterings", "index.json"), "w"), separators=(",", ":"))

    # most similar integrated profiles
    from sklearn.neighbors import NearestNeighbors
    k = 10
    dist, ind = NearestNeighbors(n_neighbors=k + 1, metric="cosine").fit(emb).kneighbors(emb)
    nn = [[[int(j), round(1.0 - float(d), 3)] for j, d in zip(ind[i], dist[i]) if j != i][:k] for i in range(len(emb))]
    with gzip.open(os.path.join(sealed, "profile_knn.json.gz"), "wt") as fh:
        json.dump({"k": k, "input": "cluster_all whitened embedding, cosine",
                   "note": "Each gene linked to the genes whose integrated profiles are most similar (cosine on the "
                           "PCA-whitened profile cluster_all clusters).", "nn": nn}, fh, separators=(",", ":"))
    for f in ("site_inference.js", "gene_set_search.js"):
        shutil.copyfile(os.path.join(ROOT, "parascape", "web", f), os.path.join(sealed, f))

    # gene table
    m1, m2, lmeta, same = maps(nodes, g)
    cols = {"ids": genes.tolist(), "n": [], "p": [], "x": [], "y": [], "x2": [], "y2": [], "k": []}
    for key, _kind in FIELDS.values():
        cols[key] = []
    for i, r in enumerate(nodes.itertuples(index=False)):
        gid = genes[i]
        nm = ident["gene_name"].get(gid)
        cols["n"].append(nm if isinstance(nm, str) and nm.strip() else None)
        pr = ident["product"].get(gid)
        pr = pr if isinstance(pr, str) else getattr(r, "product")
        cols["p"].append(pr if isinstance(pr, str) else None)
        cols["x"].append(round(float(m1[i, 0]), 3))
        cols["y"].append(round(float(m1[i, 1]), 3))
        ok = np.isfinite(m2[i]).all()
        cols["x2"].append(round(float(m2[i, 0]), 3) if ok else None)
        cols["y2"].append(round(float(m2[i, 1]), 3) if ok else None)
        cols["k"].append(int(default_cl[i]) if default_cl[i] >= 0 else None)
        for col, (key, kind) in FIELDS.items():
            v = _clean(getattr(r, col), kind)
            if key in ("sp",) and pd.isna(getattr(r, "length")):
                v = None
            if key == "ipr" and v:
                v = ";".join(dict.fromkeys(x.strip() for x in v.split(";") if x.strip()))
            cols[key].append(v)
    rec = lmeta["recipe"]
    out = {"cols": cols, "meta": {
        "genes": len(genes), "on_map": len(genes), "on_map2": int(np.isfinite(m2).all(axis=1).sum()),
        "clusters": int(len(np.unique(default_cl[default_cl >= 0]))),
        "map": "pf_graph.npz packaged layout (UMAP, 3 components, balanced-display), first two principal axes",
        "map2": "the same recipe refitted with 2 components" + ("" if same else " (matrix rebuilt; differs from the packaged one)"),
        "map_name": f"ParaScape map: packaged 3-D UMAP ({rec['n_neighbors']} neighbours), seen on its two main axes",
        "map2_name": f"UMAP refitted in 2-D, same recipe ({rec['n_neighbors']} neighbours, min. distance {rec['min_dist']})",
        "map_desc": (f"ParaScape map: the packaged 3-D UMAP of {len(lmeta['features'])} measurements (recipe "
                     f"balanced-display, {rec['n_neighbors']} neighbours, minimum distance {rec['min_dist']}, robust "
                     "scaling, missing values at the median), seen on its two main axes"),
        "map2_desc": f"UMAP refitted in two dimensions with the same recipe and {rec['n_neighbors']} neighbours",
        "card": CARD, "export_tier": {str(k): v for k, v in EXPORT_TIER.items()},
        "fields": {k: c for c, (k, _kind) in FIELDS.items()}}}
    # gzipped and under sealed/, like the clusterings (the T. gondii page ships these two plain)
    with gzip.open(os.path.join(sealed, "nodes.json.gz"), "wt") as fh:
        json.dump(out, fh, separators=(",", ":"))
    net = network(g, genes)
    with gzip.open(os.path.join(sealed, "network.json.gz"), "wt") as fh:
        json.dump(net, fh, separators=(",", ":"))
    print(json.dumps(net["meta"])[:600])
    for p in ("nodes.json.gz", "network.json.gz"):
        print(p, f"{os.path.getsize(os.path.join(sealed, p)) / 2**20:.2f} MB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
