"""What "new" means: every call the figures present as new, put through four checks beyond ToxoDB.

Einar, 2026-12-03: "and all these new nodes are new annotations not found anywhere else?" The figures' "new"
comes from `inference_findings.annotation_verdict`, which reads the gene's OWN ToxoDB annotation (product
names with evidence codes, GO terms with evidence codes, EC numbers, user comments). "New" there means the
ToxoDB entry of that gene says neither yes nor no. It does not mean nobody could reach the call another way.
This script runs the four checks that a reviewer would run, through `inference_findings`:

  orthology     a gene of the same OrthoMCL orthogroup already carries the value as a KNOWN label; a niche
                transferred from orthologues (`ortholopit_label`); a complex (CORUM human) or interaction
                module (STRING) copied by orthology; an EC number derived from OrthoMCL; the Plasmodium
                orthologue's product name or its spatial-proteome location
  domains       an InterPro or Pfam description that names the value, or a domain shared with at least two
                known members of that value
  databases     KEGG orthology pathway assignment, ToxoDB EC numbers, and GO terms whose source is InterPro
                or UniProt ("Interpro", "gouniprot" in the ToxoDB GO table)
  literature    the curated compartment / host-facing verdict from papers (`literature_gene_labels`) and the
                statements extracted from papers (`literature_findings`), which is where a published function
                that never reached ToxoDB shows up (TgATG2 is the known example)

Sets audited: the label calls of figures 3-4 (`confident_calls_scored.csv`), the genes added to the curated
pathways in figure 6 (`fig6_table_S1_pathway_members.csv`, the 25 new ETC members among them), the
integration-only calls (a column of the first file), and the seed-set candidates (`seed_sets_2026_12_02`).

    python -I novelty_audit.py --out DIR

Every classification is `inference_findings.novelty_layer` and the four `*_support` functions; this script
only assembles the evidence each one reads.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from parascape import inference_findings as IF  # noqa: E402
from parascape import pathway_atlas as PA  # noqa: E402
from parascape.infer_benchmark import release_dir  # noqa: E402

FIGS = "/media/carruthers/mnt2/parascape/paper_figs_v16"
SEEDS = "/media/carruthers/mnt2/parascape/seed_sets_2026_12_02"
ANNOTATION = os.path.join(ROOT, "parascape", "data", "toxodb_annotation")
#: label class -> label kind (the same map the figure scripts use)
KINDS = {"hyperLOPIT niche": "compartment", "compartment (papers)": "compartment",
         "complex (CORUM human, copied by orthology)": "complex", "KEGG pathway (copied by orthology)": "pathway",
         "interaction module (STRING, measured in Toxoplasma)": "interaction module",
         "interaction module (STRING, copied by orthology)": "interaction module",
         "enzymatic function (EC class)": "enzyme class", "host-facing (papers)": "host-facing"}
#: the orthology-copied node column that carries the same kind of value as a label class
COPIED_COLUMN = {"complex (CORUM human, copied by orthology)": "complex (CORUM human, copied by orthology)",
                 "interaction module (STRING, measured in Toxoplasma)":
                     "interaction module (STRING, copied by orthology)",
                 "interaction module (STRING, copied by orthology)":
                     "interaction module (STRING, copied by orthology)"}
#: GO sources in the ToxoDB table that are imports from another database
DB_GO_SOURCES = {"interpro", "gouniprot"}
CHECKS = ("orthology", "domains", "database", "literature")


def log_to(path):
    f = open(path, "a")

    def log(msg):
        print(msg, flush=True)
        f.write(str(msg) + "\n")
        f.flush()
    return log


# ------------------------------------------------------------------------------------------- the evidence
class Evidence:
    """Everything the four checks read, per gene, loaded once."""

    def __init__(self, annotation=ANNOTATION):
        rel = release_dir()
        cols = ["gene_id", "orthogroup", "interpro_id", "interpro_desc", "pfam_id", "product",
                "ortholopit_label", "ortholopit_accepted", "lit_compartment", "lit_host_facing", "lit_n_papers"]
        N = pd.read_parquet(os.path.join(rel, "nodes.parquet"), columns=cols).set_index("gene_id")
        self.nodes = N
        self.orthogroup = N["orthogroup"].to_dict()
        self.interpro_desc = N["interpro_desc"].to_dict()
        self.pfam = N["pfam_id"].to_dict()
        self.ortholopit = {g: v for g, v in N["ortholopit_label"].items() if isinstance(v, str)}
        self.lit_compartment = {g: v for g, v in N["lit_compartment"].items() if isinstance(v, str)}
        self.lit_host_facing = {g: bool(v) for g, v in N["lit_host_facing"].items() if v is True}
        # the InterPro ids of a gene, as a set
        self.domains = {g: {d.strip() for d in str(v).split(";") if d.strip() and d.strip() != "nan"}
                        for g, v in N["interpro_id"].items() if isinstance(v, str)}
        # genes sharing an orthogroup
        fam = {}
        for g, og in self.orthogroup.items():
            if isinstance(og, str) and og.strip() not in ("", "nan", "N/A"):
                fam.setdefault(og, []).append(g)
        self.family = {g: [x for x in fam.get(self.orthogroup.get(g), []) if x != g] for g in N.index}
        # Plasmodium orthologues through the orthogroup
        P = pd.read_parquet(os.path.join(rel, "pf_nodes.parquet"),
                            columns=["gene_id", "orthogroup", "product", "lopit_pf_location", "ec_number_orthology"])
        by_og = {}
        for og, d in P.dropna(subset=["orthogroup"]).groupby("orthogroup"):
            by_og[og] = list(zip(d["product"], d["lopit_pf_location"], d["ec_number_orthology"]))
        self.pf = {g: by_og.get(og, []) for g, og in self.orthogroup.items() if isinstance(og, str)}
        # orthology-copied complex and module memberships (every gene that has one, not only the labelled ones)
        IL = pd.read_parquet(os.path.join(rel, "interaction_labels", "interaction_labels.parquet")).set_index("gene_id")
        self.copied = {c: {g: v for g, v in IL[c].items() if isinstance(v, str)} for c in IL.columns}
        # KEGG orthology pathway assignment
        K = pd.read_csv(os.path.join(rel, "interaction_labels", "kegg_pathway_label.tsv"), sep="\t", dtype=str)
        self.kegg = {g: sorted(set(d["label"])) for g, d in K.groupby("gene_id")}
        # ToxoDB annotation: products, GO (with the source), EC numbers, user comments
        A = pd.read_csv(os.path.join(annotation, "gene_annotation.tsv.gz"), sep="\t", dtype=str,
                        quoting=3).drop_duplicates("Gene ID").set_index("Gene ID")
        self.product = A["Product Description"].to_dict()
        self.gene_name = A["Gene Name or Symbol"].to_dict()
        self.ec = {g: _ec_digits(A["EC numbers"].get(g)) for g in A.index}
        self.ec_orthomcl = {g: _ec_digits(A["EC numbers from OrthoMCL"].get(g)) for g in A.index}
        PR = pd.read_csv(os.path.join(annotation, "products.tsv.gz"), sep="\t", dtype=str, quoting=3)
        self.products = {g: list(zip(d["Product"], d["Evidence Code"], d["Assigned By"]))
                         for g, d in PR.groupby("Gene ID")}
        UC = pd.read_csv(os.path.join(annotation, "user_comments.tsv.gz"), sep="\t", dtype=str, quoting=3)
        self.comments = {g: list(zip(d["Headline"], d["PubMed ID(s)"])) for g, d in UC.groupby("Gene ID")}
        GO = pd.read_csv(os.path.join(annotation, "go_terms.tsv.gz"), sep="\t", dtype=str, quoting=3)
        GO = GO[GO["Is Not"].fillna("") == ""]
        self.go = {g: list(zip(d["Ontology"], d["GO Term Name"], d["Evidence Code"])) for g, d in GO.groupby("Gene ID")}
        imported = GO[GO["Source"].fillna("").str.lower().isin(DB_GO_SOURCES)]
        self.go_imported = {g: sorted(set(d["GO Term Name"].dropna())) for g, d in imported.groupby("Gene ID")}
        # the literature: curated per-gene verdicts and the extracted statements
        LF = pd.read_parquet(os.path.join(rel, "literature_affinage", "literature_findings.parquet"))
        self.findings = {g: list(zip(d["kind"], d["finding"], d["compartment"])) for g, d in LF.groupby("gene_id")}
        self.ec_text = {g: str(A["EC numbers"].get(g, "")) for g in A.index}

    # -------------------------------------------------------------------- the four checks, for one call
    def orthology(self, kind, value, gene, label=None, known=None, member_words=()):
        """`IF.orthology_support` with: the known label of the gene's orthogroup partners, the niche copied
        from orthologues, the complex/module copied by orthology, the OrthoMCL EC digit, and the Plasmodium
        orthologue's product name, location and EC."""
        values, texts = [], []
        if known is not None:
            for other in self.family.get(gene, []):
                v = known.get(other)
                if v is not None and not (isinstance(v, float) and v != v):
                    values.append(("a known member of the same orthogroup", v))
        if kind == "compartment" and gene in self.ortholopit:
            values.append(("niche copied from orthologues", self.ortholopit[gene]))
        col = COPIED_COLUMN.get(label)
        if col and gene in self.copied.get(col, {}):
            values.append((f"{col}", self.copied[col][gene]))
        # a complex or module copied from human/other-organism evidence names a function in its own words
        # ("Respiratory chain complex I", a STRING module named by its hub product), so it is read as text
        # for every kind of call, not only for the matching label class
        for c, m in self.copied.items():
            if gene in m:
                texts.append((f"{c} (copied by orthology)", m[gene]))
        if kind == "enzyme class":
            for d in self.ec_orthomcl.get(gene, []):
                values.append(("EC number from OrthoMCL", d))
        for product, location, ec in self.pf.get(gene, []):
            if isinstance(product, str):
                texts.append(("Plasmodium orthologue product", product))
            if isinstance(location, str):
                values.append(("Plasmodium orthologue spatial proteome", location))
                texts.append(("Plasmodium orthologue spatial proteome", location))
            if kind == "enzyme class" and isinstance(ec, str):
                for d in _ec_digits(ec):
                    values.append(("Plasmodium orthologue EC number", d))
        return IF.orthology_support(kind, value, values, texts, member_words)

    def domains_check(self, kind, value, gene, member_genes=(), member_words=()):
        texts = []
        if isinstance(self.interpro_desc.get(gene), str):
            texts.append(("InterPro", self.interpro_desc[gene]))
        if isinstance(self.pfam.get(gene), str):
            texts.append(("Pfam", self.pfam[gene]))
        mine = self.domains.get(gene, set())
        shared = 0
        if mine:
            shared = sum(1 for m in member_genes if m != gene and (self.domains.get(m, set()) & mine))
        return IF.domain_support(kind, value, texts, shared, member_words=member_words)

    def database(self, kind, value, gene, member_words=()):
        values, texts = [], []
        for p in self.kegg.get(gene, []):
            values.append(("KEGG orthology", p))
            texts.append(("KEGG orthology", p))
        if kind == "enzyme class":
            for d in self.ec.get(gene, []):
                values.append(("ToxoDB EC number", d))
        for term in self.go_imported.get(gene, []):
            texts.append(("GO imported from InterPro/UniProt", term))
        return IF.database_support(kind, value, values, texts, member_words)

    def literature(self, kind, value, gene, member_words=()):
        values, texts = [], []
        if kind in ("compartment",) and gene in self.lit_compartment:
            values.append(("compartment curated from papers", self.lit_compartment[gene]))
            texts.append(("compartment curated from papers", self.lit_compartment[gene]))
        if kind == "host-facing" and self.lit_host_facing.get(gene):
            values.append(("host-facing curated from papers", "host-facing"))
        for akind, finding, compartment in self.findings.get(gene, []):
            if isinstance(finding, str):
                texts.append((f"a paper ({akind})", finding))
            if isinstance(compartment, str) and compartment.strip():
                values.append(("a paper's compartment", compartment))
        return IF.literature_support(kind, value, values, texts, member_words)

    def verdict(self, kind, value, gene, member_words=()):
        return IF.annotation_verdict(kind, value, self.products.get(gene, []), self.gene_name.get(gene),
                                     self.go.get(gene, []), self.comments.get(gene, []),
                                     self.ec_text.get(gene), member_words)

    def checkable(self, gene) -> dict:
        """Whether each check had anything to read for this gene at all."""
        return {"has_orthogroup": bool(self.family.get(gene)) or bool(self.pf.get(gene)),
                "has_plasmodium_orthologue": bool(self.pf.get(gene)),
                "has_domain": bool(self.domains.get(gene)) or isinstance(self.interpro_desc.get(gene), str),
                "in_other_database": bool(self.kegg.get(gene)) or bool(self.go_imported.get(gene))
                or bool(self.ec.get(gene)),
                "in_literature_corpus": gene in self.findings or gene in self.lit_compartment}


def _ec_digits(text) -> list:
    """The first digit of every EC number in a text ("2.7.11.1; 3.1.3.16" -> ["2", "3"])."""
    if not isinstance(text, str):
        return []
    out = []
    for x in str(text).replace("|", ";").replace(",", ";").split(";"):
        x = x.strip()
        if x and x[0].isdigit():
            out.append(x[0])
    return sorted(set(out))


def classify(E: Evidence, rows, log) -> pd.DataFrame:
    """One row per call: the four reasons and the layered class (`IF.novelty_layer`).

    `rows`: dicts with set, gene_id, kind, value, verdict, label (optional), known (optional dict
    gene -> known value of the same label class), members (known member gene ids), member_words.
    """
    out = []
    for i, r in enumerate(rows):
        g, kind, value = r["gene_id"], r["kind"], r["value"]
        mw = r.get("member_words", ())
        o = E.orthology(kind, value, g, r.get("label"), r.get("known"), mw)
        d = E.domains_check(kind, value, g, r.get("members", ()), mw)
        b = E.database(kind, value, g, mw)
        lit = E.literature(kind, value, g, mw)
        layer, reason = IF.novelty_layer(r["verdict"], o, d, b, lit)
        out.append({**{k: v for k, v in r.items() if k not in ("known", "members", "member_words")},
                    "orthology": o, "domains": d, "database": b, "literature": lit,
                    "novelty_layer": layer, "layer_reason": reason, **E.checkable(g)})
        if i and i % 1000 == 0:
            log(f"  classified {i} calls")
    return pd.DataFrame(out)


def removal_table(C: pd.DataFrame, set_name: str) -> pd.DataFrame:
    """How many of the calls presented as new each check removes, alone and cumulatively (in the layer order)."""
    new = C[C["verdict"] == "new"]
    n = len(new)
    rows = [{"set": set_name, "check": "presented as new (ToxoDB says neither yes nor no)", "removed_alone": 0,
             "removed_cumulative": 0, "remaining": n, "share_removed": 0.0, "could_be_checked": n}]
    left = pd.Series(True, index=new.index)
    cover = {"orthology": "has_orthogroup", "domains": "has_domain", "database": "in_other_database",
             "literature": "in_literature_corpus"}
    for check in CHECKS:
        fires = new[check].fillna("").astype(bool)
        alone = int(fires.sum())
        cum = int((fires & left).sum())
        left = left & ~fires
        rows.append({"set": set_name, "check": check, "removed_alone": alone,
                     "removed_cumulative": int(n - left.sum()), "remaining": int(left.sum()),
                     "share_removed": round(cum / n, 4) if n else np.nan,
                     "could_be_checked": int(new[cover[check]].sum())})
    rows.append({"set": set_name, "check": "survives all four (not found anywhere)", "removed_alone": np.nan,
                 "removed_cumulative": int(n - left.sum()), "remaining": int(left.sum()),
                 "share_removed": round(1 - left.sum() / n, 4) if n else np.nan, "could_be_checked": n})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------- the sets
def label_calls(E, args, log) -> pd.DataFrame:
    C = pd.read_csv(os.path.join(args.figs, "data", "confident_calls_scored.csv"), low_memory=False)
    C = C[C["new_call"].astype(bool)].copy()
    A = pd.read_csv(os.path.join(args.figs, "data", "all_calls.csv.gz"), low_memory=False)
    known = {lab: {g: v for g, v in zip(d["gene_id"], d["known"]) if isinstance(v, str)}
             for lab, d in A.groupby("label")}
    bg = [p for p in E.product.values() if isinstance(p, str)]
    words, members = {}, {}
    for (lab, val), _d in C.groupby(["label", "predicted"]):
        mem = [g for g, v in known.get(lab, {}).items() if str(v) == str(val)]
        members[(lab, str(val))] = mem
        words[(lab, str(val))] = IF.specific_words([E.product.get(g) for g in mem], bg)
    rows = []
    for _, r in C.iterrows():
        key = (r["label"], str(r["predicted"]))
        rows.append({"set": "label calls", "label": r["label"], "gene_id": r["gene_id"],
                     "kind": KINDS[r["label"]], "value": r["predicted"], "verdict": r["verdict"],
                     "confidence": r["confidence"], "certainty_p_correct": np.nan,
                     "integration_only": bool(r["integration_only"]),
                     "lines_supporting": r.get("lines_supporting", np.nan), "q": r.get("q", np.nan),
                     "P crosslinks": r.get("P crosslinks", np.nan),
                     "P co-purification": r.get("P co-purification", np.nan),
                     "P structure": r.get("P structure", np.nan),
                     "hit crosslinks": r.get("hit crosslinks", ""), "hit co-purification": r.get("hit co-purification", ""),
                     "toxodb_product": E.product.get(r["gene_id"]), "toxodb_name": E.gene_name.get(r["gene_id"]),
                     "known": known.get(r["label"], {}), "members": members[key], "member_words": words[key]})
    log(f"label calls presented as new: {(C['verdict'] == 'new').sum()} of {len(C)}")
    out = classify(E, rows, log)
    cert = pd.read_csv(os.path.join(args.figs, "data", "call_certainty.csv"), low_memory=False)
    if {"gene_id", "label", "p_correct"} <= set(cert.columns):
        m = cert.set_index(["gene_id", "label"])["p_correct"]
        out["certainty_p_correct"] = [m.get((g, l), np.nan) for g, l in zip(out["gene_id"], out["label"])]
    return out


def pathway_members(E, args, log) -> pd.DataFrame:
    S = pd.read_csv(os.path.join(args.figs, "fig6_table_S1_pathway_members.csv"))
    known = {p: list(d["gene_id"]) for p, d in S[S["status"] == "known"].groupby("pathway")}
    bg = [p for p in E.product.values() if isinstance(p, str)]
    rows = []
    for _, r in S[S["status"] == "added"].iterrows():
        p = r["pathway"]
        mem = known.get(p, [])
        mw = list(PA.PATHWAY_TERMS.get(p, [])) + list(IF.specific_words([E.product.get(g) for g in mem], bg))
        rows.append({"set": f"pathway: {p}", "label": "curated pathway", "gene_id": r["gene_id"],
                     "kind": "pathway", "value": p, "verdict": r["verdict"], "confidence": r["confidence"],
                     "cluster_supported": bool(r["cluster_supported"]), "cluster_q": r["cluster_q"],
                     "toxodb_product": r["toxodb_product"], "toxodb_name": r["toxodb_name"],
                     "known": {g: p for g in mem}, "members": mem, "member_words": mw})
    log(f"pathway additions: {len(rows)}, of which presented as new: "
        f"{sum(1 for r in rows if r['verdict'] == 'new')}")
    return classify(E, rows, log)


def seed_candidates(E, args, log) -> pd.DataFrame:
    Q = pd.read_csv(os.path.join(args.seeds, "all_questions.csv"))
    title = dict(zip(Q["set"], Q["title"]))
    bg = [p for p in E.product.values() if isinstance(p, str)]
    rows = []
    for f in sorted(glob.glob(os.path.join(args.seeds, "*_candidates.csv"))):
        stem = os.path.basename(f)[: -len("_candidates.csv")]
        C = pd.read_csv(f)
        sf = os.path.join(args.seeds, f"{stem}_seeds.csv")
        seeds = pd.read_csv(sf) if os.path.exists(sf) else pd.DataFrame(columns=["gene_id", "name"])
        key = str(seeds["set"].iloc[0]) if len(seeds) and "set" in seeds else stem
        name = title.get(key, C["set"].iloc[0] if "set" in C and len(C) else stem)
        mem = [g for g in seeds["gene_id"]]
        mw = list(IF.specific_words([E.product.get(g) for g in mem], bg))
        if "name" in seeds:
            mw += [str(n).lower() for n in seeds["name"] if isinstance(n, str)]
        is_seed = C["is_seed"].astype(bool) if "is_seed" in C else pd.Series(False, index=C.index)
        for _, r in C[~is_seed].iterrows():
            v = E.verdict("complex", name, r["gene_id"], mw)
            rows.append({"set": f"seed set: {key}", "label": "seed set", "gene_id": r["gene_id"],
                         "kind": "complex", "value": name, "verdict": v[0], "confidence": r.get("score", np.nan),
                         "rank": r.get("rank", np.nan), "P": r.get("P", np.nan), "q": r.get("q", np.nan),
                         "toxodb_product": E.product.get(r["gene_id"]), "toxodb_name": E.gene_name.get(r["gene_id"]),
                         "known": {g: name for g in mem}, "members": mem, "member_words": mw})
    log(f"seed-set candidates: {len(rows)}")
    return classify(E, rows, log)


def controls(E, args, log, seed: int = 0) -> pd.DataFrame:
    """Do the four checks work? Two controls, on the same machinery.

    POSITIVE: the genes that ARE known members (the curated pathway members, and the genes carrying a known
    label of each class). A check that cannot recover a known member would not catch a recoverable call
    either, so the share that fires is the ceiling of what each check can remove.
    NEGATIVE: the same genes against a WRONG value of the same label class (drawn at random from the other
    values, seeded). The share that fires there is the rate at which a check removes a call by accident.
    """
    rng = np.random.default_rng(seed)
    bg = [p for p in E.product.values() if isinstance(p, str)]
    rows = []
    S = pd.read_csv(os.path.join(args.figs, "fig6_table_S1_pathway_members.csv"))
    pw = {p: list(d["gene_id"]) for p, d in S[S["status"] == "known"].groupby("pathway")}
    words = {p: list(PA.PATHWAY_TERMS.get(p, [])) + list(IF.specific_words([E.product.get(g) for g in m], bg))
             for p, m in pw.items()}
    names = list(pw)
    for p, mem in pw.items():
        for g in mem:
            rows.append({"set": "positive: curated pathway members", "label": "curated pathway", "gene_id": g,
                         "kind": "pathway", "value": p, "verdict": "new", "known": {x: p for x in mem},
                         "members": [x for x in mem if x != g], "member_words": words[p]})
            other = names[int(rng.integers(len(names)))]
            while other == p and len(names) > 1:
                other = names[int(rng.integers(len(names)))]
            rows.append({"set": "negative: a wrong pathway", "label": "curated pathway", "gene_id": g,
                         "kind": "pathway", "value": other, "verdict": "new",
                         "known": {x: other for x in pw[other]}, "members": pw[other],
                         "member_words": words[other]})
    A = pd.read_csv(os.path.join(args.figs, "data", "all_calls.csv.gz"), low_memory=False)
    for lab, d in A.groupby("label"):
        kn = {g: v for g, v in zip(d["gene_id"], d["known"]) if isinstance(v, str)}
        vals = sorted(set(kn.values()))
        if len(vals) < 2:
            continue
        mem = {v: [g for g, x in kn.items() if x == v] for v in vals}
        mw = {v: IF.specific_words([E.product.get(g) for g in mem[v]], bg) for v in vals}
        genes = list(kn)
        if len(genes) > 400:                       # a seeded sample keeps the control cheap
            genes = [genes[i] for i in rng.choice(len(genes), 400, replace=False)]
        for g in genes:
            v = kn[g]
            rows.append({"set": "positive: genes with a known label", "label": lab, "gene_id": g,
                         "kind": KINDS[lab], "value": v, "verdict": "new", "known": kn,
                         "members": [x for x in mem[v] if x != g], "member_words": mw[v]})
            other = vals[int(rng.integers(len(vals)))]
            while other == v and len(vals) > 1:
                other = vals[int(rng.integers(len(vals)))]
            rows.append({"set": "negative: a wrong label value", "label": lab, "gene_id": g,
                         "kind": KINDS[lab], "value": other, "verdict": "new", "known": kn,
                         "members": mem[other], "member_words": mw[other]})
    # the control that matches the audited calls: the SAME genes and the same class, a wrong value. The
    # positives above are well-annotated known members, so their false-positive rate says little about a
    # hypothetical protein; this one is drawn from the audited calls themselves.
    C0 = pd.read_csv(os.path.join(args.figs, "data", "confident_calls_scored.csv"), low_memory=False)
    C0 = C0[C0["new_call"].astype(bool) & (C0["verdict"] == "new")]
    kn_by = {lab: {g: v for g, v in zip(d["gene_id"], d["known"]) if isinstance(v, str)}
             for lab, d in A.groupby("label")}
    for _, r in C0.iterrows():
        lab = r["label"]
        kn = kn_by.get(lab, {})
        vals = sorted({v for v in kn.values()} - {str(r["predicted"])})
        if not vals:
            continue
        other = vals[int(rng.integers(len(vals)))]
        mem = [g for g, x in kn.items() if x == other]
        rows.append({"set": "negative: audited genes, a wrong value", "label": lab, "gene_id": r["gene_id"],
                     "kind": KINDS[lab], "value": other, "verdict": "new", "known": kn, "members": mem,
                     "member_words": IF.specific_words([E.product.get(g) for g in mem], bg)})
    for _, r in S[S["status"] == "added"].iterrows():
        other = [p for p in names if p != r["pathway"]]
        other = other[int(rng.integers(len(other)))]
        rows.append({"set": "negative: added pathway genes, a wrong pathway", "label": "curated pathway",
                     "gene_id": r["gene_id"], "kind": "pathway", "value": other, "verdict": "new",
                     "known": {x: other for x in pw[other]}, "members": pw[other], "member_words": words[other]})
    log(f"controls: {len(rows)} rows")
    C = classify(E, rows, log)
    out = []
    for s, d in C.groupby("set"):
        r = {"control": s, "rows": len(d)}
        for check in CHECKS:
            r[check] = round(float(d[check].fillna("").astype(bool).mean()), 4)
        r["any check fires"] = round(float((d[list(CHECKS)].fillna("").astype(bool).any(axis=1)).mean()), 4)
        out.append(r)
    return pd.DataFrame(out)


#: the sets that go into the FDR / audit table, and the name each one carries there
TABLE_SETS = (("label calls (all)", "label calls presented as new (all 3,485)"),
              ("label calls: hyperLOPIT niche", "new calls: hyperLOPIT niche"),
              ("label calls: enzymatic function (EC class)", "new calls: enzymatic function (EC class)"),
              ("label calls: interaction module (STRING, measured in Toxoplasma)",
               "new calls: interaction module (STRING, measured in Toxoplasma)"),
              ("label calls: KEGG pathway (copied by orthology)", "new calls: KEGG pathway (copied by orthology)"),
              ("label calls: complex (CORUM human, copied by orthology)",
               "new calls: complex (CORUM human, copied by orthology)"),
              ("label calls: host-facing (papers)", "new calls: host-facing (papers)"),
              ("label calls: compartment (papers)", "new calls: compartment (papers)"),
              ("integration-only calls", "integration-only calls presented as new"),
              ("pathway additions (all)", "pathway additions presented as new"),
              ("pathway: ETC / OXPHOS", "pathway additions presented as new: ETC / OXPHOS (the 25)"),
              ("seed-set candidates (all)", "seed-set candidates presented as new"),
              ("seed set: plant-like-vacuole", "seed-set candidates presented as new: plant-like vacuole"))


def fdr_rows(R: pd.DataFrame, K: pd.DataFrame, path: str, log):
    """Add this audit's rows to the audit table at `path`, in its format, replacing any earlier ones.

    The quantity is not a false-discovery rate against a statistical null: it is the share of the calls we
    present as new that one of the four outside checks already reaches, so the "errors" column holds the
    calls removed and "cases" the calls presented as new. The accidental rate measured on the matched
    negative control (the same genes against a wrong value) is in the note, because a check that fires on a
    wrong value as often as on the call itself removes nothing real.
    """
    acc = dict(zip(K["control"], K["any check fires"]))
    rows = []
    for key, name in TABLE_SETS:
        d = R[(R["set"] == key) & (R["check"] == "survives all four (not found anywhere)")]
        if d.empty or not d["could_be_checked"].iloc[0]:
            continue
        removed, n = int(d["removed_cumulative"].iloc[0]), int(d["could_be_checked"].iloc[0])
        p, lo, hi = IF.rate_with_ci(removed, n)
        per = R[(R["set"] == key) & (R["check"].isin(CHECKS))]
        which = ", ".join(f"{c}: {int(v)}" for c, v in zip(per["check"], per["removed_alone"]))
        base = acc.get("negative: audited genes, a wrong value")
        rows.append({
            "result": name, "module": "inference_findings.novelty_layer",
            "discovery": "a call presented as new is reached by a source outside the gene's ToxoDB annotation",
            "null": ("none: the four checks are other sources (orthologues, domains, other databases, papers), "
                     "not a statistical null. The matched negative control is the same gene against a wrong "
                     "value of the same class"),
            "family": "novelty of a call", "kind": "annotation", "errors": removed, "cases": n,
            "fdr": p, "fdr_lo": lo, "fdr_hi": hi, "status": "estimated",
            "corrected_within": "not a test: a measured share", "corrected_across": "n/a",
            "note": (f"{removed} of {n} removed, {n - removed} survive all four ({which}). The same checks fire "
                     f"on {acc.get('positive: genes with a known label', float('nan')):.0%} of genes with a known "
                     f"label (they work) and on {base:.1%} of the audited genes against a WRONG value (they fire "
                     "by accident at that rate), so the surviving count is if anything an under-estimate. Human "
                     "orthologue annotation is read only through CORUM/STRING transfer; yeast is not read at all; "
                     "UniProt only through the GO terms ToxoDB imports from it")})
    new = pd.DataFrame(rows)
    if os.path.exists(path):
        T = pd.read_csv(path)
        T = T[T["module"] != "inference_findings.novelty_layer"]
        T = pd.concat([T, new.reindex(columns=T.columns)], ignore_index=True)
    else:
        T = new
    T.to_csv(path, index=False)
    log(f"audit table: {len(new)} novelty rows -> {path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--figs", default=FIGS)
    ap.add_argument("--seeds", default=SEEDS)
    ap.add_argument("--annotation", default=ANNOTATION)
    ap.add_argument("--fdr-table", default="/media/carruthers/mnt2/parascape/fdr_audit_2026_12_03/fdr_table.csv")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    log = log_to(os.path.join(args.out, "novelty_audit.log"))
    log("loading the evidence")
    E = Evidence(args.annotation)
    tables, removals = {}, []
    L = label_calls(E, args, log)
    L.to_csv(os.path.join(args.out, "label_calls_novelty.csv"), index=False)
    tables["label calls"] = L
    removals.append(removal_table(L, "label calls (all)"))
    for lab, d in L.groupby("label"):
        removals.append(removal_table(d, f"label calls: {lab}"))
    io = L[L["integration_only"]]
    removals.append(removal_table(io, "integration-only calls"))
    P = pathway_members(E, args, log)
    P.to_csv(os.path.join(args.out, "pathway_members_novelty.csv"), index=False)
    tables["pathway additions"] = P
    removals.append(removal_table(P, "pathway additions (all)"))
    for s, d in P.groupby("set"):
        removals.append(removal_table(d, s))
    S = seed_candidates(E, args, log)
    S.to_csv(os.path.join(args.out, "seed_candidates_novelty.csv"), index=False)
    tables["seed-set candidates"] = S
    removals.append(removal_table(S, "seed-set candidates (all)"))
    for s, d in S.groupby("set"):
        removals.append(removal_table(d, s))
    R = pd.concat(removals, ignore_index=True)
    R.to_csv(os.path.join(args.out, "removed_by_check.csv"), index=False)
    log(f"\n{R[R['set'].isin(['label calls (all)', 'integration-only calls', 'pathway additions (all)', 'pathway: ETC / OXPHOS', 'seed-set candidates (all)'])].to_string(index=False)}")
    # the layered class per set
    lay = []
    for name, d in tables.items():
        c = d["novelty_layer"].value_counts().reindex(IF.NOVELTY_LAYERS, fill_value=0)
        lay.append(pd.Series(c, name=name))
    LA = pd.DataFrame(lay)
    LA.to_csv(os.path.join(args.out, "novelty_layers_by_set.csv"))
    log(f"\n{LA.to_string()}")
    # the strongest surviving claims: new by every check AND supported by our own measured partners
    # the strongest claims: new by all four checks AND held up by OUR OWN measured partners. The other two
    # independent lines (the Plasmodium orthologue's name and its location) are orthologue annotation, so a
    # call resting on them is not independent of check 1 and is not counted here.
    partners = (L[["P crosslinks", "P co-purification", "P structure"]].astype(float) <= 0.05).any(axis=1)
    strong = L[(L["novelty_layer"] == "not found anywhere") & partners
               & (L["q"].fillna(1) <= 0.05)].sort_values("confidence", ascending=False)
    strong.to_csv(os.path.join(args.out, "strongest_surviving_claims.csv"), index=False)
    log(f"\nstrongest surviving claims: {len(strong)}")
    K = controls(E, args, log)
    K.to_csv(os.path.join(args.out, "check_controls.csv"), index=False)
    log(f"\n{K.to_string(index=False)}")
    cov = {}
    for name, d in tables.items():
        n = (d["verdict"] == "new").sum()
        nd = d[d["verdict"] == "new"]
        cov[name] = {"presented_as_new": int(n),
                     **{k: (round(float(nd[k].mean()), 4) if n else None) for k in
                        ("has_orthogroup", "has_plasmodium_orthologue", "has_domain", "in_other_database",
                         "in_literature_corpus")}}
    json.dump({"layers": {k: {a: int(b) for a, b in v.items()} for k, v in LA.T.to_dict().items()},
               "coverage": cov, "strongest_surviving_claims": int(len(strong)),
               "controls": K.to_dict(orient="records")},
              open(os.path.join(args.out, "novelty_audit_summary.json"), "w"), indent=1)
    json.dump(cov, open(os.path.join(args.out, "coverage.json"), "w"), indent=1)
    if args.fdr_table:
        fdr_rows(R, K, args.fdr_table, log)
    log("done")


if __name__ == "__main__":
    main()
