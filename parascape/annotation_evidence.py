"""Everything the novelty checks of a call read, per gene: the ToxoDB annotation (products, GO terms, EC numbers, user
comments) and, beyond it, orthologues, domains, other databases and the literature.

`Evidence.verdict` asks whether the gene's own ToxoDB annotation already speaks to a call
(`inference_findings.annotation_verdict`); the other methods feed the four wider checks of
`inference_findings.novelty_layer`. Moved from scripts/infer_bench/novelty_audit.py so that the figures and the app
use the same loader (T. gondii only: it reads the ToxoDB export in data/toxodb_annotation)."""
from __future__ import annotations

import os

import pandas as pd

from . import inference_findings as IF
from .infer_benchmark import release_dir

ANNOTATION = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "toxodb_annotation")
#: the orthology-copied node column that carries the same kind of value as a label class
COPIED_COLUMN = {"complex (CORUM human, copied by orthology)": "complex (CORUM human, copied by orthology)",
                 "interaction module (STRING, measured in Toxoplasma)":
                     "interaction module (STRING, copied by orthology)",
                 "interaction module (STRING, copied by orthology)":
                     "interaction module (STRING, copied by orthology)"}
#: GO sources in the ToxoDB table that are imports from another database
DB_GO_SOURCES = {"interpro", "gouniprot"}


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
