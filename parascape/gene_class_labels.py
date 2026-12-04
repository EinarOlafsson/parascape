"""Four per-gene colour-by labels for Toxoplasma gondii ME49 (ParaScape website, with inference).

1. LIFE-CYCLE STAGE   -- `stage_enriched_derived` / `stage_margin_derived` of the nodes table. Derived in
   `parascape.cellcycle.stage_enrichment` (STAGE_COLUMNS, MIN_MARGIN): each of expr_tachy (tachyzoite),
   expr_cyst (bradyzoite) and expr_sporulated (oocyst) is z-scored over genes, the stage with the highest
   z wins, and the call is made only if it leads the runner-up by >= 0.5 z; other genes are None. It is a
   DERIVED restatement of the expression columns (GSE108740, GSE206344), not an independent measurement.
2. SEQUENCE DOMAIN    -- InterPro/Pfam entries per gene (long table) plus one summary family per gene:
   the InterPro entry of the gene's domains that occurs in most genes of the proteome, restricted to
   entries present in >= MIN_FAMILY_GENES genes; other genes with domains -> "other domain"; none -> None.
3. FUNCTION CLASS     -- first matching rule of FUNCTION_RULES (documented precedence order).
4. STRUCTURAL DOMAIN  -- Foldseek easy-cluster of the whole-protein models; clusters < MIN_CLUSTER genes
   -> "singleton/small"; named by the most common informative InterPro/product word of the members.

Everything here is pure functions on a nodes DataFrame so it can be tested with synthetic rows.
"""
from __future__ import annotations

import json
import re
from collections import Counter

import pandas as pd

MIN_FAMILY_GENES = 5
MIN_CLUSTER = 5
LOW_PLDDT = 50.0
STAGES = ("tachyzoite", "bradyzoite", "oocyst")


# --------------------------------------------------------------------------------------------- 1. stage
def stage_labels(nodes: pd.DataFrame) -> pd.DataFrame:
    """gene_id, value (stage or None), margin (z lead over the runner-up stage, None where uncalled)."""
    v = nodes["stage_enriched_derived"].where(nodes["stage_enriched_derived"].notna(), None)
    v = v.map(lambda s: s if isinstance(s, str) and s and s != "None" else None)
    return pd.DataFrame({"gene_id": nodes["gene_id"].values, "value": v.values,
                         "margin": pd.to_numeric(nodes["stage_margin_derived"], errors="coerce").values})


# ------------------------------------------------------------------------------------ 2. sequence domain
def _split(s) -> list[str]:
    if not isinstance(s, str) or not s.strip():
        return []
    return [x.strip() for x in s.split(";") if x.strip()]


def domain_long(nodes: pd.DataFrame) -> pd.DataFrame:
    """Long table gene_id, domain_id, domain_name, source. InterPro ids carry their description when the
    id and description lists have the same length (otherwise the name is None); Pfam ids have no name."""
    rows = []
    for g, ipr, desc, pf in zip(nodes["gene_id"], nodes["interpro_id"], nodes["interpro_desc"], nodes["pfam_id"]):
        ids, names = _split(ipr), _split(desc)
        for i, d in enumerate(ids):
            rows.append((g, d, names[i] if len(names) == len(ids) else None, "InterPro"))
        for d in _split(pf):
            rows.append((g, d, None, "Pfam"))
    out = pd.DataFrame(rows, columns=["gene_id", "domain_id", "domain_name", "source"])
    return out.drop_duplicates(["gene_id", "domain_id"]).reset_index(drop=True)


def domain_summary(nodes: pd.DataFrame, long: pd.DataFrame | None = None,
                   min_genes: int = MIN_FAMILY_GENES) -> pd.DataFrame:
    """One family per gene: the InterPro entry with the most genes in the proteome, among entries with
    >= min_genes genes. Genes with domains but no such entry -> "other domain"; no domains -> None."""
    long = domain_long(nodes) if long is None else long
    ipr = long[long["source"] == "InterPro"]
    size = ipr.groupby("domain_id")["gene_id"].nunique()
    name = ipr.dropna(subset=["domain_name"]).drop_duplicates("domain_id").set_index("domain_id")["domain_name"]
    ok = size[size >= min_genes]
    best_id, has_any = {}, set(long["gene_id"])
    for g, sub in ipr[ipr["domain_id"].isin(ok.index)].groupby("gene_id"):
        # most common family first; ties broken by id so the result is deterministic
        best_id[g] = sorted(sub["domain_id"], key=lambda d: (-ok[d], d))[0]
    vals, ids, sizes = [], [], []
    for g in nodes["gene_id"]:
        if g in best_id:
            d = best_id[g]
            vals.append(name.get(d, d)); ids.append(d); sizes.append(int(ok[d]))
        elif g in has_any:
            vals.append("other domain"); ids.append(None); sizes.append(None)
        else:
            vals.append(None); ids.append(None); sizes.append(None)
    return pd.DataFrame({"gene_id": nodes["gene_id"].values, "value": vals, "domain_id": ids,
                         "family_size": sizes})


# --------------------------------------------------------------------------------------- 3. function class
# Precedence order = list order; the first rule whose pattern hits the product name, the InterPro
# descriptions or the EC string (lower-cased) wins. (class, regex on text, regex on EC numbers).
# A "secreted" class is decided on the PRODUCT name only (ROP/RON/MIC/GRA or organelle words) so that a
# kinase domain inside ROP18 does not hide that it is a rhoptry protein. Specific enzyme-family classes
# (kinase ... ubiquitin) come before generic ones; "metabolic enzyme" (any EC) is near the end so that
# e.g. a protein kinase (EC 2.7.11.1) is called kinase, not metabolic; hexokinase falls to metabolic.
_SECRETED_PRODUCT = re.compile(r"\b(rop|ron|mic|gra)\s?-?\d+[a-z]?\b|rhoptry|microneme|dense granule|"
                               r"\bgra\d|\brop\d|\bmic\d|\bron\d", re.I)
FUNCTION_RULES: list[tuple[str, re.Pattern, re.Pattern | None]] = [
    ("kinase", re.compile(r"protein kinase|kinase domain|serine/threonine-protein kinase|tyrosine-protein kinase|"
                          r"\bcdpk\b|calcium-dependent protein kinase|\bmapk|map kinase|casein kinase|"
                          r"serine/threonine protein kinase|\bcdk\d|kinase-like"), re.compile(r"\b2\.7\.1[0-2]\.")),
    ("phosphatase", re.compile(r"protein phosphatase|\bpp2c|\bpp1\b|\bpp2a|phosphoprotein phosphatase|"
                               r"tyrosine.protein phosphatase|calcineurin|ser/thr phosphatase|dual specificity phosphatase"),
     re.compile(r"\b3\.1\.3\.(16|48)\b")),
    ("ubiquitin system", re.compile(r"ubiquitin|sumo|nedd8|\bcullin|proteasome|\bhect\b|ring.type zinc finger|"
                                    r"f-box|\bubc\b|e3 ligase|deubiquitin|\bubl\b"), re.compile(r"\b(2\.3\.2\.2[37]|6\.3\.2\.19|3\.4\.19\.12)\b")),
    ("protease/peptidase", re.compile(r"peptidase|protease|proteinase|\bcathepsin|metalloprotease|subtilisin|"
                                      r"rhomboid|caspase|aminopeptidase|carboxypeptidase"), re.compile(r"\b3\.4\.\d+\.\d+")),
    ("chaperone/heat shock", re.compile(r"chaperon|heat shock|\bhsp\d|\bdnaj|\bhsc70|cyclophilin|peptidyl.prolyl|"
                                        r"t-complex|\bcct\b|prefoldin|co-chaperone"), None),
    ("GTPase/small G protein", re.compile(r"\bgtpase|\bgtp-binding|small g|\brab\d*\b|\bras\b|\bran\b|\barf\d*\b|"
                                          r"\brho\b|\bsar1|\bgtp.binding|\bgef\b|\bgap\b|rab-"), re.compile(r"\b3\.6\.5\.")),
    ("transcription factor/AP2", re.compile(r"\bap2\b|ap2 domain|apetala|transcription factor|transcriptional regulator|"
                                            r"myb|homeobox|zinc finger.*transcription|bromodomain|chromatin remodel|"
                                            r"histone acetyltransferase|histone deacetylase|rna polymerase ii"), None),
    ("DNA replication/repair", re.compile(r"dna replication|dna repair|dna polymerase|dna helicase|\bdna ligase|"
                                          r"topoisomerase|\bmcm\b|\bmini.?chromosome|recombination|mismatch repair|"
                                          r"excision repair|\brad\d+|primase|\bpcna\b|\bdna.directed dna"),
     re.compile(r"\b(2\.7\.7\.7|5\.6\.2\.[12]|6\.5\.1\.[12])\b")),
    ("translation", re.compile(r"translation|ribosomal protein|\beif\d|\beef\d|elongation factor|initiation factor|"
                               r"trna synthetase|aminoacyl.trna|\b[0-9]+s ribosom|ribosomal"), re.compile(r"\b6\.1\.1\.\d+\b")),
    ("RNA-binding", re.compile(r"rna.binding|rna recognition|\brrm\b|\bkh domain|\bpuf\b|pumilio|rna helicase|"
                               r"dead.box|\bdexd|\bsm\b domain|splicing|spliceosom|ribonucleoprotein|mrna|"
                               r"ribosome biogenesis|nucleolar|exosome|\bhnrnp"), re.compile(r"\b3\.6\.4\.13\b")),
    ("cytoskeleton/motor", re.compile(r"tubulin|actin|myosin|kinesin|dynein|dynamin|\bcoronin|profilin|formin|"
                                      r"cofilin|\bconoid|microtubule|intermediate filament|cytoskelet|centrin|"
                                      r"gliding|inner membrane complex|\bimc\d"), re.compile(r"\b3\.6\.4\.(1|2|3)\b")),
    ("transporter/channel", re.compile(r"transporter|\bchannel|permease|symporter|antiporter|\bpump\b|\babc\b|"
                                       r"atpase.*transporting|exchanger|porin|aquaporin|major facilitator|\bmfs\b|"
                                       r"solute carrier|\bslc\d|carrier protein|translocase|\batp.binding cassette"),
     re.compile(r"\b(7\.\d+\.\d+\.\d+|3\.6\.3\.\d+)\b")),
]
_UNKNOWN_PRODUCT = re.compile(r"hypothetical|uncharacteri[sz]ed|unspecified|^$|putative protein$|^protein$|^conserved$|"
                              r"domain.containing protein$|containing protein$|^unknown$")


def classify_function(product, interpro_desc, ec_number) -> str:
    """First matching class by FUNCTION_RULES precedence; see module notes. Order of the final classes:
    secreted (product name only) > FUNCTION_RULES in order > metabolic enzyme (EC present) > other
    (has an InterPro description or a descriptive product) > unknown."""
    prod = product if isinstance(product, str) else ""
    desc = interpro_desc if isinstance(interpro_desc, str) else ""
    ec = ec_number if isinstance(ec_number, str) else ""
    if _SECRETED_PRODUCT.search(prod):
        return "rhoptry/microneme/dense-granule secreted"
    text = f"{prod} {desc} {ec}".lower()
    for cls, pat, ecpat in FUNCTION_RULES:
        if pat.search(text) or (ecpat is not None and ec and ecpat.search(ec)):
            return cls
    if ec.strip():
        return "metabolic enzyme"
    if desc.strip() or (prod.strip() and not _UNKNOWN_PRODUCT.search(prod.strip().lower())):
        return "other"
    return "unknown"


def function_labels(nodes: pd.DataFrame) -> pd.DataFrame:
    """One function class per gene (`classify_function` on product, InterPro text and EC number), as (gene_id, value)."""
    vals = [classify_function(p, d, e) for p, d, e in zip(nodes["product"], nodes["interpro_desc"], nodes["ec_number"])]
    return pd.DataFrame({"gene_id": nodes["gene_id"].values, "value": vals})


# ----------------------------------------------------------------------------------------- 4. structural
_STOP = set("""domain domains protein proteins containing family superfamily putative hypothetical like type related
 subunit region terminal c n repeat repeats binding factor associated specific homologous uncharacterized unspecified
 product the and of to in for with a an or beta alpha gamma ii i iii iv member group class central middle site
 conserved fold structure motif sequence putative""".split())


def _words(*texts) -> set[str]:
    out = set()
    for t in texts:
        if isinstance(t, str):
            out |= {w for w in re.findall(r"[a-z][a-z0-9\-]{2,}", t.lower()) if w not in _STOP}
    return out


def structural_labels(nodes: pd.DataFrame, clusters: pd.DataFrame, plddt: dict[str, float],
                      min_cluster: int = MIN_CLUSTER) -> pd.DataFrame:
    """clusters: DataFrame(rep, member) from foldseek. Genes with no whole model -> None.
    Clusters are numbered by decreasing size and named '<top word> (S<k>)'."""
    info = nodes.set_index("gene_id")
    members = clusters.groupby("rep")["member"].apply(list)
    members = members.loc[members.map(len).sort_values(ascending=False, kind="stable").index]
    label, cid, csize = {}, {}, {}
    k = 0
    for rep, mem in members.items():
        n = len(mem)
        if n < min_cluster:
            name = "singleton/small"
        else:
            k += 1
            cnt = Counter()
            for g in mem:
                if g in info.index:
                    cnt.update(_words(info.at[g, "interpro_desc"], info.at[g, "product"]))
            top = [w for w, c in cnt.most_common(1) if c >= max(2, 0.1 * n)]
            name = f"{top[0] if top else 'unannotated'} (S{k:03d})"
        for g in mem:
            label[g], cid[g], csize[g] = name, rep, n
    gid = nodes["gene_id"]
    return pd.DataFrame({"gene_id": gid.values,
                         "value": [label.get(g) for g in gid],
                         "cluster_rep": [cid.get(g) for g in gid],
                         "cluster_size": [csize.get(g) for g in gid],
                         "mean_plddt": [plddt.get(g) for g in gid],
                         "low_plddt": [(plddt[g] < LOW_PLDDT) if g in plddt and plddt[g] is not None else None for g in gid]})


def counts(df: pd.DataFrame) -> dict:
    """Genes per label value, missing values counted as "None"; the numbers written into each sidecar."""
    vc = df["value"].fillna("None").value_counts()
    return {str(k): int(v) for k, v in vc.items()}


def write_sidecar(path: str, **kw) -> None:
    """Write a label's metadata (name, evidence, sources, method, counts) as the JSON sidecar beside its table."""
    with open(path, "w") as fh:
        json.dump(kw, fh, indent=2)


# ------------------------------------------------------------------------------------------------ build
NODES = "/media/carruthers/mnt1/parascape_data/stage-0.0.15.0/nodes.parquet"
STRUCTURES = "/media/carruthers/mnt2/parascape/network_browser/structures.json"
OUT = "/media/carruthers/mnt2/parascape/site_labels"

SRC_INTERPRO = {"name": "InterPro", "citation": "Paysan-Lafosse T et al. InterPro in 2022. Nucleic Acids Res 2023",
                "pmid": "36350672", "url": "https://www.ebi.ac.uk/interpro/"}
SRC_PFAM = {"name": "Pfam", "citation": "Mistry J et al. Pfam: the protein families database in 2021. Nucleic "
            "Acids Res 2021", "pmid": "33125078", "url": "https://www.ebi.ac.uk/interpro/entry/pfam/"}
SRC_FOLDSEEK = {"name": "Foldseek", "citation": "van Kempen M et al. Fast and accurate protein structure search "
                "with Foldseek. Nat Biotechnol 2024", "pmid": "37156916", "url": "https://github.com/steineggerlab/foldseek"}
SRC_AFDB = {"name": "AlphaFold DB", "citation": "Varadi M et al. AlphaFold Protein Structure Database in 2024. "
            "Nucleic Acids Res 2024", "pmid": "37933859", "url": "https://alphafold.ebi.ac.uk/"}
SRC_STAGE = [
    {"name": "GSE108740 (tachyzoite / in vivo tissue cyst RNA-seq)", "citation": "Ramakrishnan C et al., An "
     "experimental genetically attenuated live vaccine to prevent transmission of Toxoplasma gondii by cats. "
     "Sci Rep 2019", "pmid": "30728393", "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108740"},
    {"name": "GSE206344 (oocyst sporulation series RNA-seq)", "citation": "GEO series GSE206344 (no PMID recorded "
     "in parascape/datasets.py)", "pmid": None, "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206344"},
]


def build(out=OUT, nodes_path=NODES, cluster_tsv=None, runtime=None) -> dict:
    """Write all four labels and their sidecars into `out` from the nodes table; returns the counts per label.

    Workstation build step (the default paths are the workstation ones); the tables it writes are what
    the web page and the inference read, so it is not needed to use the labels.
    """
    import os
    nodes = pd.read_parquet(nodes_path)
    nodes["gene_id"] = nodes["gene_id"].astype(str)
    summary = {}

    def save(name, df, sidecar):
        df.to_parquet(os.path.join(out, f"{name}.parquet"), index=False)
        sidecar["counts"] = counts(df)
        write_sidecar(os.path.join(out, f"{name}.json"), **sidecar)
        summary[name] = sidecar["counts"]

    save("stage", stage_labels(nodes), dict(
        name="Life-cycle stage", evidence="derived from bulk RNA-seq expression (not an independent measurement)",
        sources=SRC_STAGE,
        method="parascape.cellcycle.stage_enrichment: expr_tachy (tachyzoite), expr_cyst (bradyzoite), "
               "expr_sporulated (oocyst) are z-scored across genes; the stage with the highest z is the label if "
               "it leads the runner-up by >= 0.5 z (MIN_MARGIN), else None. Value = stage_enriched_derived, "
               "margin = stage_margin_derived. Oocyst dominates because it correlates only ~0.3 with the other "
               "two stages, whereas tachyzoite/bradyzoite correlate at 0.89."))
    long = domain_long(nodes)
    long.to_parquet(os.path.join(out, "seq_domain_long.parquet"), index=False)
    save("seq_domain", domain_summary(nodes, long), dict(
        name="Sequence domain (InterPro family)", evidence="InterPro/Pfam domain annotation of the protein sequence",
        sources=[SRC_INTERPRO, SRC_PFAM],
        method=f"nodes interpro_id/interpro_desc/pfam_id split on ';' into seq_domain_long.parquet (gene_id, "
               f"domain_id, domain_name, source; Pfam rows carry no name). Summary = for each gene the InterPro "
               f"entry that occurs in the most proteome genes, among entries in >= {MIN_FAMILY_GENES} genes; "
               f"genes with domains but none of those -> 'other domain'; no InterPro entry -> None. "
               f"Long table rows: {len(long)}"))
    save("function_class", function_labels(nodes), dict(
        name="Function class", evidence="rule-based from product name, InterPro descriptions and EC numbers "
        "(no GO column exists in the nodes table)", sources=[SRC_INTERPRO],
        method="First matching rule wins. Order: secreted (product name ROP/RON/MIC/GRA or rhoptry/"
               "microneme/dense granule) > " + " > ".join(c for c, _, _ in FUNCTION_RULES) +
               " > metabolic enzyme (any EC) > other (has a domain or descriptive product) > unknown. Regexes "
               "in parascape/gene_class_labels.py FUNCTION_RULES."))
    if cluster_tsv:
        meta = json.load(open(STRUCTURES))["genes"]
        plddt = {k: v.get("plddt") for k, v in meta.items() if v.get("kind") == "whole"}
        cl = pd.read_csv(cluster_tsv, sep="\t", header=None, names=["rep", "member"])
        for c in ("rep", "member"):
            cl[c] = cl[c].astype(str).str.replace(r"\.(cif|pdb)(\.gz)?$", "", regex=True)
        save("struct_domain", structural_labels(nodes, cl, plddt), dict(
            name="Structural domain (3D)", evidence="Foldseek structural clustering of predicted whole-protein models",
            sources=[SRC_FOLDSEEK, SRC_AFDB],
            method="foldseek easy-cluster (default coverage/e-value) on the per-gene chosen models with "
                   "kind == 'whole' in network_browser/structures.json (AlphaFold DB / AF3 stitched). Clusters "
                   f"< {MIN_CLUSTER} genes -> 'singleton/small'; others named '<most common informative "
                   "InterPro/product word> (Snnn)', numbered by size. Genes without a whole model -> None. "
                   f"mean_plddt and low_plddt (< {LOW_PLDDT}) columns flag poor models, which are kept. "
                   f"Runtime: {runtime}"))
    return summary


if __name__ == "__main__":
    import sys
    print(json.dumps(build(cluster_tsv=sys.argv[1] if len(sys.argv) > 1 else None,
                           runtime=sys.argv[2] if len(sys.argv) > 2 else None), indent=1))
