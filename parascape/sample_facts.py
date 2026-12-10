"""Checks that need no reads: everything instruction 126 can ask of the values already kept for every run.

The read checks (parascape.strain_check) run while a run's FASTQ exists. These run on the kept quantifications, so
they cover every processed run -- including the ~2,700 whose reads were deleted long ago -- and they are recomputed
whenever the values change. Each check is one section of the same fingerprint and one column group of
catalogue/sample_facts.tsv, with a confidence and an explicit 'not applicable' where a run cannot support it.

* ``stage``      parasite life-cycle stage from the published marker genes (bradyzoite / tachyzoite markers and
                 their sources are the curated set of parascape.distinguishing, not a second copy).
* ``host_sex``   XIST against the Y-linked genes of the host reads (human and mouse).
* ``knockout``   a gene named in the sample's own title ("AP2XII-1 iKD", "dbfd2", "TGGT1_245740 knockout") whose
                 expression is near zero while the study's other runs express it -- the deletion the label claims.
* ``identity``   how each run's expression profile relates to the other runs of its study: duplicates (two runs
                 with the same numbers), replicate groups, and a run that sits closer to another group than to its
                 own (a possible label swap).

CLI::

    python -I parascape/sample_facts.py run [--study GSE...] [--out catalogue/sample_facts.tsv]
    python -I parascape/sample_facts.py progress
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
from pathlib import Path
import re
import sys
import time

import numpy as np

STORE = Path(os.environ.get('PARASCAPE_OMICS', '/nas_mnt/carruthers/Einar/parascape_omics'))
PF_STORE = Path('/nas_mnt/carruthers/Einar/parascape_omics_plasmodium')
RESULTS = STORE / 'catalogue' / 'sample_facts.tsv'
VERSION = '1'
#: The competitive build that carries parasite and host rows together.
QUANT = 'salmon_ME49_host'
HOST_PREFIX = 'HOST:'
#: Host sex genes (Ensembl gene ids, as the tx2gene of the competitive reference writes them).
SEX_GENES = {'human': {'XIST': 'ENSG00000229807', 'RPS4Y1': 'ENSG00000129824', 'DDX3Y': 'ENSG00000067048',
                       'EIF1AY': 'ENSG00000198692', 'KDM5D': 'ENSG00000012817', 'UTY': 'ENSG00000183878'},
             'mouse': {'Xist': 'ENSMUSG00000086503', 'Ddx3y': 'ENSMUSG00000069045',
                       'Eif2s3y': 'ENSMUSG00000069049', 'Uty': 'ENSMUSG00000068457',
                       'Kdm5d': 'ENSMUSG00000056673'}}
SEX_MIN_TPM = 1.0
#: A knockout claim needs the gene to be clearly expressed in the study's other runs and clearly absent here.
KO_MIN_OTHER_TPM = 5.0
KO_MAX_RATIO = 0.1
#: Two runs are duplicates when their profiles agree this well (Spearman over the parasite rows).
DUPLICATE_RHO = 0.9995
MIN_GENES = 500
#: Bradyzoite-marker median below which a culture is a plain tachyzoite culture. Measured on this corpus
#: (2026-12-08): RH tachyzoites 5.8 TPM, a type II (ME49) tachyzoite culture 11-34 TPM -- type II lines convert
#: spontaneously, so their baseline is higher -- an auxin-induced ME49 culture 26-203 TPM, and an
#: alkaline-stressed bradyzoite 1,140 TPM. The absolute call therefore cannot separate a type II tachyzoite
#: culture from an early conversion on its own, which is why the within-study contrast is reported beside it.
STAGE_BRADY_OFF = 20.0
#: A run is 'induced' when its bradyzoite markers sit this many times above its own study's median.
STAGE_INDUCED = 2.0


def log(msg: str) -> None:
    """Print a message with the current time."""
    print(time.strftime('%H:%M:%S'), msg, flush=True)


def _stage_markers() -> dict:
    """The curated stage markers of parascape.distinguishing: gene -> (name, stages, source)."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from parascape.distinguishing import STAGE_LITERATURE
    return dict(STAGE_LITERATURE)


_T2G = {}
#: Competitive builds, in the order they are looked for: a Toxoplasma run has ME49_host, a Plasmodium run its own
#: species' build. The parasite and the host rows are told apart by the reference's own transcript table, not by
#: the shape of the identifier.
QUANT_BUILDS = ('salmon_ME49_host', 'salmon_Pf3D7_host', 'salmon_PvP01_host', 'salmon_PbANKA_host',
                'salmon_Py17X_host', 'salmon_PcAS_host', 'salmon_PkH_host', 'salmon_PcyB_host')


def quant_dir(run_dir: Path) -> str | None:
    """The competitive build this run was quantified against (parasite + host in one table)."""
    return next((q for q in QUANT_BUILDS if (run_dir / q / 'quant.sf.gz').exists()), None)


def _t2g_for(build: str) -> dict:
    """Transcript -> gene, from the reference's own table; host genes keep the HOST: prefix so the two kingdoms
    can be told apart. Read once per reference per process."""
    ref = build[len('salmon_'):]
    if ref in _T2G:
        return _T2G[ref]
    for base in (STORE / 'references' / ref, STORE / 'references' / 'Plasmodium' / ref,
                 PF_STORE / 'references' / ref):
        p = base / 'tx2gene.tsv'
        if p.exists():
            m = {}
            with open(p) as fh:
                for line in fh:
                    a, _, b = line.rstrip('\n').partition('\t')
                    if b:
                        m[a] = b
            _T2G[ref] = m
            return m
    _T2G[ref] = {}
    return _T2G[ref]


def run_tpm(run_dir: Path, quant: str | None = None) -> tuple:
    """(parasite gene -> TPM, host gene -> TPM) for one run, in a single pass over its kept salmon table."""
    quant = quant or quant_dir(run_dir)
    if not quant:
        return {}, {}
    t2g = _t2g_for(quant)
    par, host = {}, {}
    with gzip.open(run_dir / quant / 'quant.sf.gz', 'rt') as fh:
        next(fh)
        for line in fh:
            f = line.split('\t')
            tpm = float(f[3])
            if not tpm:
                continue
            g = t2g.get(f[0])
            if g is None:
                g = f[0].split('-t')[0].split('.R')[0]
                par[g] = par.get(g, 0.0) + tpm
            elif g.startswith(HOST_PREFIX):
                g = g[len(HOST_PREFIX):].split('.')[0]
                host[g] = host.get(g, 0.0) + tpm
            else:
                par[g] = par.get(g, 0.0) + tpm
    return par, host


# ------------------------------------------------------------------------------------------------ stage
def stage_vs_study(mine: float | None, study_medians: list) -> dict:
    """The run's bradyzoite score against its own study: the strongest signal when a study holds both an induced
    arm and its control, and the only one that separates a type II tachyzoite culture from an early conversion."""
    vals = [v for v in study_medians if v is not None]
    if mine is None or len(vals) < 3:
        return {'call': 'not applicable', 'evidence': 'fewer than three runs with markers in this study'}
    med = float(np.median(vals))
    fold = (mine + 1) / (med + 1)
    return {'study_median_bradyzoite_tpm': round(med, 2), 'fold_vs_study': round(fold, 2),
            'call': 'induced' if fold >= STAGE_INDUCED else 'below its study' if fold <= 1 / STAGE_INDUCED
            else 'at its study baseline',
            'evidence': f'bradyzoite markers {fold:.1f}x its study median ({mine:.1f} against {med:.1f} TPM)'}


def stage_call(tpm: dict, markers: dict) -> dict:
    """Bradyzoite or tachyzoite from the published markers: each marker's share of the parasite transcriptome is
    ranked against the other runs is not needed -- the call uses the marker set's own balance, so one run is
    enough: the median TPM of the bradyzoite markers against the median of the tachyzoite markers."""
    brady = {g: (v[0], tpm.get(g, 0.0)) for g, v in markers.items() if 'bradyzoite' in v[1]}
    tachy = {g: (v[0], tpm.get(g, 0.0)) for g, v in markers.items() if 'tachyzoite' in v[1]}
    seen = sum(1 for g in list(brady) + list(tachy) if g in tpm)
    out = {'markers_seen': seen, 'markers_in_set': len(brady) + len(tachy),
           'bradyzoite_markers': {n: round(v, 2) for n, v in brady.values()},
           'tachyzoite_markers': {n: round(v, 2) for n, v in tachy.values()},
           'source': 'parascape.distinguishing.STAGE_LITERATURE (per-gene published direction and citation)'}
    if seen < 6 or not tpm:
        return {**out, 'call': 'undetermined', 'evidence': f'{seen} of {out["markers_in_set"]} markers measured'}
    b = float(np.median([v for _n, v in brady.values()]))
    t = float(np.median([v for _n, v in tachy.values()]))
    ratio = (b + 1) / (t + 1)
    out.update(bradyzoite_median_tpm=round(b, 2), tachyzoite_median_tpm=round(t, 2), ratio=round(ratio, 3))
    # Anchors measured on this corpus (2026-12-08): an RH tachyzoite culture (SRR17053200) has the bradyzoite
    # markers at a median of 5.8 TPM and a ratio of 0.004; an alkaline-stressed ME49 bradyzoite (SRR40174701) has
    # them at 1,140 TPM, ratio 13.6; an auxin-induced culture part-way through conversion (SRR18790574) has them
    # at 53 TPM while SAG1 is still 10,000 TPM -- both programmes on at once, which is its own answer.
    if ratio >= 2:
        call, why = 'bradyzoite', 'the bradyzoite programme dominates'
    elif b < STAGE_BRADY_OFF:
        call, why = 'tachyzoite', 'the bradyzoite markers are at tachyzoite baseline'
    else:
        call, why = 'converting', 'the bradyzoite markers are induced while the tachyzoite programme is still on'
    return {**out, 'call': call,
            'evidence': f'{why}: bradyzoite markers median {b:.1f} TPM, tachyzoite markers {t:.1f} TPM '
                        f'(ratio {ratio:.2f}; bradyzoite at ratio >= 2, tachyzoite below {STAGE_BRADY_OFF} TPM)'}


# ------------------------------------------------------------------------------------------------ host cell type
#: Marker genes per host cell type, by gene symbol (resolved to Ensembl ids from the competitive reference's own
#: transcript headers, so no external identifier mapping is needed). The sets are the canonical markers of each
#: lineage as given by the Human Protein Atlas single-cell type sections (v23) and the PanglaoDB marker lists
#: (2020-03-27 release), trimmed to markers both resources agree on.
CELL_TYPE_MARKERS = {
    'fibroblast': ['COL1A1', 'COL1A2', 'COL3A1', 'COL5A1', 'FN1', 'LUM', 'DCN', 'THY1', 'PDGFRB', 'POSTN'],
    'epithelial': ['EPCAM', 'CDH1', 'KRT8', 'KRT18', 'KRT19', 'CLDN4', 'CLDN7'],
    'kidney epithelium': ['PAX8', 'PAX2', 'LHX1', 'SLC34A1', 'CDH16', 'WT1'],
    'macrophage or monocyte': ['CD68', 'CD14', 'CSF1R', 'AIF1', 'MRC1', 'LYZ', 'ITGAM', 'MSR1', 'C1QA', 'C1QB'],
    'dendritic cell': ['ITGAX', 'CD1C', 'FLT3', 'ZBTB46', 'BATF3', 'CCR7'],
    'neuron': ['RBFOX3', 'SNAP25', 'SYT1', 'MAP2', 'TUBB3', 'NEFL', 'SYN1', 'STMN2'],
    'astrocyte': ['GFAP', 'AQP4', 'SLC1A3', 'ALDH1L1', 'S100B', 'SLC1A2'],
    'microglia': ['P2RY12', 'TMEM119', 'CX3CR1', 'TREM2', 'SALL1'],
    'muscle': ['MYH3', 'DES', 'ACTA1', 'MYOG', 'TNNT2', 'TTN', 'MYL1'],
    'enterocyte or intestinal organoid': ['VIL1', 'CDX2', 'LGR5', 'MUC2', 'FABP2', 'OLFM4', 'TFF3'],
    'hepatocyte': ['ALB', 'APOA1', 'APOB', 'TTR', 'SERPINA1', 'CYP3A4', 'HNF4A', 'FGA'],
    'erythrocyte': ['HBB', 'HBA1', 'HBA2', 'ALAS2', 'SLC4A1', 'GYPA', 'AHSP'],
    'lymphocyte': ['CD3E', 'CD3D', 'CD2', 'MS4A1', 'CD19', 'IL7R', 'LCK'],
    'endothelium': ['PECAM1', 'CDH5', 'VWF', 'KDR', 'TEK'],
}
TISSUE_SETS = {
    'brain': ['neuron', 'astrocyte', 'microglia'],
    'intestine': ['enterocyte or intestinal organoid', 'epithelial', 'lymphocyte'],
    'liver': ['hepatocyte', 'endothelium', 'macrophage or monocyte'],
    'spleen or lymph node': ['lymphocyte', 'macrophage or monocyte', 'dendritic cell'],
    'blood': ['erythrocyte', 'lymphocyte', 'macrophage or monocyte'],
}
#: Mouse symbols that differ from the human ones.
MARKER_ALIASES = {'mouse': {'LYZ': 'LYZ2', 'SERPINA1': 'SERPINA1A', 'CYP3A4': 'CYP3A11', 'HBB': 'HBB-BS',
                            'HBA1': 'HBA-A1', 'HBA2': 'HBA-A2', 'CD1C': None}}
#: Host genes that must be measured before the cell type is called at all.
CELL_TYPE_MIN_HOST_GENES = 2000
#: The top type must beat the second by this factor; below it the answer is the two of them.
CELL_TYPE_MARGIN = 2.0
#: A type counts as present (for the tissue question) at this share of the top type's score.
CELL_TYPE_PRESENT = 0.25
_SYMBOLS = {}


def host_symbols() -> dict:
    """species -> {GENE SYMBOL: Ensembl gene id}, from the host transcript headers of the competitive reference."""
    global _SYMBOLS
    if _SYMBOLS:
        return _SYMBOLS
    cache = STORE / 'references' / 'strain_panel' / 'host_symbols.json'
    if cache.exists():
        _SYMBOLS = json.loads(cache.read_text())
        return _SYMBOLS
    out = {}
    for f, species in (('Homo_sapiens.GRCh38.cdna.all.fa.gz', 'human'),
                       ('Mus_musculus.GRCm39.cdna.all.fa.gz', 'mouse')):
        with gzip.open(STORE / 'references' / 'ME49_host' / f, 'rt') as fh:
            for line in fh:
                if not line.startswith('>'):
                    continue
                m = re.search(r'gene_symbol:(\S+)', line)
                g = re.search(r'gene:(\S+)', line)
                if m and g:
                    out.setdefault(species, {}).setdefault(m.group(1).upper(), g.group(1).split('.')[0])
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(out))
    _SYMBOLS = out
    return out


def cell_type_call(host: dict, species: str) -> dict:
    """Host cell type or tissue from the host reads' own expression: each lineage's markers as a share of the host
    transcriptome, the top type, the margin over the second, and whether several lineages are present at once (a
    tissue rather than a cell line)."""
    syms = host_symbols().get(species if species in ('human', 'mouse') else 'human', {})
    alias = MARKER_ALIASES.get(species, {})
    n_genes = sum(1 for v in host.values() if v > 0)
    total = sum(host.values()) or 1.0
    out = {'host_genes_measured': n_genes, 'species': species,
           'source': 'Human Protein Atlas single-cell type sections (v23) and PanglaoDB marker lists '
                     '(2020-03-27), markers both agree on; symbols resolved from the reference transcript headers',
           'rule': f'top type named when it beats the second by {CELL_TYPE_MARGIN}x; a type counts as present at '
                   f'{CELL_TYPE_PRESENT:.0%} of the top; tissue when a tissue set has all its lineages present'}
    if n_genes < CELL_TYPE_MIN_HOST_GENES:
        return {**out, 'call': 'not applicable',
                'evidence': f'{n_genes} host genes measured (< {CELL_TYPE_MIN_HOST_GENES}): too few host reads'}
    scores, detail = {}, {}
    for t, markers in CELL_TYPE_MARKERS.items():
        vals, seen = [], {}
        for sym in markers:
            s2 = alias.get(sym, sym)
            if s2 is None:
                continue
            gid = syms.get(str(s2).upper())
            v = host.get(gid, 0.0) if gid else 0.0
            if gid:
                vals.append(v)
                seen[sym] = round(v, 1)
        if len(vals) >= 4:
            scores[t] = 1e6 * float(np.median(vals)) / total
            detail[t] = seen
    if not scores:
        return {**out, 'call': 'undetermined', 'evidence': 'no marker set could be scored'}
    ranked = sorted(scores.items(), key=lambda x: -x[1])
    top, second = ranked[0], (ranked[1] if len(ranked) > 1 else (None, 0.0))
    margin = (top[1] + 1) / (second[1] + 1)
    present = [t for t, v in ranked if v >= CELL_TYPE_PRESENT * top[1] and v > 0]
    tissue = next((name for name, parts in TISSUE_SETS.items() if all(p in present for p in parts)), None)
    out.update(scores={t: round(v, 1) for t, v in ranked}, top=top[0], top_score=round(top[1], 1),
               second=second[0], margin=round(margin, 2), present=present, markers=detail.get(top[0]),
               tissue=tissue)
    if tissue:
        return {**out, 'call': f'{tissue} tissue',
                'evidence': f'{", ".join(TISSUE_SETS[tissue])} all present: {tissue} tissue rather than one cell '
                            f'type (top {top[0]}, {top[1]:.0f} per million)'}
    if margin >= CELL_TYPE_MARGIN:
        return {**out, 'call': top[0],
                'evidence': f'{top[0]} markers at {top[1]:.0f} per million, {margin:.1f}x the next '
                            f'({second[0]}, {second[1]:.0f})'}
    return {**out, 'call': f'{top[0]} or {second[0]}',
            'evidence': f'{top[0]} {top[1]:.0f} and {second[0]} {second[1]:.0f} per million are too close '
                        f'({margin:.1f}x) to separate'}


# ------------------------------------------------------------------------------------------------ host sex
def sex_call(host: dict) -> dict:
    """Host sex from XIST and the Y-linked genes of the host reads."""
    out = {'thresholds': {'min_tpm': SEX_MIN_TPM}}
    best = None
    for species, genes in SEX_GENES.items():
        vals = {n: round(host.get(g, 0.0), 2) for n, g in genes.items()}
        total = sum(vals.values())
        if best is None or total > best[1]:
            best = (species, total, vals)
    species, _tot, vals = best
    xist = next(v for n, v in vals.items() if n.lower() == 'xist')
    y = {n: v for n, v in vals.items() if n.lower() != 'xist'}
    y_on = sum(1 for v in y.values() if v >= SEX_MIN_TPM)
    out.update(species=species, xist_tpm=xist, y_genes_tpm=y, y_genes_expressed=y_on)
    if not host:
        return {**out, 'call': 'not applicable', 'evidence': 'no host reads in this run'}
    if y_on >= 2:
        return {**out, 'call': 'male', 'evidence': f'{y_on} Y genes expressed (XIST {xist:.1f} TPM)'}
    if xist >= SEX_MIN_TPM and y_on == 0:
        return {**out, 'call': 'female', 'evidence': f'XIST {xist:.1f} TPM, no Y gene expressed'}
    return {**out, 'call': 'undetermined',
            'evidence': f'XIST {xist:.1f} TPM, {y_on} Y genes expressed (a cell line can lose Y or XIST)'}


# ------------------------------------------------------------------------------------------------ knockout
#: What the label claims, and whether the transcript should disappear at all. A deletion removes the gene and a
#: Tet/ATc or promoter knockdown removes its transcription, so both should show the mRNA gone. An auxin
#: (AID / mAID / IAA), destabilisation-domain (DD / Shield) or other degron line removes the PROTEIN and leaves
#: the transcript in place, so calling those "still expressed" would be wrong and they are not checked.
KO_DELETION = r'(?:\bKO\b|\bknock[\- ]?out|\bnull\b|\bdKO\b|\bcKO\b|∆|Δ|\bdelta\b)'
KO_TRANSCRIPTIONAL = r'(?:\bATc\b|\btet\b|\bTATi\b|\biKD\b|\bknock[\- ]?down\b|\bKD\b|\bDiCre\b|\brapamycin\b)'
KO_PROTEIN_LEVEL = r'(?:\bm?AID\b|\bIAA\b|\bauxin\b|\bTIR1\b|\bDD\b|\bShield\b|\bFKBP\b|degron)'
#: Whether the system was switched on in this sample.
KO_INDUCED = r'(?:\+\s*(?:IAA|aux|ATc|Shield|Rap)|\bIAA[\- _]?\d|\bATc[\- _]?\d|auxin|\binduced\b)'
KO_NOT_INDUCED = (r'(?:\bUT\b|\buntreated\b|-\s*(?:IAA|aux|ATc|Shield|Rap)|\bDMSO\b|\bvehicle\b|\bEtOH\b'
                  r'|\b0\s*h\b|\bcontrol\b|\bWT\b|wild[\- ]?type)')


_KO_WORDS = f'(?:{KO_DELETION}|{KO_TRANSCRIPTIONAL}|{KO_PROTEIN_LEVEL})'


def _words(title: str) -> str:
    """An underscore is a word character, so "KD_ATc_24h" hides every word boundary: titles are read with
    underscores turned into spaces."""
    return (title or '').replace('_', ' ')


def ko_kind(title: str) -> tuple:
    """(what the label claims, whether it was switched on, whether the transcript should be gone)."""
    t = _words(title)
    protein = re.search(KO_PROTEIN_LEVEL, t, re.I) is not None
    deletion = re.search(KO_DELETION, t, re.I) is not None
    transcriptional = re.search(KO_TRANSCRIPTIONAL, t, re.I) is not None
    induced = re.search(KO_INDUCED, t, re.I) is not None
    not_induced = re.search(KO_NOT_INDUCED, t, re.I) is not None
    # an auxin or degron line's transcript stays whatever else the title says, unless the gene is also deleted
    kind = ('deletion' if deletion else 'protein-level knockdown' if protein
            else 'transcriptional knockdown' if transcriptional else None)
    state = 'induced' if induced and not not_induced else 'not induced' if not_induced else 'unstated'
    expect_gone = kind == 'deletion' or (kind == 'transcriptional knockdown' and state != 'not induced')
    return kind, state, expect_gone


def ko_candidates(title: str, names: dict) -> list:
    """Genes a sample title claims are deleted or knocked down: an ME49/GT1 gene id, or a gene name from the
    store's own name table, appearing beside a knockout word."""
    if not title:
        return []
    found = []
    for m in re.finditer(r'(TG(?:ME49|GT1|VEG)_\d+[A-Z]?)', title):
        found.append(m.group(1))
    low = _words(title).lower()
    for name, gene in names.items():
        if len(name) < 4:
            continue
        i = low.find(name.lower())
        if i < 0:
            continue
        near = _words(title)[max(0, i - 12):i + len(name) + 14]
        if re.search(_KO_WORDS, near):
            found.append(gene)
    return sorted(set(found))


def ko_call(run: str, title: str, tpm: dict, others: dict, names: dict) -> dict:
    """Is the gene the label says is gone actually absent? `others`: run -> gene TPM for the study's other runs.
    Only a deletion, or a transcriptional knockdown that was switched on, should show the transcript gone; an
    auxin or destabilisation-domain line removes the protein and is reported as such, never as a mismatch."""
    cands = ko_candidates(title, names)
    kind, state, expect_gone = ko_kind(title)
    out = {'claimed': cands, 'title': (title or '')[:160], 'kind': kind, 'induction': state,
           'transcript_expected_gone': expect_gone}
    if not cands:
        return {**out, 'call': 'not applicable', 'evidence': 'no knockout named in the sample title'}
    if not expect_gone:
        why = ('a degron line: the protein is removed and the transcript is expected to stay'
               if kind == 'protein-level knockdown' else
               'the system was not switched on in this sample' if state == 'not induced' else
               'the label names a gene but no deletion or knockdown')
        return {**out, 'call': 'not applicable', 'evidence': why,
                'measured': {g: round(tpm.get(g, 0.0), 2) for g in cands}}
    if not others:
        return {**out, 'call': 'undetermined', 'evidence': 'no other run of this study to compare with'}
    checks = {}
    for g in cands:
        mine = tpm.get(g, 0.0)
        rest = [v.get(g, 0.0) for v in others.values()]
        high = float(np.median([x for x in rest])) if rest else 0.0
        if high < KO_MIN_OTHER_TPM:
            checks[g] = {'tpm': round(mine, 2), 'other_runs_median_tpm': round(high, 2),
                         'call': 'undetermined', 'why': 'the gene is not clearly expressed in this study'}
        else:
            gone = mine <= KO_MAX_RATIO * high
            checks[g] = {'tpm': round(mine, 2), 'other_runs_median_tpm': round(high, 2),
                         'call': 'absent as claimed' if gone else 'still expressed',
                         'why': f'{mine:.1f} vs {high:.1f} TPM in the study\'s other runs'}
    calls = [c['call'] for c in checks.values()]
    call = ('absent as claimed' if calls and all(c == 'absent as claimed' for c in calls) else
            'still expressed' if 'still expressed' in calls else 'undetermined')
    return {**out, 'genes': checks, 'call': call,
            'evidence': f'{kind}, {state}: ' + '; '.join(f'{g}: {c["why"]}' for g, c in checks.items()),
            'rule': f'absent when <= {KO_MAX_RATIO:.0%} of the study median and the others exceed '
                    f'{KO_MIN_OTHER_TPM} TPM; checked only for a deletion or a switched-on transcriptional '
                    f'knockdown, since a degron (AID / IAA / DD / Shield) removes the protein and keeps the '
                    f'transcript, and a knockdown is partial by design'}


def gene_names() -> dict:
    """gene name -> ME49 gene id, from the store's own ToxoDB identity table (names only, no 'N/A')."""
    out = {}
    with open(Path(__file__).with_name('data') / 'toxodb_identity.tsv') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            n = (r.get('gene_name') or '').strip()
            if n and n != 'N/A' and len(n) >= 4:
                out.setdefault(n, r['gene_id'])
    return out


# ------------------------------------------------------------------------------------------------ identity
def spearman(a: np.ndarray, b: np.ndarray) -> float:
    """Spearman rank correlation of two equal-length arrays (0.0 when either is constant)."""
    ra, rb = a.argsort().argsort().astype(float), b.argsort().argsort().astype(float)
    ra -= ra.mean(); rb -= rb.mean()
    d = float(np.sqrt((ra ** 2).sum() * (rb ** 2).sum()))
    return float((ra * rb).sum() / d) if d else 0.0


def identity_calls(profiles: dict, titles: dict) -> dict:
    """Run -> how it sits among the other runs of its study: nearest run, whether a run is a duplicate of
    another (identical numbers), and whether its nearest neighbour belongs to a different condition than its own
    title suggests (a possible label swap, for a person to judge -- never a drop)."""
    runs = sorted(profiles)
    if len(runs) < 2:
        return {r: {'call': 'not applicable', 'evidence': 'only one run with values in this study'} for r in runs}
    genes = sorted(set.intersection(*(set(profiles[r]) for r in runs)))   # parasite rows of every run
    if len(genes) < MIN_GENES:
        return {r: {'call': 'undetermined', 'evidence': f'{len(genes)} shared parasite genes'} for r in runs}
    M = np.log1p(np.array([[profiles[r].get(g, 0.0) for g in genes] for r in runs]))
    rho = np.zeros((len(runs), len(runs)))
    for i in range(len(runs)):
        for j in range(i + 1, len(runs)):
            rho[i, j] = rho[j, i] = spearman(M[i], M[j])
    out = {}

    def group(title: str) -> str:
        t = re.sub(r'[_\-\s]*(?:rep(?:licate)?|r)\s*\d+$', '', (title or '').strip(), flags=re.I)
        return re.sub(r'\d+$', '', t).strip().lower()

    for i, r in enumerate(runs):
        order = np.argsort(-rho[i])
        order = [j for j in order if j != i]
        near, near_rho = runs[order[0]], float(rho[i, order[0]])
        mine, theirs = group(titles.get(r, '')), group(titles.get(near, ''))
        same = [j for j in range(len(runs)) if j != i and group(titles.get(runs[j], '')) == mine]
        own = float(np.median([rho[i, j] for j in same])) if same else None
        rec = {'nearest_run': near, 'nearest_rho': round(near_rho, 5), 'own_group': mine or None,
               'own_group_median_rho': round(own, 5) if own is not None else None,
               'duplicate_of': near if near_rho >= DUPLICATE_RHO else None,
               'rule': f'duplicate at Spearman >= {DUPLICATE_RHO} over {len(genes)} parasite genes; a possible '
                       f'swap when the nearest run is of another condition and beats the own group by 0.01'}
        if rec['duplicate_of']:
            rec.update(call='duplicate', evidence=f'profile identical to {near} (Spearman {near_rho:.5f})')
        elif same and mine and theirs and mine != theirs and near_rho > (own or 0) + 0.01:
            rec.update(call='possible label swap',
                       evidence=f'nearest run {near} is "{theirs}" (Spearman {near_rho:.4f}) while its own group '
                                f'"{mine}" sits at {own:.4f}')
        else:
            rec.update(call='consistent',
                       evidence=f'nearest run {near} (Spearman {near_rho:.4f})'
                                + (f', own group {own:.4f}' if own is not None else ''))
        out[r] = rec
    return out


# ------------------------------------------------------------------------------------------------ the pass
def _plan_rows() -> dict:
    out = {}
    for store in (STORE, PF_STORE):
        p = store / 'catalogue' / 'plan.jsonl'
        if not p.exists():
            continue
        with open(p) as fh:
            for line in fh:
                try:
                    r = json.loads(line)
                except ValueError:
                    continue
                out[r['run_accession']] = r
    return out


def run_study(study_dir: Path, plan: dict, markers: dict, names: dict) -> list:
    """Every value-based check for one study; one row per run."""
    runs = sorted(d for d in study_dir.iterdir() if d.is_dir() and quant_dir(d))
    if not runs:
        return []
    pairs = {d.name: run_tpm(d) for d in runs}
    tpm = {r: p for r, (p, _h) in pairs.items()}
    hosts = {r: h for r, (_p, h) in pairs.items()}
    titles = {d.name: (plan.get(d.name, {}).get('sample_title') or '') for d in runs}
    ident = identity_calls(tpm, titles)
    stages = {d.name: stage_call(tpm[d.name], markers) for d in runs
              if str(quant_dir(d)).startswith('salmon_ME49')}
    med_all = [v.get('bradyzoite_median_tpm') for v in stages.values()]
    for run_, v in stages.items():
        v['in_study'] = stage_vs_study(v.get('bradyzoite_median_tpm'), med_all)
    rows = []
    for d in runs:
        run = d.name
        host = hosts[run]
        others = {r: v for r, v in tpm.items() if r != run}
        st = stages[run] if str(quant_dir(d)).startswith('salmon_ME49') else {
            'call': 'not applicable',
            'evidence': 'the stage markers are the published Toxoplasma set; Plasmodium stages need their own'}
        sx = sex_call(host)
        ko = (ko_call(run, titles[run], tpm[run], others, names)
              if str(quant_dir(d)).startswith('salmon_ME49') else
              {'call': 'not applicable', 'evidence': 'the gene-name table is the ToxoDB one; Plasmodium needs '
                                                     'its own (parascape/data/plasmodb_identity.tsv)'})
        ct = cell_type_call(host, sx.get('species', 'human'))
        res = {'run': run, 'study': study_dir.name, 'source': 'kept quantification', 'version': VERSION,
               'quant': quant_dir(d), 'checked': time.strftime('%Y-%m-%dT%H:%M:%S'), 'sample_title': titles[run],
               'stage': st, 'host_sex': sx, 'host_cell_type': ct, 'knockout': ko,
               'identity': ident.get(run, {}),
               'parasite_genes_measured': sum(1 for v in tpm[run].values() if v > 0),
               'host_genes_measured': sum(1 for v in host.values() if v > 0)}
        add_confidence(res)
        _save_json(d / 'sample_facts.json', res)
        rows.append(summary(res))
    return rows


def add_confidence(res: dict) -> dict:
    """A 0-1 confidence per call. No labelled truth set exists for these yet, so every score is evidence-only and
    says so: the strength of the numbers behind the call, not a measured accuracy."""
    st = res.get('stage') or {}
    if st.get('call') in ('bradyzoite', 'tachyzoite', 'converting'):
        r = st.get('ratio') or 1.0
        ev = (1 - min(1.0, abs(np.log(r) / np.log(5))) if st['call'] == 'converting'
              else min(1.0, abs(np.log(r) / np.log(5))))
        ev *= min(1.0, (st.get('markers_seen') or 0) / 12)
        st['confidence'], st['confidence_basis'] = round(float(ev), 3), 'evidence only (no labelled stage set)'
    sx = res.get('host_sex') or {}
    if sx.get('call') in ('male', 'female'):
        y = sum(1 for v in (sx.get('y_genes_tpm') or {}).values() if v >= SEX_MIN_TPM)
        ev = min(1.0, y / 3) if sx['call'] == 'male' else min(1.0, (sx.get('xist_tpm') or 0) / 10)
        sx['confidence'], sx['confidence_basis'] = round(float(ev), 3), 'evidence only (no labelled sex set)'
    ct = res.get('host_cell_type') or {}
    if ct.get('call') and ct['call'] not in ('not applicable', 'undetermined'):
        ev = min(1.0, (ct.get('margin') or 1.0) / (CELL_TYPE_MARGIN * 2))
        if ' or ' in ct['call']:
            ev = min(ev, 0.5)
        ct['confidence'], ct['confidence_basis'] = round(float(ev), 3), 'evidence only (no labelled cell-type set)'
    ko = res.get('knockout') or {}
    if ko.get('call') in ('absent as claimed', 'still expressed'):
        vals = [(c['tpm'], c['other_runs_median_tpm']) for c in (ko.get('genes') or {}).values()]
        ratio = min(((a + 0.1) / (b + 0.1) for a, b in vals), default=1.0)
        ev = 1 - min(1.0, ratio / KO_MAX_RATIO) if ko['call'] == 'absent as claimed' else min(1.0, ratio / 0.5)
        ko['confidence'], ko['confidence_basis'] = round(float(ev), 3), 'evidence only (no labelled knockout set)'
    idn = res.get('identity') or {}
    if idn.get('call') == 'duplicate':
        idn['confidence'] = round(min(1.0, (idn['nearest_rho'] - DUPLICATE_RHO) / (1 - DUPLICATE_RHO) + 0.5), 3)
        idn['confidence_basis'] = 'evidence only (rank correlation above the duplicate rule)'
    elif idn.get('call') == 'possible label swap':
        gap = (idn.get('nearest_rho') or 0) - (idn.get('own_group_median_rho') or 0)
        idn['confidence'] = round(min(1.0, gap / 0.05), 3)
        idn['confidence_basis'] = 'evidence only (how far the nearest run beats the run\'s own group)'
    return res


def summary(res: dict) -> dict:
    """Flatten one run's calls into a single table row."""
    st, sx, ko, idn, ct = (res.get(k) or {} for k in ('stage', 'host_sex', 'knockout', 'identity',
                                                      'host_cell_type'))
    return {'run': res['run'], 'study': res['study'], 'source': res['source'],
            'sample_title': (res.get('sample_title') or '')[:120],
            'stage': st.get('call', ''), 'stage_ratio': st.get('ratio', ''),
            'stage_in_study': (st.get('in_study') or {}).get('call', ''),
            'stage_fold_vs_study': (st.get('in_study') or {}).get('fold_vs_study', ''),
            'stage_confidence': st.get('confidence', ''), 'stage_evidence': st.get('evidence', ''),
            'host_cell_type': ct.get('call', ''), 'host_cell_type_margin': ct.get('margin', ''),
            'host_cell_type_confidence': ct.get('confidence', ''),
            'host_lineages_present': ','.join(ct.get('present') or []),
            'host_sex': sx.get('call', ''), 'host_sex_species': sx.get('species', ''),
            'host_sex_confidence': sx.get('confidence', ''),
            'knockout': ko.get('call', ''), 'knockout_claimed': ','.join(ko.get('claimed') or []),
            'knockout_confidence': ko.get('confidence', ''), 'knockout_evidence': ko.get('evidence', '')[:160],
            'identity': idn.get('call', ''), 'nearest_run': idn.get('nearest_run', ''),
            'nearest_rho': idn.get('nearest_rho', ''), 'duplicate_of': idn.get('duplicate_of') or '',
            'identity_confidence': idn.get('confidence', ''),
            'parasite_genes_measured': res.get('parasite_genes_measured', ''),
            'host_genes_measured': res.get('host_genes_measured', ''),
            'checked': res.get('checked', ''), 'version': res.get('version', '')}


def _save_json(path: Path, value) -> None:
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=1, default=lambda o: float(o) if isinstance(o, np.floating) else str(o)))
    tmp.replace(path)


def _write_tsv(path: Path, rows: list) -> None:
    cols = list(rows[0]) if rows else ['run']
    tmp = path.with_suffix('.tmp')
    with open(tmp, 'w', newline='') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def run_all(only: str | None = None, out: Path = RESULTS) -> list:
    """Work out the sample facts for every run of every study and write the table."""
    plan, markers, names = _plan_rows(), _stage_markers(), gene_names()
    rows = []
    for store in (STORE, PF_STORE):
        root = store / 'rnaseq'
        if not root.exists():
            continue
        for study in sorted(p for p in root.iterdir() if p.is_dir()):
            if only and study.name != only:
                continue
            got = run_study(study, plan, markers, names)
            rows += got
            if got:
                log(f'{study.name}: {len(got)} runs')
    _write_tsv(out, rows)
    log(progress_line(rows))
    return rows


def progress_line(rows: list | None = None) -> str:
    """One line counting the runs done and the main calls made so far."""
    if rows is None:
        if not RESULTS.exists():
            return 'Sample facts: 0 runs'
        with open(RESULTS) as fh:
            rows = list(csv.DictReader(fh, delimiter='\t'))
    def n(col, *vals):
        return sum(1 for r in rows if r.get(col) in vals)
    return (f'Sample facts: {len(rows)} runs, stage {n("stage", "bradyzoite")} bradyzoite / '
            f'{n("stage", "tachyzoite")} tachyzoite / {n("stage", "converting")} converting, '
            f'{n("knockout", "still expressed")} knockouts still expressed, '
            f'{n("identity", "duplicate")} duplicates, {n("identity", "possible label swap")} possible swaps, '
            f'{n("host_cell_type", "fibroblast")} fibroblast hosts')


def main(argv=None) -> int:
    """Command line: run the sample facts or print progress."""
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = p.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('run')
    r.add_argument('--study')
    r.add_argument('--out', default=str(RESULTS))
    sub.add_parser('progress')
    a = p.parse_args(argv)
    if a.cmd == 'run':
        run_all(a.study, Path(a.out))
    else:
        print(progress_line())
    return 0


if __name__ == '__main__':
    sys.exit(main())
