"""Sample-QC exclusion flags: one definition for the network page, the app and the precomputed QC sets.

Einar 2026-12-08 (instruction 129): the View > Data quality setting excludes samples whose read checks
(item 126, `catalogue/strain_check.tsv`, written by `strain_check.py progress`) say they are dirty, and the
clustering, map and inference of every combination of those exclusions is precomputed on the machine.

Flags of one run (codes shared with the page, `scripts/site/build_dataset_qc.py` field `f`):

  myco     mycoplasma contaminated: mycoplasma_status == "contaminated" (>= 100 mycoplasma reads per million,
           the item-126 rule)
  strain   strain mismatch: strain_status == "mismatch" (the called strain contradicts the label)
  species  species mismatch: species_status == "mismatch" (parasite species) or host_status == "mismatch"
           (host species)
  lib      library-metadata conflict: library_status == "mismatch" (library facts from the reads, e.g. layout or
           strandedness, contradict the archive metadata)
  lowconf  low-confidence call: the lowest confidence among the calls made is < LOWCONF_THRESHOLD (0.5).
           Calls made: the strain call when call is "strain" or "mixed" (strain_confidence, else confidence),
           the species call when species_called is set (species_confidence). A run with no call made is
           never lowconf.
  nc       not checked: no row in the table, or only the weak mapping-rate strain check (source != "reads").
           A run that is nc carries no other flag (its fields are not read checks).

Nothing is dropped from the data; a caller excludes the runs carrying any ACTIVE flag.

Key of a combination of active exclusions: the names sorted alphabetically and joined by "+"; "" = nothing
excluded. Slug (file names): "+" -> "_", "" -> "none".
"""
from __future__ import annotations

import csv
import itertools
import os

#: every exclusion name, in the order the page lists them
NAMES = ("myco", "strain", "species", "lib", "lowconf", "nc")
DESCRIPTION = {
    "myco": "mycoplasma-positive (>= 100 mycoplasma reads per million)",
    "strain": "strain mismatch against the label",
    "species": "parasite or host species mismatch against the label",
    "lib": "library facts from the reads conflict with the archive metadata",
    "lowconf": "low-confidence call (lowest call confidence < 0.5)",
    "nc": "not checked (no read fingerprint, or only the weak mapping-rate check)",
}
#: the fixed threshold of `lowconf` in the precomputed sets (the page slider only changes tables and counts)
LOWCONF_THRESHOLD = 0.5
DEFAULT_TABLE = "/nas_mnt/carruthers/Einar/parascape_omics/catalogue/strain_check.tsv"
#: organism codes of the table per page
ORGANISMS = {"tg": {"toxoplasma"}, "pf": {"pf", "pb", "pv", "pk", "py", "pc", "pcy", "pkn", "pch"}}


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def call_confidence(row: dict):
    """The lowest confidence among the calls made for one run (None when no call was made)."""
    confs = []
    if row.get("call") in ("strain", "mixed"):
        confs.append(_f(row.get("strain_confidence") or row.get("confidence")))
    if row.get("species_called"):
        confs.append(_f(row.get("species_confidence")))
    confs = [c for c in confs if c is not None]
    return min(confs) if confs else None


def run_flags(row: dict | None, lowconf_threshold: float = LOWCONF_THRESHOLD) -> set:
    """The flags of one run from its strain_check.tsv row (None = no row = not checked)."""
    if not row or row.get("source") != "reads":
        return {"nc"}
    out = set()
    if row.get("mycoplasma_status") == "contaminated":
        out.add("myco")
    if row.get("strain_status") == "mismatch":
        out.add("strain")
    if row.get("species_status") == "mismatch" or row.get("host_status") == "mismatch":
        out.add("species")
    if row.get("library_status") == "mismatch":
        out.add("lib")
    c = call_confidence(row)
    if c is not None and c < lowconf_threshold:
        out.add("lowconf")
    return out


def read_table(path: str = DEFAULT_TABLE, organism: str | None = None) -> dict:
    """run -> row of the fingerprint table (only rows of the page's organisms when `organism` is tg / pf)."""
    if not os.path.exists(path):
        return {}
    keep = ORGANISMS.get(organism) if organism else None
    with open(path) as fh:
        return {r["run"]: r for r in csv.DictReader(fh, delimiter="\t")
                if keep is None or r.get("organism") in keep}


def flags_for(runs, table: dict, lowconf_threshold: float = LOWCONF_THRESHOLD) -> dict:
    """run -> flags for every run given (runs missing from the table are nc)."""
    return {r: run_flags(table.get(r), lowconf_threshold) for r in runs}


def key(active) -> str:
    """The key of a combination: active names sorted, joined by '+' ('' = none)."""
    active = set(active)
    unknown = active - set(NAMES)
    if unknown:
        raise ValueError(f"unknown exclusion names {sorted(unknown)}")
    return "+".join(sorted(active))


def parse_key(k: str) -> frozenset:
    """The active names of a key."""
    s = frozenset(x for x in k.split("+") if x)
    key(s)                                  # validates
    return s


def slug(k: str) -> str:
    """File-name form of a key."""
    return k.replace("+", "_") if k else "none"


def combinations(names=NAMES) -> list:
    """Every combination of the names, smallest first (then by key)."""
    out = [frozenset(c) for n in range(len(names) + 1) for c in itertools.combinations(names, n)]
    return sorted(out, key=lambda s: (len(s), key(s)))


def excluded(flags: dict, active) -> set:
    """The runs carrying any active flag."""
    active = set(active)
    return {r for r, f in flags.items() if f & active}


def canonical(flags: dict, names=NAMES, effect=None) -> dict:
    """key -> key of the combination to compute for it: itself, or (an alias) the smallest combination that
    is a subset of it and has the same effect. The effect of a combination is the set of runs it excludes, or
    `effect(excluded runs)` when given (e.g. the runs still passing the RNA run QC: excluding a run that
    already fails QC changes nothing). Every combination of `names` is listed."""
    sets, out = {}, {}
    for c in combinations(names):
        k = key(c)
        ex = frozenset(excluded(flags, c))
        ef = ex if effect is None else effect(ex)
        sets[k] = (c, ef)
        target = k
        for kk, (cc, eff) in sets.items():
            if kk != k and cc < c and eff == ef:
                target = out[kk]
                break
        out[k] = target
    return out
