"""Colour-space (AB SOLiD) quantification: scripts/colour_space_quant.py (Einar 2026-12-10).

The functional test simulates colour-space reads from known transcripts, builds a real bowtie 1.1.2 colour-space
index, aligns, counts with featureCounts and checks that the TPM follows the simulated abundance. It needs the
`parascape-solid` environment (envs/parascape-solid.yml) and is skipped without it.
"""
import gzip
import json
import random
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import colour_space_quant as C  # noqa: E402

CODE = {"A": 0, "C": 1, "G": 2, "T": 3}


def to_colour(seq: str, primer: str = "T") -> str:
    """Two-base encoding as the SOLiD instrument reports a read: primer base, then one colour per base pair."""
    full = primer + seq
    return primer + "".join(str(CODE[a] ^ CODE[b]) for a, b in zip(full, full[1:]))


def test_colour_reads_are_recognised():
    assert C.colour_record("T0123012301230123")
    assert C.colour_record("G0.12301230123.0123")
    assert not C.colour_record("ACGTACGTACGTACGTACGT")
    assert to_colour("ACGT", "T") == "T3131"


def test_effective_length_follows_salmon():
    # A long transcript loses the mean fragment length (250) less one; a short one keeps a small positive length.
    assert C.effective_length(10_000) == pytest.approx(10_000 - 250 + 1, abs=0.5)
    assert 1 <= C.effective_length(200) < 200
    assert C.effective_length(0) == 1.0


def test_tpm_is_reads_per_effective_length_closed_to_a_million():
    rows = C.quant_table({"a": 100, "b": 100}, {"a": 2249, "b": 4249, "c": 3000})
    by = {r[0]: r for r in rows}
    assert sum(r[3] for r in rows) == pytest.approx(1e6)
    assert by["a"][3] / by["b"][3] == pytest.approx(by["b"][2] / by["a"][2])
    assert by["c"][3] == 0 and by["c"][4] == 0            # every transcript listed, unmeasured ones at zero


def test_quant_table_is_written_in_salmon_columns(tmp_path):
    C.write_quant(C.quant_table({"a": 3}, {"a": 1000}), tmp_path / "quant.sf.gz")
    with gzip.open(tmp_path / "quant.sf.gz", "rt") as fh:
        head, row = fh.readline().strip(), fh.readline().split("\t")
    assert head == "Name\tLength\tEffectiveLength\tTPM\tNumReads"
    assert row[0] == "a" and float(row[3]) == pytest.approx(1e6)


def test_colour_fastq_is_normalised_to_one_quality_per_character(tmp_path):
    src = tmp_path / "in.fq.gz"
    with gzip.open(src, "wt") as fh:
        fh.write("@r1 extra\nT0123012301230123\n+\n" + "I" * 16 + "\n")   # quality for the colours only
        fh.write("@r2\nT0123012301230123\n+\n" + "I" * 17 + "\n")
        fh.write("@r3\nACGTACGTACGTACGT\n+\n" + "I" * 16 + "\n")         # base space: dropped
    stats = C.normalise_colour_fastq(src, tmp_path / "out.fq.gz")
    assert stats == {"reads": 2, "dropped_not_colour": 1}
    with gzip.open(tmp_path / "out.fq.gz", "rt") as fh:
        lines = fh.read().splitlines()
    assert lines[0] == "@r1" and len(lines[1]) == len(lines[3]) == len(lines[5]) == len(lines[7])


def _reference(tmp_path, names_lengths, host=None):
    rng = random.Random(7)
    seqs = {n: "".join(rng.choice("ACGT") for _ in range(L)) for n, L in names_lengths.items()}
    ref = tmp_path / "references" / "TOY"
    ref.mkdir(parents=True)
    with gzip.open(ref / "toy.cdna.all.fa.gz", "wt") as fh:
        for n, s in seqs.items():
            fh.write(f">{n} gene:{n}g\n{s}\n")
    (ref / "reference.json").write_text(json.dumps({"name": "TOY", "cdna_url": "https://x/toy.cdna.all.fa.gz"}))
    (ref / "tx2gene.tsv").write_text("".join(f"{n}\t{n}g\n" for n in seqs))
    return seqs


def test_target_fastas_of_a_competitive_build_are_parasite_then_host(tmp_path):
    root = tmp_path / "references"
    for d in ("ME49", "ME49_host", "GT1_host"):
        (root / d).mkdir(parents=True)
    (root / "ME49" / "reference.json").write_text(json.dumps({"cdna_url": "https://x/me49.cdna.all.fa.gz"}))
    (root / "ME49_host" / "reference.json").write_text(json.dumps(
        {"parasite": "https://x/me49.cdna.all.fa.gz", "host": ["https://x/human.cdna.fa.gz"]}))
    (root / "ME49_host" / "human.cdna.fa.gz").write_bytes(b"")
    (root / "GT1").mkdir()
    (root / "GT1_host" / "reference.json").write_text(json.dumps(
        {"parasite": "https://x/gt1.cdna.all.fa.gz", "host": ["https://x/human.cdna.fa.gz"]}))
    assert C.target_fastas("ME49", str(tmp_path)) == [root / "ME49" / "me49.cdna.all.fa.gz"]
    assert C.target_fastas("ME49_host", str(tmp_path)) == [root / "ME49" / "me49.cdna.all.fa.gz",
                                                          root / "ME49_host" / "human.cdna.fa.gz"]
    # the shared host files are read from ME49_host, the parasite from the strain's own folder
    assert C.target_fastas("GT1_host", str(tmp_path)) == [root / "GT1" / "gt1.cdna.all.fa.gz",
                                                         root / "ME49_host" / "human.cdna.fa.gz"]


def test_the_old_receipt_is_kept_as_history(tmp_path):
    old = {"run_accession": "SRR1", "status": "not quantified", "reason": "colour space", "recorded": "then"}
    (tmp_path / C.COLOUR_SPACE_FILE).write_text(json.dumps(old))
    C.mark_receipt(tmp_path, {"colour_space_aligner": "bowtie 1.1.2", "finished": "now"})
    new = json.loads((tmp_path / C.COLOUR_SPACE_FILE).read_text())
    assert new["status"] == "quantified" and new["history"][0]["reason"] == "colour space"
    kept = list(tmp_path.glob("colour_space.not_quantified-*.json"))
    assert len(kept) == 1 and json.loads(kept[0].read_text()) == old


@pytest.mark.skipif(not C.available(), reason="parascape-solid environment not installed")
def test_colour_space_reads_are_aligned_counted_and_follow_abundance(tmp_path, monkeypatch):
    seqs = _reference(tmp_path, {"t1": 1500, "t2": 1500, "t3": 3000, "t4": 800})
    monkeypatch.setattr(C, "THREADS", 2)
    C.build_index("TOY", str(tmp_path), str(tmp_path / "scratch"), 2)
    assert C.index_ready("TOY", str(tmp_path))
    rng = random.Random(3)
    weights = {"t1": 600, "t2": 200, "t3": 0, "t4": 100}
    reads = tmp_path / "reads.cs.fq.gz"
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    with gzip.open(reads, "wt") as fh:
        k = 0
        for name, n in weights.items():
            s = seqs[name]
            for _ in range(n):
                start = rng.randrange(0, len(s) - 50)
                frag = s[start:start + 50]
                if rng.random() < 0.5:
                    frag = "".join(comp[b] for b in reversed(frag))
                cs = to_colour(frag)
                fh.write(f"@r{k}\n{cs}\n+\n{'5' * len(cs)}\n")
                k += 1
    row = {"run_accession": "SRR9", "study": "TOYSTUDY", "references": ["TOY"]}
    monkeypatch.setattr(C, "fetch_colour_reads", lambda r, work, threads: ([reads], {"source": "test"}))
    monkeypatch.setattr(C, "LOCKS", str(tmp_path / "locks"))
    run_dir = tmp_path / "rnaseq" / "TOYSTUDY" / "SRR9"
    done = C.quantify_run(row, run_dir, threads=2, nas=str(tmp_path), scratch=str(tmp_path / "scratch"))
    assert done["quantifier"] == "colour-space" and "bowtie" in done["colour_space_aligner"]
    assert done["mapping"]["TOY"]["rate"] > 0.95
    with gzip.open(run_dir / "colourspace_TOY" / "quant.sf.gz", "rt") as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh][1:]
    reads_by = {r[0]: float(r[4]) for r in rows}
    tpm = {r[0]: float(r[3]) for r in rows}
    assert reads_by["t1"] == pytest.approx(600, rel=0.05) and reads_by["t3"] == 0
    assert tpm["t1"] / tpm["t2"] == pytest.approx(3, rel=0.15)
    assert sum(tpm.values()) == pytest.approx(1e6, rel=1e-4)
    assert C.quantify_run(row, run_dir, nas=str(tmp_path)) == done          # resumable: done.json is final


@pytest.mark.skipif(not C.available(), reason="parascape-solid environment not installed")
def test_colour_reads_come_back_from_the_cs_tags_of_a_submitted_bam(tmp_path):
    sam = tmp_path / "in.sam"
    sam.write_text("@HD\tVN:1.0\tSO:unsorted\n@SQ\tSN:chr\tLN:1000\n"
                   "r1\t73\tchr\t1\t0\t4M\t*\t0\t0\tACGT\t*\tCS:Z:T3312\n"
                   "r1\t73\tchr\t9\t0\t4M\t*\t0\t0\tACGT\t*\tCS:Z:T3312\n"          # a second hit of r1: once
                   "r1\t137\tchr\t20\t0\t4M\t*\t0\t0\tACGT\t*\tCS:Z:G0123\n"         # its mate
                   "r2\t0\tchr\t30\t0\t4M\t*\t0\t0\tACGT\t*\n")                      # no colour tag
    bam = tmp_path / "in.bam"
    subprocess.run([C.tool("samtools"), "view", "-b", "-o", str(bam), str(sam)], check=True)
    files, stats = C.colour_reads_from_bam(bam, tmp_path, threads=2)
    assert stats["reads"] == [1, 1] and stats["no_cs_tag"] == 1
    with gzip.open(files[0], "rt") as fh:
        assert fh.read().splitlines()[:2] == ["@r1", "T3312"]


def test_a_colour_fastq_as_ena_serves_it_needs_no_rewrite(tmp_path):
    good, bad = tmp_path / "good.fq.gz", tmp_path / "bad.fq.gz"
    with gzip.open(good, "wt") as fh:
        fh.write("@SRR1.1 x\nT.312203132.130\n+\n!!B(%;*A.%1!>%-\n")
    with gzip.open(bad, "wt") as fh:
        fh.write("@SRR1.1 x\nT0312203132.130\n+\n!B(%;*A.%1!>%-\n")    # one quality short
    assert C.ready_as_is(good) and not C.ready_as_is(bad)
