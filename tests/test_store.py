"""Packed record folders (instruction 102): one Parquet per unread audit folder, exact bytes kept."""
from __future__ import annotations

import hashlib
import io
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from parascape import store  # noqa: E402


def _tree(root: Path) -> Path:
    f = root / "audit" / "records"
    (f / "sub").mkdir(parents=True)
    (f / "a.json").write_bytes(b'{"b": 1,  "a": 2}\n')           # odd spacing must survive
    (f / "sub" / "c.tsv").write_bytes(b"x\ty\n1\t2\n")
    return f


def test_a_pack_restores_its_folder_byte_for_byte(tmp_path):
    folder = _tree(tmp_path)
    pack = tmp_path / "records.pack.parquet"
    pack.write_bytes(store.pack_bytes(folder))
    assert store.unpack(pack, tmp_path / "out") == 2
    for p in folder.rglob("*"):
        if p.is_file():
            assert (tmp_path / "out" / p.relative_to(folder)).read_bytes() == p.read_bytes()
    assert store.file_bytes(pack, "a.json") == b'{"b": 1,  "a": 2}\n'


def test_packing_is_deterministic(tmp_path):
    """The release descriptor is verified by rebuilding, so the same folder must give the same bytes."""
    folder = _tree(tmp_path)
    assert store.pack_bytes(folder) == store.pack_bytes(folder)


def test_a_damaged_pack_is_refused(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    t = pa.table({"path": ["a.json"], "data": [b"changed"], "sha256": [hashlib.sha256(b"orig").hexdigest()]})
    pack = tmp_path / "bad.pack.parquet"
    pq.write_table(t, pack)
    with pytest.raises(ValueError, match="do not match their digest"):
        store.read(pack)


def test_an_unsafe_path_is_never_written(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    t = pa.table({"path": ["../escape"], "data": [b"x"], "sha256": [hashlib.sha256(b"x").hexdigest()]})
    pack = tmp_path / "evil.pack.parquet"
    pq.write_table(t, pack)
    with pytest.raises(ValueError, match="unsafe path"):
        store.unpack(pack, tmp_path / "out")


def test_only_folders_no_module_names_are_unread(tmp_path):
    audit = tmp_path / "audit"
    for name in ("used_folder", "unused_folder", "used_folder_v2"):
        (audit / name).mkdir(parents=True)
    code = tmp_path / "code"
    code.mkdir()
    (code / "m.py").write_text("ROOT = 'processing_audit/used_folder'\n")
    assert [p.name for p in store.unread_folders(audit, code)] == ["unused_folder", "used_folder_v2"]


def test_the_application_still_names_every_folder_it_reads():
    """A reader module must name its folder literally, or the builder packs what the app reads."""
    code = Path(__file__).resolve().parents[1] / "parascape"
    text = "\n".join(p.read_text(encoding="utf-8") for p in code.rglob("*.py"))
    for folder in ("pride_projects", "all_geo_samples", "protein_column_design_links",
                   "reference_identifiers"):
        assert folder in text, folder


def test_a_file_reads_the_same_from_disk_and_from_its_pack(tmp_path):
    folder = _tree(tmp_path)
    expected = (folder / "sub" / "c.tsv").read_bytes()
    (folder.parent / ("records" + store.SUFFIX)).write_bytes(store.pack_bytes(folder))
    assert store.read_bytes(folder / "sub" / "c.tsv") == expected
    import shutil
    shutil.rmtree(folder)
    store.clear_cache()
    assert store.read_bytes(folder / "sub" / "c.tsv") == expected
    with pytest.raises(FileNotFoundError):
        store.read_bytes(folder / "absent.json")
    assert not store.exists(tmp_path / "nowhere" / "at_all.json")   # walks up to / without failing


def test_the_coverage_panel_reads_a_packed_geo_folder(tmp_path):
    """all_geo_samples ships packed; the panel's checksum-verified reader must not notice."""
    import json
    import shutil
    from parascape import dataset_coverage_panel as P
    root = tmp_path / "processing_audit"
    geo = root / "all_geo_samples"
    report = json.dumps({"accession": "GSE1", "source_samples": 1, "samples": [{"gsm": "GSM1"}]}).encode()
    (geo / "GSE1").mkdir(parents=True)
    (geo / "GSE1" / "geo-samples.json").write_bytes(report)
    (geo / "coverage.json").write_text(json.dumps([{"accession": "GSE1", "status": "validated_sample_metadata",
                                                    "sample_metadata_sha256": hashlib.sha256(report).hexdigest()}]))
    loose = P.source_samples(root, "GSE1")
    (root / ("all_geo_samples" + store.SUFFIX)).write_bytes(store.pack_bytes(geo))
    shutil.rmtree(geo)
    store.clear_cache()
    assert P.source_samples(root, "GSE1") == loose


def test_every_reader_of_a_packed_read_folder_goes_through_the_store():
    """A folder in READ_THROUGH_STORE ships packed, so any module that names it and still opens files
    with Path.read_bytes / read_text would find nothing in a release."""
    code = Path(__file__).resolve().parents[1] / "parascape"
    import re
    # A folder named as a path ('.../folder', "folder/..."), not a module of the same name being imported
    # or a default export file name such as 'reference_identifiers.csv'.
    named = [re.compile(r"['\"/]" + re.escape(folder) + r"['\"/]") for folder in store.READ_THROUGH_STORE]
    naming = sorted(p.name for p in code.rglob("*.py") if p.name != "store.py"
                    and any(n.search(p.read_text(encoding="utf-8")) for n in named))
    assert naming == ["dataset_coverage_panel.py", "protein_identifier_evidence.py", "reference_identifiers.py",
                      "source_design_links.py"], \
        f"move these readers to the store: {naming}"


# --------------------------------------------------------------------------- RNA matrices, one pack per study
def _rna_root(root: Path) -> Path:
    """A tiny built-matrix tree as `expression_contrast.build_matrices` writes it."""
    import numpy as np
    import pandas as pd
    genes = pd.Index(["TGME49_000100", "TGME49_000200", "TGME49_000300"], name="gene")
    for study, refs in (("GSE1", ("ME49", "ME49_host")), ("PRJNA2", ("ME49_rat",))):
        d = root / "matrices" / study
        d.mkdir(parents=True)
        for ref in refs:
            runs = ["SRR1", "SRR2"]
            counts = pd.DataFrame(np.arange(6.0).reshape(3, 2) + 1, index=genes, columns=runs)
            tpm = counts / counts.sum() * 1e6
            pd.concat({"count": counts, "tpm": tpm, "length": counts * 0 + 1000.0}, axis=1).to_parquet(
                d / f"salmon_{ref}.parquet")
            pd.DataFrame({"run_accession": runs, "condition": ["a", "b"]}).to_csv(
                d / f"salmon_{ref}_samples.tsv", sep="\t", index=False)
    h = root / "host_matrices" / "PRJNA2"
    h.mkdir(parents=True)
    import pandas as pd
    hc = pd.DataFrame({"SRR1": [5.0], "SRR2": [7.0]}, index=pd.Index(["HOST:ENSRNOG00000000001"], name="gene"))
    pd.concat({"count": hc, "tpm": hc / hc.sum() * 1e6}, axis=1).to_parquet(h / "salmon_ME49_rat.parquet")
    pd.DataFrame({"run_accession": ["SRR1", "SRR2"]}).to_csv(h / "salmon_ME49_rat_samples.tsv", sep="\t", index=False)
    return root


def _pack_per_study(root: Path) -> None:
    import shutil
    for parent in ("matrices", "host_matrices"):
        for study in [p for p in (root / parent).iterdir() if p.is_dir()]:
            (root / parent / (study.name + store.SUFFIX)).write_bytes(store.pack_bytes(study))
            shutil.rmtree(study)
    store.clear_cache()


def test_rna_matrices_read_the_same_loose_and_packed_per_study(tmp_path):
    """Instruction 102: a release ships `rnaseq/matrices/<study>/` as `<study>.pack.parquet` (1,544 files of
    0.0.15.0 become about 180). Every reader must give the same frames either way."""
    import pandas as pd
    from parascape import expression_contrast as X
    root = str(_rna_root(tmp_path / "rnaseq"))
    before = (X.available(root), X.host_available(root),
              X.load("GSE1", "salmon", "ME49", root), X.load("PRJNA2", "salmon", "ME49_host", root),
              X.load_host("PRJNA2", "salmon", root))
    hashes = {p.relative_to(tmp_path).as_posix(): store.sha256(p) for p in (tmp_path / "rnaseq").rglob("*.*")}
    _pack_per_study(tmp_path / "rnaseq")
    assert not any((tmp_path / "rnaseq" / "matrices").glob("*/"))
    after = (X.available(root), X.host_available(root),
             X.load("GSE1", "salmon", "ME49", root), X.load("PRJNA2", "salmon", "ME49_host", root),
             X.load_host("PRJNA2", "salmon", root))
    pd.testing.assert_frame_equal(before[0], after[0])
    pd.testing.assert_frame_equal(before[1], after[1])
    for old, new in zip(before[2:], after[2:]):
        for a, b in zip(old, new):
            pd.testing.assert_frame_equal(a, b)
    assert X.matrix_reference("PRJNA2", "salmon", "ME49_host", root) == "ME49_rat"
    for relative, digest in hashes.items():      # the snapshot's declared digests still hold
        assert store.sha256(tmp_path / relative) == digest


def test_listing_a_folder_works_loose_and_packed(tmp_path):
    folder = _tree(tmp_path)
    assert store.subfolders(folder.parent) == ["records"]
    assert store.files_in(folder) == ["a.json"] and store.files_in(folder / "sub") == ["c.tsv"]
    (folder.parent / ("records" + store.SUFFIX)).write_bytes(store.pack_bytes(folder))
    import shutil
    shutil.rmtree(folder)
    store.clear_cache()
    assert store.subfolders(folder.parent) == ["records"]
    assert store.files_in(folder) == ["a.json"] and store.files_in(folder / "sub") == ["c.tsv"]
    assert store.files_in(tmp_path / "absent") == [] and store.subfolders(tmp_path / "absent") == []


def test_the_pack_cache_is_bounded(tmp_path, monkeypatch):
    """Walking every study must not keep 900 MB of packs in memory."""
    monkeypatch.setattr(store, "_PACK_CACHE_BYTES", 2500)
    store.clear_cache()
    for i in range(5):
        d = tmp_path / f"s{i}"
        d.mkdir()
        (d / "m.bin").write_bytes(bytes([i]) * 1000)
        (tmp_path / f"s{i}{store.SUFFIX}").write_bytes(store.pack_bytes(d))
        import shutil
        shutil.rmtree(d)
        assert store.read_bytes(d / "m.bin") == bytes([i]) * 1000
    assert len(store._GROUPS) == 2
    assert store.read_bytes(tmp_path / "s0" / "m.bin") == bytes([0]) * 1000   # evicted, read again


def test_one_file_is_read_without_reading_the_rest_of_its_pack(tmp_path, monkeypatch):
    """Listing 147 source matrices reads their manifests, not their 527 MB of values. (A pack under
    `_SMALL_PACK_BYTES` is read whole instead, one read rather than one per file; set to 0 here.)"""
    monkeypatch.setattr(store, "_SMALL_PACK_BYTES", 0)
    d = tmp_path / "pack"
    d.mkdir()
    (d / "manifest.json").write_bytes(b"{}")
    (d / "values.parquet").write_bytes(b"v" * 100_000)
    (tmp_path / ("pack" + store.SUFFIX)).write_bytes(store.pack_bytes(d))
    import shutil
    shutil.rmtree(d)
    store.clear_cache()
    assert store.exists(d / "values.parquet") and not store.exists(d / "other.json")
    assert store.read_bytes(d / "manifest.json") == b"{}"
    assert sum(len(b) for g in store._GROUPS.values() for b in g) == 2
    assert store.read_bytes(d / "values.parquet") == b"v" * 100_000


def test_a_pack_written_as_one_row_group_still_reads(tmp_path):
    """Packs shipped before one-file-per-row-group (0.0.14.0, 0.0.15.0) hold every file in one group."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    data = [b"a", b"bb"]
    t = pa.table({"path": ["x/a.json", "b.tsv"], "data": data,
                  "sha256": [hashlib.sha256(x).hexdigest() for x in data]})
    pq.write_table(t, tmp_path / ("old" + store.SUFFIX))
    store.clear_cache()
    assert store.read_bytes(tmp_path / "old" / "b.tsv") == b"bb"
    assert store.files_in(tmp_path / "old" / "x") == ["a.json"]


def test_a_damaged_file_is_refused_when_it_is_read(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    t = pa.table({"path": ["a.json"], "data": [b"changed"], "sha256": [hashlib.sha256(b"orig").hexdigest()]})
    pq.write_table(t, tmp_path / ("bad" + store.SUFFIX))
    store.clear_cache()
    with pytest.raises(ValueError, match="do not match their digest"):
        store.read_bytes(tmp_path / "bad" / "a.json")


def test_the_release_ships_rna_matrices_one_pack_per_study(tmp_path):
    import tarfile
    from scripts.build_data_release import build
    source = tmp_path / "source"
    _rna_root(source / "rnaseq")
    (source / "rnaseq" / "snapshot.json").write_text("{}")
    (source / "nodes.parquet").write_bytes(b"core nodes")
    info = build(source, tmp_path / "out", tmp_path / "descriptor.json")
    names = set(info["files"])
    assert {"rnaseq/matrices/GSE1.pack.parquet", "rnaseq/matrices/PRJNA2.pack.parquet",
            "rnaseq/host_matrices/PRJNA2.pack.parquet", "rnaseq/snapshot.json"} <= names
    assert not any(n.startswith("rnaseq/matrices/GSE1/") for n in names)
    out = tmp_path / "installed"
    with tarfile.open(tmp_path / "out" / info["asset"]) as archive:
        archive.extractall(out, filter="data")
    store.clear_cache()
    from parascape import expression_contrast as X
    import pandas as pd
    for study, ref in (("GSE1", "ME49"), ("PRJNA2", "ME49_host")):
        for a, b in zip(X.load(study, "salmon", ref, str(source / "rnaseq")),
                        X.load(study, "salmon", ref, str(out / "rnaseq"))):
            pd.testing.assert_frame_equal(a, b)


def test_a_symlinked_study_folder_is_refused_by_the_release(tmp_path):
    from scripts.build_data_release import build
    source = tmp_path / "source"
    (source / "rnaseq" / "matrices").mkdir(parents=True)
    (source / "nodes.parquet").write_bytes(b"core")
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    (elsewhere / "salmon_ME49.parquet").write_bytes(b"x")
    (source / "rnaseq" / "matrices" / "GSE9").symlink_to(elsewhere, target_is_directory=True)
    with pytest.raises(ValueError, match="symlinks"):
        build(source, tmp_path / "out", tmp_path / "descriptor.json")


def test_only_metadata_only_deposited_folders_are_packed_by_the_release(tmp_path):
    """Deposited value files are opened from disk by their readers, so a folder holding one ships loose."""
    from scripts.build_data_release import build
    source = tmp_path / "source"
    (source / "nodes.parquet").parent.mkdir(parents=True)
    (source / "nodes.parquet").write_bytes(b"core")
    meta = source / "deposited_values" / "protein_groups"
    (meta / "PXD1-a").mkdir(parents=True)
    for name in ("manifest.json", "validation.json", "optional_data.json"):
        (meta / "PXD1-a" / name).write_text("{}")
    (meta / "catalogue.json").write_text('{"packs": ["PXD1-a"]}')
    (source / "deposited_values" / "catalogue.json").write_text('{"packs": []}')
    full = source / "deposited_values" / "local_values" / "GSE1-b"
    full.mkdir(parents=True)
    (full / "values.parquet").write_bytes(b"values")
    info = build(source, tmp_path / "out", tmp_path / "descriptor.json")
    names = set(info["files"])
    assert "deposited_values/protein_groups.pack.parquet" in names
    assert not any(n.startswith("deposited_values/protein_groups/") for n in names)
    assert "deposited_values/local_values/GSE1-b/values.parquet" in names
    assert "deposited_values/catalogue.json" in names


def test_a_small_pack_is_read_whole_once(tmp_path):
    d = tmp_path / "meta"
    d.mkdir()
    for i in range(5):
        (d / f"{i}.json").write_text(str(i))
    (tmp_path / ("meta" + store.SUFFIX)).write_bytes(store.pack_bytes(d))
    import shutil
    shutil.rmtree(d)
    store.clear_cache()
    assert store.read_text(d / "3.json") == "3"
    assert len(store._GROUPS) == 5 and next(reversed(store._GROUPS))[1] == 3
    assert [store.read_text(d / f"{i}.json") for i in range(5)] == [str(i) for i in range(5)]
