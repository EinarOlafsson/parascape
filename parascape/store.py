"""Packed record folders: many small files kept as one Parquet table, with their exact bytes.

Instruction 102 (Einar, 2026-11-25: "Parquet first, no DuckDB yet"). A data release held 10,934 files,
7,432 of them in `processing_audit/`, and about 3,300 of those in folders that no module of the
application reads -- provenance kept for audit, not for use. Each such folder now ships as ONE
`<folder>.pack.parquet` with a row per file:

    path    the file path inside the folder (posix)
    data    the file's exact bytes
    sha256  the hex SHA-256 of those bytes

The bytes are kept exactly, not parsed, because the audit records are content-addressed: their
names, receipts and manifests carry SHA-256 digests of the bytes, and a re-serialised JSON would
fail every one of those checks. `unpack` restores a folder byte for byte.
"""
from __future__ import annotations

import hashlib
import io
import re
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

SUFFIX = ".pack.parquet"


def pack_bytes(folder: Path, keep=lambda p: True) -> bytes:
    """The pack of one folder as Parquet bytes: one row per file, sorted by path (deterministic)."""
    folder = Path(folder)
    files = sorted(p for p in folder.rglob("*") if p.is_file() and keep(p))
    paths = [p.relative_to(folder).as_posix() for p in files]
    data = [p.read_bytes() for p in files]
    table = pa.table({"path": pa.array(paths, pa.string()),
                      "data": pa.array(data, pa.binary()),
                      "sha256": pa.array([hashlib.sha256(d).hexdigest() for d in data], pa.string())})
    sink = io.BytesIO()
    # One row group per file, so one file is read without reading the rest of the pack: listing the
    # 147 source matrices must not read their 527 MB of values (`read_bytes` reads one row group).
    pq.write_table(table, sink, compression="zstd", row_group_size=1)
    return sink.getvalue()


def read(pack: Path) -> pd.DataFrame:
    """The rows of a pack, each checked against its digest."""
    t = pq.read_table(pack).to_pandas()
    bad = [p for p, d, s in zip(t["path"], t["data"], t["sha256"]) if hashlib.sha256(d).hexdigest() != s]
    if bad:
        raise ValueError(f"{pack}: {len(bad)} files do not match their digest, e.g. {bad[:3]}")
    return t


def file_bytes(pack: Path, path: str) -> bytes:
    """The exact bytes of one file of a pack."""
    t = read(pack)
    hit = t[t["path"] == path]
    if not len(hit):
        raise FileNotFoundError(f"{path} is not in {pack}")
    return bytes(hit["data"].iloc[0])


def unpack(pack: Path, dest: Path) -> int:
    """Write every file of a pack under `dest`, byte for byte; returns how many."""
    dest = Path(dest)
    t = read(pack)
    for path, data in zip(t["path"], t["data"]):
        if path.startswith("/") or ".." in Path(path).parts:
            raise ValueError(f"{pack}: unsafe path {path!r}")
        out = dest / path
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(bytes(data))
    return len(t)


#: Audit folders whose every reader goes through `read_bytes`, so the release may ship them packed.
#: A folder is added here only together with moving all its readers (tests/test_store.py checks it).
READ_THROUGH_STORE = ("all_geo_samples", "pride_projects", "protein_column_design_links",
                      "protein_identifier_evidence", "accession_identifier_evidence", "reference_identifiers")

#: Folders whose every sub-folder ships as its own pack (`<folder>/<name>.pack.parquet`): the built RNA
#: matrices, one pack per study, and the submitted GEO matrices with their platform identifier links,
#: one pack per matrix or platform. Their readers list and open through `subfolders`, `files_in` and
#: `read_bytes`, so a release and a loose snapshot read the same (tests/test_store.py checks it).
PACKED_PER_SUBFOLDER = ("rnaseq/matrices", "rnaseq/host_matrices", "rnaseq_pf/matrices", "rnaseq_pf/host_matrices",
                        "source_matrices", "platform_identifiers", "deposited_values")

#: Top-level folders a release ships whole as `<folder>.pack.parquet`: the 181 sparse dataset descriptors.
PACKED_WHOLE = ("sparse_datasets",)

#: In `deposited_values` only metadata-only sub-folders are packed: the values of those tables are optional
#: components installed elsewhere, and the readers of a value file (`values.parquet` and the rest) open
#: it from disk. A sub-folder holding anything else ships loose.
METADATA_ONLY = {"deposited_values": frozenset({"manifest.json", "validation.json", "optional_data.json",
                                                "catalogue.json"})}

#: Per pack, ({path inside the pack: (row group, row within it)}, Parquet footer); from the `path` column alone.
_PACKS: dict = {}
#: Row groups held in memory after their first read, newest last, as lists of digest-checked bytes.
#: Bounded, because the per-study RNA packs add up to about 900 MB and a session that walks every
#: study must not keep all of them. A pack written before one-file-per-row-group is one row group.
_GROUPS: dict = {}
_PACK_CACHE_BYTES = 256 * 1024 ** 2
_SMALL_PACK_BYTES = 8 * 1024 ** 2


def _pack_for(path: Path):
    """(pack file, path inside the pack) for a file under a packed folder, or None."""
    for parent in path.parents:
        if not parent.name:                      # the filesystem root has no sibling to look for
            break
        pack = parent.with_name(parent.name + SUFFIX)
        if pack.is_file():
            return pack, path.relative_to(parent).as_posix()
    return None


def read_bytes(path) -> bytes:
    """A file's exact bytes: from disk when it is there, else from the pack of its folder.

    Only the row group holding the file is read, checked against its digests and kept in a bounded
    cache; a file that is neither on disk nor in a pack raises FileNotFoundError, as
    `Path.read_bytes` would.
    """
    path = Path(path)
    if path.is_file():
        return path.read_bytes()
    found = _pack_for(path)
    if found is None:
        raise FileNotFoundError(path)
    pack, inner = found
    where = _index(pack).get(inner)
    if where is None:
        raise FileNotFoundError(path)
    group, row = where
    return _group(pack, group)[row]


def _index(pack: Path) -> dict:
    """{path inside the pack: (row group, row)}, from the small `path` column only; cached per pack."""
    return _opened(pack)[0]


def _opened(pack: Path) -> tuple:
    """(index, footer) of a pack, read once. The footer is kept so that reading one row group later
    does not parse the metadata of every row group again (a pack of 442 files has 442 of them)."""
    key = str(Path(pack).resolve())
    if key not in _PACKS:
        source = pq.ParquetFile(pack)
        names = source.read(columns=["path"]).column(0).to_pylist()
        index, start = {}, 0
        for group in range(source.num_row_groups):
            rows = source.metadata.row_group(group).num_rows
            index.update({name: (group, row) for row, name in enumerate(names[start:start + rows])})
            start += rows
        _PACKS[key] = (index, source.metadata)
    return _PACKS[key]


def _group(pack: Path, group: int) -> list:
    """The digest-checked bytes of one row group of a pack, cached (bounded, least recently used out)."""
    key = (str(Path(pack).resolve()), group)
    if key in _GROUPS:
        _GROUPS[key] = _GROUPS.pop(key)          # most recently used goes last
        return _GROUPS[key]
    source = pq.ParquetFile(pack, metadata=_opened(pack)[1])
    # A small pack (the metadata-only ones are a few hundred kB) is read whole: one read instead of one
    # per file. A large one is read a row group at a time.
    groups = (range(source.num_row_groups) if Path(pack).stat().st_size <= _SMALL_PACK_BYTES else [group])
    t = source.read_row_groups(list(groups), columns=["path", "data", "sha256"])
    paths, data, digests = (t.column(name).to_pylist() for name in ("path", "data", "sha256"))
    bad = [p for p, d, s in zip(paths, data, digests) if hashlib.sha256(d).hexdigest() != s]
    if bad:
        raise ValueError(f"{pack}: {len(bad)} files do not match their digest, e.g. {bad[:3]}")
    start = 0
    for g in groups:
        rows = source.metadata.row_group(g).num_rows
        _GROUPS[(key[0], g)] = data[start:start + rows]
        start += rows
    _GROUPS[key] = _GROUPS.pop(key)              # the one asked for is the most recent
    wanted = _GROUPS[key]
    while len(_GROUPS) > 1 and sum(len(b) for g in _GROUPS.values() for b in g) > _PACK_CACHE_BYTES:
        _GROUPS.pop(next(iter(_GROUPS)))
    return wanted


def clear_cache() -> None:
    """Forget every pack index and row group read so far (a pack was replaced on disk)."""
    _PACKS.clear()
    _GROUPS.clear()


def subfolders(folder) -> list:
    """Names of the sub-folders of `folder`, whether loose on disk or shipped as `<name>.pack.parquet`."""
    folder = Path(folder)
    if not folder.is_dir():
        return []
    names = {p.name for p in folder.iterdir() if p.is_dir() and not p.name.startswith(".")}
    names |= {p.name[:-len(SUFFIX)] for p in folder.iterdir() if p.is_file() and p.name.endswith(SUFFIX)}
    return sorted(names)


def files_in(folder) -> list:
    """Names of the files directly inside `folder`, from disk, or else from the pack of the folder."""
    folder = Path(folder)
    if folder.is_dir():
        return sorted(p.name for p in folder.iterdir() if p.is_file())
    found = _pack_for(folder / "_")
    if found is None:
        return []
    pack, inner = found
    prefix = inner[:-1]                          # "_" stood for the file name; what is left is the folder
    return sorted(p[len(prefix):] for p in _index(pack) if p.startswith(prefix) and "/" not in p[len(prefix):])


def sha256(path) -> str:
    """The hex SHA-256 of a file's exact bytes, from disk or from its pack."""
    return hashlib.sha256(read_bytes(path)).hexdigest()


def exists(path) -> bool:
    """Whether a file is on disk or in the pack of its folder (reads the pack's index, not its bytes)."""
    path = Path(path)
    if path.is_file():
        return True
    found = _pack_for(path)
    return found is not None and found[1] in _index(found[0])


def read_text(path, encoding: str = "utf-8") -> str:
    """A file's text, from disk or from the pack of its folder."""
    return read_bytes(path).decode(encoding)


def unread_folders(audit: Path, code: Path) -> list:
    """Sub-folders of `audit` whose name appears in no module under `code`: nothing reads them."""
    text = "\n".join(p.read_text(encoding="utf-8", errors="ignore") for p in Path(code).rglob("*.py"))
    out = []
    for folder in sorted(p for p in Path(audit).iterdir() if p.is_dir() and not p.name.startswith(".")):
        if not re.search(r"(?<![\w-])" + re.escape(folder.name) + r"(?![\w-])", text):
            out.append(folder)
    return out
