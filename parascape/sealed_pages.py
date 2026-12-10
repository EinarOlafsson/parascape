"""The network page data, sealed for the public data release and unsealed with the organism password (instruction 130).

Einar 2026-12-10: the network pages stay password-protected outside the website too. The data release ships the
page CODE readable (the template ``protected/<page>/index.html``, the site partials and assets) and every page
DATA file -- ``org.json``, everything under ``assets/`` and the live-compute export of the organism -- sealed.
Each organism has its own password, the one of its website page (``PARASCAPE_NETWORK_PASSWORD`` for
*T. gondii*, ``PARASCAPE_PF_PASSWORD`` for *P. falciparum*).

**Sealing, file by file, as the website build does** (`site-src/tools/build.mjs` ``sealAssets``): for a file
with bytes ``body`` and digest ``sum = sha256(body)`` of the page ``name``::

    key = HMAC-SHA256(password, "sealed-asset-key\\0" + name + "\\0" + sum)
    iv  = HMAC-SHA256(password, "sealed-asset-iv\\0"  + name + "\\0" + sum)[:12]
    sealed = AES-256-GCM(key, iv, body) + tag,  stored as sha256(key + iv)[:16].bin

**The index.** On the website the keys travel inside the page HTML, which StatiCrypt encrypts with the password.
Here they travel in ``sealed/<name>/index.bin``: a JSON list {relative path: file, key, iv, sha256, size}
encrypted with AES-256-GCM under ``PBKDF2-HMAC-SHA256(password, "parascape-sealed-index\\0" + name,
INDEX_ROUNDS)``. A wrong password fails the GCM tag of the index (`WrongPassword`); every unsealed file is
checked against its digest.

**Unsealing** writes the plain page tree into the user cache (:func:`cache_root`), laid out as
`parascape.network_page.find_root` expects, with a marker naming the index it came from, so a page is unsealed
once per release and opened without a password afterwards.

Nothing here reads a password from anywhere but its argument; the caller (the app prompt, the staging script
reading the environment) owns it, and it is never written down.
"""
from __future__ import annotations

import hashlib
import hmac
import json
import os
import shutil

#: PBKDF2 rounds of the index key (the password guards everything; the file keys are derived from it)
INDEX_ROUNDS = 600_000
#: the environment variable of each page's password, as in the website build (`build.mjs` PAGE_PASSWORD_ENV)
PASSWORD_ENV = {"parascape-network": "PARASCAPE_NETWORK_PASSWORD", "parascape-network-pf": "PARASCAPE_PF_PASSWORD"}
#: shortest password accepted for sealing (as the website build)
MIN_PASSWORD = 16
MARKER = ".unsealed.json"


class WrongPassword(ValueError):
    """The password does not open this page's index."""


def _aes():
    from cryptography.hazmat.primitives.ciphers.aead import AESGCM
    return AESGCM


def _file_key(password: str, name: str, digest: bytes) -> tuple:
    pw = password.encode("utf-8")
    key = hmac.new(pw, b"sealed-asset-key\\0" + name.encode() + b"\\0" + digest, hashlib.sha256).digest()
    iv = hmac.new(pw, b"sealed-asset-iv\\0" + name.encode() + b"\\0" + digest, hashlib.sha256).digest()[:12]
    return key, iv


def _index_key(password: str, name: str) -> bytes:
    return hashlib.pbkdf2_hmac("sha256", password.encode("utf-8"), b"parascape-sealed-index\0" + name.encode(),
                               INDEX_ROUNDS)


def file_name(key: bytes, iv: bytes) -> str:
    """The stored name of a sealed file: derived from its key, so the index can be built from digests alone
    (without the file bytes) and the name says nothing about the content."""
    return hashlib.sha256(key + iv).hexdigest()[:16] + ".bin"


def seal_bytes(body: bytes, password: str, name: str) -> tuple:
    """(sealed bytes, file name, key hex, iv hex, sha256 hex) of one file; key and IV as `build.mjs` sealOne."""
    digest = hashlib.sha256(body).digest()
    key, iv = _file_key(password, name, digest)
    enc = _aes()(key).encrypt(iv, body, None)
    return enc, file_name(key, iv), key.hex(), iv.hex(), digest.hex()


def index_entries(name: str, digests: dict, password: str) -> dict:
    """{relative path: {file, key, iv, sha256, size}} from {relative path: (sha256 hex, size)}: what the index
    holds, computed from the digests only (`.github/workflows/seal-app-index.yml` in site-src does the same
    with the password secrets, so no data and no password meet on one machine)."""
    out = {}
    for rel in sorted(digests):
        digest, size = digests[rel]
        key, iv = _file_key(password, name, bytes.fromhex(digest))
        out[rel] = {"file": file_name(key, iv), "key": key.hex(), "iv": iv.hex(), "sha256": digest, "size": int(size)}
    return out


def index_plain(name: str, entries: dict) -> bytes:
    """The index bytes before encryption (canonical JSON)."""
    return json.dumps({"format": 1, "page": name, "files": entries}, sort_keys=True).encode()


def index_blob(plain: bytes, password: str, name: str) -> bytes:
    """index.bin: IV + AES-256-GCM of the index under the PBKDF2 key of the password (deterministic IV)."""
    k = _index_key(password, name)
    iv = hmac.new(k, b"index-iv\0" + hashlib.sha256(plain).digest(), hashlib.sha256).digest()[:12]
    return iv + _aes()(k).encrypt(iv, plain, None)


def seal_with_entries(files: dict, dest: str, name: str, entries: dict, blob: bytes) -> dict:
    """Seal `files` ({relative path: source file}) with keys already derived (`index_entries`, e.g. delivered
    by the site-src workflow) and place the matching `blob` as index.bin. Every file's digest and size must
    match its entry and every entry must have its file; returns {"files", "bytes"}."""
    if set(files) != set(entries):
        raise ValueError(f"{name}: files and index differ ({len(set(files) ^ set(entries))} paths)")
    out_dir = os.path.join(dest, "sealed", name)
    os.makedirs(out_dir, exist_ok=True)
    total = 0
    for rel in sorted(files):
        with open(files[rel], "rb") as fh:
            body = fh.read()
        e = entries[rel]
        if hashlib.sha256(body).hexdigest() != e["sha256"] or len(body) != e["size"]:
            raise ValueError(f"{name}/{rel}: the file changed since its digest was taken")
        key, iv = bytes.fromhex(e["key"]), bytes.fromhex(e["iv"])
        if file_name(key, iv) != e["file"]:
            raise ValueError(f"{name}/{rel}: entry file name does not match its key")
        enc = _aes()(key).encrypt(iv, body, None)
        with open(os.path.join(out_dir, e["file"]), "wb") as fh:
            fh.write(enc)
        total += len(enc)
    with open(os.path.join(out_dir, "index.bin"), "wb") as fh:
        fh.write(blob)
    return {"files": len(entries), "bytes": total + len(blob)}


def seal_page(files: dict, dest: str, password: str, name: str) -> dict:
    """Seal `files` ({relative path: source file}) into ``dest/sealed/<name>/``; returns {"files", "bytes"}.

    Deterministic: the same files and password give the same bytes (the release archive is reproducible)."""
    if len(password or "") < MIN_PASSWORD:
        raise ValueError(f"the password of {name} is missing or shorter than {MIN_PASSWORD} characters")
    digests = {}
    for rel, f in files.items():
        with open(f, "rb") as fh:
            body = fh.read()
        digests[rel] = (hashlib.sha256(body).hexdigest(), len(body))
    entries = index_entries(name, digests, password)
    return seal_with_entries(files, dest, name, entries, index_blob(index_plain(name, entries), password, name))


def is_sealed(root: str, name: str) -> bool:
    """Whether `root` holds the sealed data of page `name`."""
    return bool(root) and os.path.isfile(os.path.join(root, "sealed", name, "index.bin"))


def index_id(root: str, name: str) -> str:
    """The digest of a sealed page's index (which release its cache came from)."""
    with open(os.path.join(root, "sealed", name, "index.bin"), "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def read_index(root: str, name: str, password: str) -> dict:
    """The decrypted index of a sealed page; `WrongPassword` when the password does not open it."""
    from cryptography.exceptions import InvalidTag
    with open(os.path.join(root, "sealed", name, "index.bin"), "rb") as fh:
        blob = fh.read()
    try:
        plain = _aes()(_index_key(password or "", name)).decrypt(blob[:12], blob[12:], None)
    except InvalidTag:
        raise WrongPassword(f"that is not the password of {name}") from None
    return json.loads(plain)


def cache_root() -> str:
    """Where unsealed pages are kept: ``$PARASCAPE_PAGE_CACHE``, else the user cache folder."""
    env = os.environ.get("PARASCAPE_PAGE_CACHE")
    if env:
        return env
    if os.name == "nt":
        base = os.environ.get("LOCALAPPDATA") or os.path.expanduser("~")
    else:
        base = os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache")
    return os.path.join(base, "parascape", "network_page")


def is_unsealed(root: str, name: str, cache: str) -> bool:
    """Whether `cache` holds page `name` unsealed from THIS release's index."""
    try:
        with open(os.path.join(cache, "protected", name, MARKER), encoding="utf-8") as fh:
            return json.load(fh).get("index") == index_id(root, name)
    except Exception:
        return False


def _copy_code(root: str, cache: str) -> None:
    """The readable page code next to the unsealed data: site files, API list and every page template."""
    for rel in (os.path.join("src", "_partials"), os.path.join("src", "assets")):
        src, dst = os.path.join(root, rel), os.path.join(cache, rel)
        if os.path.isdir(src):
            shutil.copytree(src, dst, dirs_exist_ok=True)
    for rel in (os.path.join("data", "parascape_api_modules.json"),):
        if os.path.isfile(os.path.join(root, rel)):
            os.makedirs(os.path.dirname(os.path.join(cache, rel)), exist_ok=True)
            shutil.copyfile(os.path.join(root, rel), os.path.join(cache, rel))
    prot = os.path.join(root, "protected")
    for page in (os.listdir(prot) if os.path.isdir(prot) else ()):
        t = os.path.join(prot, page, "index.html")
        if os.path.isfile(t):
            os.makedirs(os.path.join(cache, "protected", page), exist_ok=True)
            shutil.copyfile(t, os.path.join(cache, "protected", page, "index.html"))


def unseal(root: str, name: str, password: str, cache: str | None = None, progress=None) -> str:
    """Unseal page `name` of the sealed tree `root` into `cache` (default :func:`cache_root`); returns `cache`.

    Index paths starting ``live_inputs/`` go to ``<cache>/live_inputs/...``, all others under
    ``<cache>/protected/<name>/``. `WrongPassword` before anything is written when the password is wrong;
    ValueError when a file does not match its digest."""
    from cryptography.exceptions import InvalidTag
    index = read_index(root, name, password)
    cache = cache or cache_root()
    page_dir = os.path.join(cache, "protected", name)
    if os.path.isdir(page_dir) and not is_unsealed(root, name, cache):
        shutil.rmtree(page_dir)                          # another release's files: none may linger
    _copy_code(root, cache)
    os.makedirs(page_dir, exist_ok=True)
    try:
        os.remove(os.path.join(page_dir, MARKER))
    except FileNotFoundError:
        pass
    files = index["files"]
    for i, (rel, e) in enumerate(sorted(files.items())):
        with open(os.path.join(root, "sealed", name, e["file"]), "rb") as fh:
            enc = fh.read()
        try:
            body = _aes()(bytes.fromhex(e["key"])).decrypt(bytes.fromhex(e["iv"]), enc, None)
        except InvalidTag:
            raise ValueError(f"{rel}: the sealed file is damaged") from None
        if hashlib.sha256(body).hexdigest() != e["sha256"]:
            raise ValueError(f"{rel}: the unsealed file does not match its digest")
        target = os.path.join(cache, rel) if rel.startswith("live_inputs/") else os.path.join(page_dir, rel)
        os.makedirs(os.path.dirname(target), exist_ok=True)
        tmp = target + ".part"
        with open(tmp, "wb") as fh:
            fh.write(body)
        os.replace(tmp, target)
        if progress:
            progress(i + 1, len(files))
    with open(os.path.join(page_dir, MARKER), "w", encoding="utf-8") as fh:
        json.dump({"index": index_id(root, name)}, fh)
    return cache
