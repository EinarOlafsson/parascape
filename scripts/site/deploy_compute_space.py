"""Create and update the Hugging Face side of ParaScape live compute (`parascape.live_compute`).

  inputs   create the PRIVATE dataset einarolafsson/parascape-live-inputs and upload the export
           (scripts/site/export_live_inputs.py output: manifest.json, genes.parquet, columns.parquet, blocks.npz)
  cache    create the PRIVATE dataset einarolafsson/parascape-live-cache (results/<key>.json.gz, index.jsonl)
  space    create the PUBLIC Docker Space einarolafsson/parascape-compute, vendor the package modules it needs
           (the same files as the desktop app, commit recorded in parascape/VENDORED), upload, and set the Space
           secret PARASCAPE_KEY from KEY_FILE (a random 40-character key made on first use, mode 600, never printed)

The Space reads the inputs and writes the cache with its secret HF_TOKEN, which Einar creates by hand as a
fine-grained token (read: parascape-live-inputs, write: parascape-live-cache); the Hub API cannot create tokens and
the account token must never go into the Space. Authentication here: the local Hugging Face login.

Run with an environment that has huggingface_hub (~/anaconda3/envs/spacr/bin/python).
"""
from __future__ import annotations

import argparse
import os
import secrets
import shutil
import string
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
INPUTS_REPO = "einarolafsson/parascape-live-inputs"
CACHE_REPO = "einarolafsson/parascape-live-cache"
SPACE = "einarolafsson/parascape-compute"
EXPORT = "/media/carruthers/mnt2/parascape/live_inputs"
KEY_FILE = os.path.join(EXPORT, ".space_key")
INPUT_FILES = ("manifest.json", "genes.parquet", "columns.parquet", "blocks.npz")
#: the package modules the service imports (live_compute -> cluster_all, cluster_search -> infer_benchmark)
VENDORED = ("__init__.py", "live_compute.py", "cluster_all.py", "cluster_search.py", "infer_benchmark.py")


def _key() -> str:
    if os.path.exists(KEY_FILE):
        return open(KEY_FILE).read().strip()
    alphabet = string.ascii_letters + string.digits
    key = "".join(secrets.choice(alphabet) for _ in range(40))
    fd = os.open(KEY_FILE, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w") as fh:
        fh.write(key + "\n")
    return key


def inputs(api, export):
    api.create_repo(INPUTS_REPO, repo_type="dataset", private=True, exist_ok=True)
    if not api.repo_info(INPUTS_REPO, repo_type="dataset").private:
        raise SystemExit(f"{INPUTS_REPO} is not private; stopping")
    for f in INPUT_FILES:
        api.upload_file(path_or_fileobj=os.path.join(export, f), path_in_repo=f, repo_id=INPUTS_REPO,
                        repo_type="dataset", commit_message=f"live inputs: {f}")
    print(f"uploaded {len(INPUT_FILES)} files to {INPUTS_REPO} (private)")


def cache(api):
    api.create_repo(CACHE_REPO, repo_type="dataset", private=True, exist_ok=True)
    if not api.repo_info(CACHE_REPO, repo_type="dataset").private:
        raise SystemExit(f"{CACHE_REPO} is not private; stopping")
    print(f"{CACHE_REPO} ready (private)")


def space(api):
    commit = subprocess.run(["git", "-C", REPO, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", REPO, "status", "--porcelain", "--", *[f"parascape/{f}" for f in VENDORED]],
                           capture_output=True, text=True).stdout.strip()
    if dirty:
        raise SystemExit(f"commit the vendored modules first:\n{dirty}")
    with tempfile.TemporaryDirectory() as d:
        shutil.copytree(os.path.join(REPO, "space", "parascape-compute"), d, dirs_exist_ok=True)
        os.makedirs(os.path.join(d, "parascape"))
        for f in VENDORED:
            shutil.copy2(os.path.join(REPO, "parascape", f), os.path.join(d, "parascape", f))
        open(os.path.join(d, "parascape", "VENDORED"), "w").write(
            f"https://github.com/EinarOlafsson/parascape commit {commit}\nfiles: {', '.join(VENDORED)}\n")
        api.create_repo(SPACE, repo_type="space", space_sdk="docker", private=False, exist_ok=True)
        api.add_space_secret(SPACE, "PARASCAPE_KEY", _key(), description="request key (X-ParaScape-Key)")
        api.upload_folder(folder_path=d, repo_id=SPACE, repo_type="space",
                          commit_message=f"parascape-compute from {commit[:10]}")
    print(f"{SPACE} uploaded from {commit[:10]}; PARASCAPE_KEY set from {KEY_FILE}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("what", choices=("inputs", "cache", "space"), nargs="+")
    ap.add_argument("--export", default=EXPORT)
    args = ap.parse_args(argv)
    from huggingface_hub import HfApi
    api = HfApi()
    for w in args.what:
        {"inputs": lambda: inputs(api, args.export), "cache": lambda: cache(api), "space": lambda: space(api)}[w]()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
