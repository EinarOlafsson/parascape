"""Stage the app network pages into a data release folder (instruction 130).

The app shows the website network page of each organism and computes locally on its live-compute export
(`parascape.network_page`). For an installed app these files come with the data release, under
``<data>/network_page``; this copies them there from the website source and the two exports, with every page
data file and both exports SEALED with the organism password (`parascape.sealed_pages`), read from the same
environment variables as the website build (PARASCAPE_NETWORK_PASSWORD, PARASCAPE_PF_PASSWORD; never an
argument, never printed). Only page code stays readable.

    PARASCAPE_NETWORK_PASSWORD=... PARASCAPE_PF_PASSWORD=... python scripts/stage_network_page.py \
        --dest STAGE/network_page [--site /media/carruthers/mnt3/claude/site-src] [--tg LIVE_TG] [--pf LIVE_PF]

Then `scripts/build_data_release.py --source STAGE` ships the folder. Refuses a non-empty destination and a
missing or short password. --readable stages an unsealed copy (local use only, never for a release).
"""
from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def main(argv=None) -> int:
    from parascape import network_page as NP
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dest", required=True)
    ap.add_argument("--site", default=NP.WORKSTATION_SITE)
    ap.add_argument("--tg", default=None, help="T. gondii live-compute export (default: network_page.live_inputs_dir)")
    ap.add_argument("--pf", default=None, help="P. falciparum live-compute export (default: network_page.live_inputs_dir)")
    ap.add_argument("--readable", action="store_true", help="do not seal (a private local copy, never a release)")
    a = ap.parse_args(argv)
    live = {"tg": a.tg or NP.live_inputs_dir("tg"), "pf": a.pf or NP.live_inputs_dir("pf")}
    missing = [o for o, d in live.items() if not d]
    if missing:
        raise SystemExit(f"no live-compute export for {', '.join(missing)}")
    passwords = None
    if not a.readable:
        from parascape import sealed_pages as SP
        passwords = {o: os.environ.get(SP.PASSWORD_ENV[NP.ORGANISMS[o][0]], "") for o in NP.ORGANISMS}
        short = [SP.PASSWORD_ENV[NP.ORGANISMS[o][0]] for o, pw in passwords.items() if len(pw) < SP.MIN_PASSWORD]
        if short:
            raise SystemExit(f"{', '.join(short)} missing or shorter than {SP.MIN_PASSWORD} characters; refusing to stage")
    out = NP.stage(a.dest, a.site, live, passwords)
    print(json.dumps({**out, "mb": round(out["bytes"] / 1e6, 1)}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
