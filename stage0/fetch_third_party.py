#!/usr/bin/env python3
"""Fetch the third-party inputs of stage 0 into ../third_party (git-ignored).

- RSSALib (V. H. Thanh, GPL-3.0): git clone of https://github.com/vo-hong-thanh/RSSALib
- The five BioNetGen benchmark networks used by Catalyst's PLOS Comp. Biol. 2023 benchmarks
  (MIT): https://github.com/SciML/Catalyst_PLOS_COMPBIO_2023, Benchmarks/Data/*.net and *.bngl

Records the RSSALib commit and a SHA-256 for every downloaded file in third_party/MANIFEST.json,
so later runs can check they use the same inputs.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TP = ROOT / "third_party"
CATALYST_REPO = "SciML/Catalyst_PLOS_COMPBIO_2023"
CATALYST_MODELS = ["multistate", "multisite2", "egfr_net", "BCR", "fceri_gamma2"]
RSSALIB_URL = "https://github.com/vo-hong-thanh/RSSALib"
UA = {"User-Agent": "ssa-zc706-stage0/1.0"}


def _get(url: str) -> bytes:
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
        return r.read()


def main() -> int:
    TP.mkdir(exist_ok=True)
    manifest: dict = {"catalyst_repo": CATALYST_REPO, "files": {}}

    # Pin the Catalyst repo to its current HEAD commit so the URLs are immutable.
    head = json.loads(_get(f"https://api.github.com/repos/{CATALYST_REPO}/commits/HEAD"))["sha"]
    manifest["catalyst_commit"] = head
    out = TP / "catalyst_models"
    out.mkdir(exist_ok=True)
    for m in CATALYST_MODELS:
        for ext in (".net", ".bngl"):
            name = m + ext
            data = _get(f"https://raw.githubusercontent.com/{CATALYST_REPO}/{head}/Benchmarks/Data/{name}")
            (out / name).write_bytes(data)
            manifest["files"][f"catalyst_models/{name}"] = hashlib.sha256(data).hexdigest()
            print(f"  {name:24s} {len(data):>9,d} B")

    rssa = TP / "RSSALib"
    if not rssa.exists():
        subprocess.run(["git", "clone", "--quiet", RSSALIB_URL, str(rssa)], check=True)
    manifest["rssalib_commit"] = subprocess.run(
        ["git", "-C", str(rssa), "rev-parse", "HEAD"], check=True, capture_output=True, text=True
    ).stdout.strip()

    (TP / "MANIFEST.json").write_text(json.dumps(manifest, indent=2))
    print(f"Catalyst models @ {head[:10]}, RSSALib @ {manifest['rssalib_commit'][:10]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
