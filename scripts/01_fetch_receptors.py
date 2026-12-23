"""Download the receptor structures named in config/targets.csv from RCSB.

Writes coordinates to data/raw/pdb/ and appends one provenance entry per file
at the time of the pull. Existing files are not re-downloaded unless --force
is given, so the access date in the provenance log stays truthful.

Usage: python scripts/01_fetch_receptors.py [--force]
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import ssl
import subprocess
import sys
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
TARGETS = REPO / "config" / "targets.csv"
RAW = REPO / "data" / "raw" / "pdb"
PROVENANCE = REPO / "data" / "provenance.jsonl"

COORD_URL = "https://files.rcsb.org/download/{}.pdb"
ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{}"
UA = {"User-Agent": "ehirta-raas/1.0 (academic research; contact via repository)"}


def _context() -> ssl.SSLContext | None:
    """Use certifi's CA bundle when available; the bare interpreter on this
    machine has no usable local issuer store."""
    try:
        import certifi  # type: ignore
    except ImportError:
        return None
    return ssl.create_default_context(cafile=certifi.where())


def fetch(url: str) -> bytes:
    """urllib first, curl as fallback where no CA bundle is available."""
    try:
        req = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(req, timeout=60, context=_context()) as fh:
            return fh.read()
    except ssl.SSLError:
        pass
    except urllib.error.URLError as exc:
        if not isinstance(getattr(exc, "reason", None), ssl.SSLError):
            raise

    out = subprocess.run(
        ["curl", "-sS", "--fail", "--max-time", "90",
         "-H", UA["User-Agent"] and f"User-Agent: {UA['User-Agent']}", url],
        capture_output=True,
    )
    if out.returncode != 0:
        raise RuntimeError(f"fetch failed for {url}: {out.stderr.decode(errors='replace')}")
    return out.stdout


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def already_logged(pdb_id: str) -> bool:
    if not PROVENANCE.exists():
        return False
    with PROVENANCE.open(encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                if json.loads(line).get("name") == f"pdb_{pdb_id.lower()}":
                    return True
            except json.JSONDecodeError:
                continue
    return False


def main(argv: list[str]) -> int:
    force = "--force" in argv

    if not TARGETS.exists():
        print(f"missing {TARGETS}", file=sys.stderr)
        return 1

    with TARGETS.open(newline="", encoding="utf-8") as fh:
        targets = list(csv.DictReader(fh))

    RAW.mkdir(parents=True, exist_ok=True)
    PROVENANCE.parent.mkdir(parents=True, exist_ok=True)

    for t in targets:
        pdb_id = t["pdb_id"].strip().upper()
        dest = RAW / f"{pdb_id}.pdb"

        if dest.exists() and not force:
            print(f"{pdb_id}: already present, skipping")
            continue

        print(f"{pdb_id}: downloading ...", end=" ", flush=True)
        data = fetch(COORD_URL.format(pdb_id))
        dest.write_bytes(data)
        print(f"{len(data):,} bytes")

        # Entry metadata, so the release date and resolution recorded here come
        # from RCSB at pull time rather than from config/targets.csv.
        released = resolution = "unknown"
        try:
            meta = json.loads(fetch(ENTRY_URL.format(pdb_id)).decode("utf-8"))
            released = (meta.get("rcsb_accession_info") or {}).get("initial_release_date", "")[:10]
            res = (meta.get("rcsb_entry_info") or {}).get("resolution_combined") or []
            resolution = res[0] if res else "unknown"
        except Exception as exc:  # metadata is useful, not essential
            print(f"  (metadata unavailable: {exc})")

        if already_logged(pdb_id) and not force:
            continue

        entry = {
            "name": f"pdb_{pdb_id.lower()}",
            "kind": "source_download",
            "accessed_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "source_url": COORD_URL.format(pdb_id),
            "source_version": f"RCSB entry {pdb_id}, initial release {released}",
            "licence": "CC0 1.0 Universal (RCSB PDB coordinate data)",
            "local_path": str(dest),
            "bytes": len(data),
            "sha256": sha256_bytes(data),
            "notes": (
                f"{t['protein']}. Resolution {resolution} A. "
                f"Co-crystal ligand {t['cocrystal_ligand']} ({t['cocrystal_name']}). "
                f"Docking uses chain {t['use_chain']} only. {t['notes']}"
            ),
        }
        with PROVENANCE.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(entry, ensure_ascii=False) + "\n")

    print()
    print(f"coordinates in {RAW}")
    print(f"provenance in  {PROVENANCE}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
