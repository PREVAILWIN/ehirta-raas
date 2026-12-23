"""Build the Euphorbia hirta constituent set from the WAPhytoChem interim tables.

Runs offline. Structure resolution against PubChem is a separate later step,
so that the set itself can be rebuilt and audited without network access.

Output: data/interim/constituent_set_raw.csv, one row per distinct source
assertion, with the source named on every row.

Usage: python scripts/02_build_constituent_set.py
"""
from __future__ import annotations

import csv
import datetime as dt
import gzip
import hashlib
import json
import sys
from pathlib import Path

SPECIES = "euphorbia hirta"

REPO = Path(__file__).resolve().parent.parent
WAPHYTOCHEM = REPO.parent / "waphytochem"
DUKE = WAPHYTOCHEM / "data" / "interim" / "duke_constituents.csv"
LOTUS = WAPHYTOCHEM / "data" / "raw" / "lotus" / "260413_frozen.csv.gz"

OUT_DIR = REPO / "data" / "interim"
OUT = OUT_DIR / "constituent_set_raw.csv"
PROVENANCE = REPO / "data" / "provenance.jsonl"

# Duke's tables mix discrete compounds with proximate-composition and bulk
# material entries. Excluded before structure resolution; the decision is
# recorded in docs/protocol.md section 1.2 and must not be changed silently.
NON_COMPOUND = {
    "FAT", "GUM", "PROTEIN", "RESIN", "WATER", "CAOUTCHOUC",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_duke() -> list[dict]:
    rows = []
    with DUKE.open(newline="", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh):
            if (r.get("gbif_species") or "").strip().lower() != SPECIES:
                continue
            name = (r.get("compound_name_raw") or "").strip()
            if not name:
                continue
            rows.append(
                {
                    "source": "DUKE",
                    "source_release": "Dr. Duke's via WAPhytoChem interim",
                    "compound_name": name,
                    "inchikey": "",
                    "plant_part": (r.get("plant_part") or "").strip(),
                    "amount_low_ppm": (r.get("amount_low_ppm") or "").strip(),
                    "amount_high_ppm": (r.get("amount_high_ppm") or "").strip(),
                    "reference": (r.get("reference") or "").strip(),
                    "excluded_non_compound": "yes" if name.upper() in NON_COMPOUND else "no",
                }
            )
    return rows


def read_lotus() -> list[dict]:
    rows = []
    with gzip.open(LOTUS, mode="rt", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh):
            if SPECIES not in (r.get("organism_name") or "").lower():
                continue
            rows.append(
                {
                    "source": "LOTUS",
                    "source_release": "LOTUS frozen 2026-04-13",
                    "compound_name": "",
                    "inchikey": (r.get("structure_inchikey") or "").strip(),
                    "plant_part": "",
                    "amount_low_ppm": "",
                    "amount_high_ppm": "",
                    "reference": (r.get("reference_doi") or "").strip(),
                    "excluded_non_compound": "no",
                }
            )
    return rows


def main() -> int:
    for path in (DUKE, LOTUS):
        if not path.exists():
            print(f"missing input: {path}", file=sys.stderr)
            print("Run the WAPhytoChem pipeline first.", file=sys.stderr)
            return 1

    duke = read_duke()
    lotus = read_lotus()
    rows = duke + lotus

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fields = [
        "source", "source_release", "compound_name", "inchikey", "plant_part",
        "amount_low_ppm", "amount_high_ppm", "reference", "excluded_non_compound",
    ]
    with OUT.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    duke_names = {r["compound_name"] for r in duke}
    duke_kept = {r["compound_name"] for r in duke if r["excluded_non_compound"] == "no"}
    lotus_keys = {r["inchikey"] for r in lotus if r["inchikey"]}
    lotus_refs = {r["reference"] for r in lotus if r["reference"]}

    print(f"Duke assertions           : {len(duke)}")
    print(f"Duke distinct names       : {len(duke_names)}")
    print(f"Duke excluded             : {len(duke_names) - len(duke_kept)}")
    print(f"Duke candidate ligands    : {len(duke_kept)}")
    print(f"LOTUS rows                : {len(lotus)}")
    print(f"LOTUS distinct InChIKeys  : {len(lotus_keys)}")
    print(f"LOTUS distinct references : {len(lotus_refs)}")
    print(f"written                   : {OUT}")
    print()
    print("Next: structure resolution against PubChem (script 04).")
    print("Distinct-structure count is unknown until names and InChIKeys are")
    print("resolved onto a common identifier. Do not quote a union figure before then.")

    PROVENANCE.parent.mkdir(parents=True, exist_ok=True)
    entry = {
        "name": "constituent_set_raw",
        "kind": "derived_table",
        "written_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "inputs": [
            {"path": str(DUKE), "sha256": sha256(DUKE)},
            {"path": str(LOTUS), "sha256": sha256(LOTUS)},
        ],
        "local_path": str(OUT),
        "bytes": OUT.stat().st_size,
        "sha256": sha256(OUT),
        "rows": len(rows),
        "licence": "Dr. Duke's: public domain (US Government work). LOTUS: CC0 1.0.",
        "notes": (
            "Euphorbia hirta constituent assertions for Project 2. Source named on "
            "every row; no merging into unattributed claims. Non-compound Duke "
            "entries flagged, not deleted."
        ),
    }
    with PROVENANCE.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(entry, ensure_ascii=False) + "\n")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
