"""Resolve the Euphorbia hirta constituent set onto PubChem structures.

Duke's supplies compound names; LOTUS supplies InChIKeys. Neither is a
structure. This script resolves both onto a common identifier so the two
sources can be compared and deduplicated, and so the set can be built into
3D ligands downstream.

Deduplication is on the first block of the InChIKey (14 characters, the
connectivity skeleton), which collapses synonyms and spelling variants
without collapsing distinct compounds. Stereoisomers sharing a skeleton are
reported together with their full keys retained, so the choice of which to
dock stays explicit rather than accidental.

Nothing is silently dropped. Every name that fails to resolve is written to
data/interim/unresolved.csv with the reason.

Responses are cached under data/raw/pubchem/, so a re-run costs no requests
and the resolution is reproducible offline.

Usage:
    python scripts/04_resolve_structures.py [--sleep 0.25] [--limit N] [--refresh]

PubChem asks for no more than 5 requests per second. The default sleep keeps
this script inside that limit; do not lower it.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import ssl
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
RAW_IN = REPO / "data" / "interim" / "constituent_set_raw.csv"
CACHE = REPO / "data" / "raw" / "pubchem"
OUT_RESOLVED = REPO / "data" / "interim" / "constituent_set_resolved.csv"
OUT_UNRESOLVED = REPO / "data" / "interim" / "unresolved.csv"
PROVENANCE = REPO / "data" / "provenance.jsonl"

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"

# SMILES is the stereochemistry-bearing field. PubChem still accepts the older
# name CanonicalSMILES on input but returns it as ConnectivitySMILES, which is
# flat and would silently discard stereochemistry before 3D generation.
PROPS = (
    "MolecularFormula,MolecularWeight,SMILES,InChIKey,"
    "XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount"
)

UA = "ehirta-raas/1.0 (academic research; contact via repository)"

# Names that are truncated or indefinite in the source and cannot denote a
# single structure. Recorded here rather than discovered as a 404, so the
# reason is explicit in the output.
KNOWN_INDEFINITE = {
    "TANNIC-ACID": "mixture of variable composition, not a single structure",
    "CHLOROPHENOLIC-ACID": "not a specific compound name",
    "12-DEOXYPHORBOL-13-PHENYLACETATE-16-O-ALPHA-METHYLETC.":
        "name is truncated in the source database",
}


def _context() -> ssl.SSLContext | None:
    try:
        import certifi  # type: ignore
    except ImportError:
        return None
    return ssl.create_default_context(cafile=certifi.where())


def fetch(url: str) -> tuple[int, bytes]:
    """Return (status, body). urllib first, curl where no CA bundle exists."""
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=45, context=_context()) as fh:
            return fh.getcode(), fh.read()
    except urllib.error.HTTPError as exc:
        return exc.code, exc.read()
    except (ssl.SSLError, urllib.error.URLError) as exc:
        if isinstance(exc, urllib.error.URLError) and not isinstance(
            getattr(exc, "reason", None), ssl.SSLError
        ):
            raise

    out = subprocess.run(
        ["curl", "-sS", "--max-time", "45", "-H", f"User-Agent: {UA}",
         "-w", "\n%{http_code}", url],
        capture_output=True,
    )
    if out.returncode != 0:
        raise RuntimeError(f"fetch failed: {out.stderr.decode(errors='replace')}")
    body, _, code = out.stdout.rpartition(b"\n")
    return int(code.strip() or 0), body


def cache_path(kind: str, key: str) -> Path:
    safe = hashlib.sha1(key.encode("utf-8")).hexdigest()[:16]
    return CACHE / f"{kind}_{safe}.json"


def lookup(kind: str, key: str, sleep: float, refresh: bool) -> tuple[int, dict | None]:
    """kind is 'name' or 'inchikey'. Cached responses cost no request."""
    cp = cache_path(kind, key)
    if cp.exists() and not refresh:
        raw = json.loads(cp.read_text(encoding="utf-8"))
        return raw.get("status", 0), raw.get("body")

    url = f"{BASE}/{kind}/{urllib.parse.quote(key, safe='')}/property/{PROPS}/JSON"
    status, body = fetch(url)
    time.sleep(sleep)

    parsed = None
    if status == 200:
        try:
            parsed = json.loads(body.decode("utf-8"))
        except json.JSONDecodeError:
            status = -1

    cp.parent.mkdir(parents=True, exist_ok=True)
    cp.write_text(
        json.dumps({"query": key, "kind": kind, "url": url,
                    "status": status, "body": parsed}, ensure_ascii=False),
        encoding="utf-8",
    )
    return status, parsed


def name_variants(name: str) -> list[tuple[str, str]]:
    """Ordered (query, match_mode) candidates for one Duke name.

    Only conservative normalisations: case, and hyphens as word separators.
    Nothing here removes or shortens a chemical qualifier. Dropping
    '-3,5-DIGLUCOSIDE' from PELARGONIN-3,5-DIGLUCOSIDE would resolve, but to
    the aglycone-named parent rather than the glycoside the source reported,
    which is a different compound. Such a match must be made by hand, with the
    reasoning recorded, not by this script.
    """
    seen: set[str] = set()
    out: list[tuple[str, str]] = []
    for query, mode in (
        (name, "exact"),
        (name.lower(), "lowercase"),
        (name.lower().replace("-", " ").strip(), "hyphen_as_space"),
    ):
        q = " ".join(query.split())
        if q and q not in seen:
            seen.add(q)
            out.append((q, mode))
    return out


def first_property(payload: dict | None) -> dict | None:
    if not payload:
        return None
    props = (payload.get("PropertyTable") or {}).get("Properties") or []
    return props[0] if props else None


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main(argv: list[str]) -> int:
    sleep = 0.25
    limit = None
    refresh = "--refresh" in argv
    if "--sleep" in argv:
        sleep = float(argv[argv.index("--sleep") + 1])
    if "--limit" in argv:
        limit = int(argv[argv.index("--limit") + 1])

    if not RAW_IN.exists():
        print(f"missing {RAW_IN}; run 02_build_constituent_set.py first", file=sys.stderr)
        return 1

    with RAW_IN.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))

    duke_names: dict[str, list[dict]] = defaultdict(list)
    lotus_keys: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        if r["source"] == "DUKE":
            if r["excluded_non_compound"] == "yes":
                continue
            duke_names[r["compound_name"]].append(r)
        elif r["source"] == "LOTUS" and r["inchikey"]:
            lotus_keys[r["inchikey"]].append(r)

    queries: list[tuple[str, str]] = (
        [("name", n) for n in sorted(duke_names)]
        + [("inchikey", k) for k in sorted(lotus_keys)]
    )
    if limit:
        queries = queries[:limit]

    print(f"resolving {len(queries)} queries "
          f"({len(duke_names)} Duke names, {len(lotus_keys)} LOTUS keys)")
    print(f"cache: {CACHE}")
    print()

    # skeleton -> aggregated record
    structures: dict[str, dict] = {}
    unresolved: list[dict] = []
    requests_made = 0

    for i, (kind, key) in enumerate(queries, 1):
        if kind == "name" and key.upper() in KNOWN_INDEFINITE:
            unresolved.append({
                "source": "DUKE", "query": key, "kind": kind,
                "http_status": "", "reason": KNOWN_INDEFINITE[key.upper()],
            })
            continue

        candidates = name_variants(key) if kind == "name" else [(key, "exact")]

        prop = None
        status = 0
        match_mode = ""
        tried: list[str] = []
        for query, mode in candidates:
            tried.append(f"{mode}:{query}")
            cached = cache_path(kind, query).exists() and not refresh
            status, payload = lookup(kind, query, sleep, refresh)
            if not cached:
                requests_made += 1
            prop = first_property(payload)
            if status == 200 and prop:
                match_mode = mode
                break
            prop = None

        if not prop:
            unresolved.append({
                "source": "DUKE" if kind == "name" else "LOTUS",
                "query": key, "kind": kind, "http_status": status,
                "reason": ("no PubChem record for this identifier"
                           if status == 404 else "lookup failed")
                          + (f"; tried {len(tried)} variants" if len(tried) > 1 else ""),
            })
            continue

        ikey = (prop.get("InChIKey") or "").strip()
        if not ikey:
            unresolved.append({
                "source": "DUKE" if kind == "name" else "LOTUS",
                "query": key, "kind": kind, "http_status": status,
                "reason": "PubChem record carries no InChIKey",
            })
            continue

        skeleton = ikey.split("-")[0]
        rec = structures.setdefault(skeleton, {
            "inchikey_skeleton": skeleton,
            "inchikeys": set(),
            "cids": set(),
            "smiles": prop.get("SMILES", ""),
            "molecular_formula": prop.get("MolecularFormula", ""),
            "molecular_weight": prop.get("MolecularWeight", ""),
            "xlogp": prop.get("XLogP", ""),
            "tpsa": prop.get("TPSA", ""),
            "hbd": prop.get("HBondDonorCount", ""),
            "hba": prop.get("HBondAcceptorCount", ""),
            "rotatable_bonds": prop.get("RotatableBondCount", ""),
            "sources": set(),
            "duke_names": set(),
            "plant_parts": set(),
            "lotus_refs": set(),
            "resolved_via": set(),
        })
        rec["inchikeys"].add(ikey)
        if prop.get("CID"):
            rec["cids"].add(str(prop["CID"]))

        if kind == "name":
            rec["sources"].add("DUKE")
            rec["duke_names"].add(key)
            rec["resolved_via"].add(match_mode)
            for src in duke_names[key]:
                if src["plant_part"]:
                    rec["plant_parts"].add(src["plant_part"])
        else:
            rec["sources"].add("LOTUS")
            for src in lotus_keys[key]:
                if src["reference"]:
                    rec["lotus_refs"].add(src["reference"])

        if i % 25 == 0:
            print(f"  {i}/{len(queries)} ... {len(structures)} distinct skeletons")

    OUT_RESOLVED.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "inchikey_skeleton", "inchikeys", "stereoisomer_count", "cids", "smiles",
        "molecular_formula", "molecular_weight", "xlogp", "tpsa", "hbd", "hba",
        "rotatable_bonds", "vina_flexibility_flag", "sources", "duke_names",
        "resolved_via", "needs_manual_check", "plant_parts", "lotus_reference_count",
    ]
    with OUT_RESOLVED.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for skel in sorted(structures):
            r = structures[skel]
            rb = r["rotatable_bonds"]
            flag = ""
            if isinstance(rb, int) and rb > 10:
                flag = "high: Vina accuracy degrades above ~10 rotatable bonds"
            w.writerow({
                "inchikey_skeleton": skel,
                "inchikeys": ";".join(sorted(r["inchikeys"])),
                "stereoisomer_count": len(r["inchikeys"]),
                "cids": ";".join(sorted(r["cids"])),
                "smiles": r["smiles"],
                "molecular_formula": r["molecular_formula"],
                "molecular_weight": r["molecular_weight"],
                "xlogp": r["xlogp"],
                "tpsa": r["tpsa"],
                "hbd": r["hbd"],
                "hba": r["hba"],
                "rotatable_bonds": rb,
                "vina_flexibility_flag": flag,
                "sources": "+".join(sorted(r["sources"])),
                "duke_names": ";".join(sorted(r["duke_names"])),
                "resolved_via": ";".join(sorted(r["resolved_via"])),
                "needs_manual_check": (
                    "yes" if r["resolved_via"] - {"exact", "lowercase"} else ""
                ),
                "plant_parts": ";".join(sorted(r["plant_parts"])),
                "lotus_reference_count": len(r["lotus_refs"]),
            })

    with OUT_UNRESOLVED.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["source", "query", "kind", "http_status", "reason"])
        w.writeheader()
        w.writerows(unresolved)

    both = sum(1 for r in structures.values() if len(r["sources"]) == 2)
    duke_only = sum(1 for r in structures.values() if r["sources"] == {"DUKE"})
    lotus_only = sum(1 for r in structures.values() if r["sources"] == {"LOTUS"})
    flexible = sum(1 for r in structures.values()
                   if isinstance(r["rotatable_bonds"], int) and r["rotatable_bonds"] > 10)
    stereo = sum(1 for r in structures.values() if len(r["inchikeys"]) > 1)

    print()
    print(f"requests made             : {requests_made} (rest served from cache)")
    print(f"distinct structures       : {len(structures)}")
    print(f"  in both sources         : {both}")
    print(f"  Duke only               : {duke_only}")
    print(f"  LOTUS only              : {lotus_only}")
    print(f"  with >1 stereoisomer    : {stereo}")
    print(f"  >10 rotatable bonds     : {flexible}  (flagged, not excluded)")
    needs_check = sum(1 for r in structures.values()
                      if r["resolved_via"] - {"exact", "lowercase"})
    print(f"  matched by normalised name, confirm by hand : {needs_check}")
    print(f"unresolved                : {len(unresolved)}")
    print()
    print(f"written: {OUT_RESOLVED}")
    print(f"written: {OUT_UNRESOLVED}")

    entry = {
        "name": "constituent_set_resolved",
        "kind": "derived_table",
        "written_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source_url": f"{BASE}/{{name|inchikey}}/property/{PROPS}/JSON",
        "source_version": "PubChem PUG REST, queried at the time above",
        "licence": "PubChem data are free to use and redistribute",
        "local_path": str(OUT_RESOLVED),
        "bytes": OUT_RESOLVED.stat().st_size,
        "sha256": sha256(OUT_RESOLVED),
        "rows": len(structures),
        "notes": (
            f"Deduplicated on InChIKey skeleton. {both} structures in both sources, "
            f"{duke_only} Duke only, {lotus_only} LOTUS only, {len(unresolved)} unresolved "
            f"(see unresolved.csv). SMILES field is stereochemistry-bearing; "
            f"ConnectivitySMILES deliberately not used."
        ),
    }
    with PROVENANCE.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(entry, ensure_ascii=False) + "\n")

    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
