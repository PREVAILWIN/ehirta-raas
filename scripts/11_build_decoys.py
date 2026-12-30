#!/usr/bin/env python3
"""Build property-matched decoys for the AT1R reference actives.

Protocol section 5.3: 50 decoys per active, matched on molecular weight,
logP, rotatable bonds, hydrogen bond donors and acceptors and net charge,
while differing in topology.

A decoy is only a decoy if it is a presumed non-binder that the scoring
function has no physicochemical excuse to rank differently. Three filters
enforce that here:

  property match    each decoy falls inside a window around its active, so
                    the two cannot be separated on size or greasiness alone.
  topology          ECFP4 Tanimoto below 0.35 to every active, so a decoy is
                    not a close analogue wearing a different name.
  known binders     anything with a recorded activity against CHEMBL227, the
                    type-1 angiotensin II receptor, is removed. ChEMBL is a
                    bioactivity database, so its molecules are enriched in
                    things that bind something; the ones that bind this
                    target would be actives mislabelled as decoys and would
                    deflate enrichment for the wrong reason.

Licence. ChEMBL is CC BY-SA 3.0. That is share-alike: a decoy table derived
from it carries the same obligation onward. The protocol already names
ChEMBL as the source for reference actives, so this does not introduce a new
dependency, but it does mean the decoy set cannot be released under CC0
alongside the rest of the data. This is recorded in the provenance log and
should be stated in the data availability section. LOTUS was considered
first, being CC0 and already local, but the frozen dump carries InChIKeys
without structures, so it cannot supply a decoy pool without a resolution
step of its own.

Usage, inside WSL with the project venv active:

    python scripts/11_build_decoys.py [--per-active 50] [--dry-run]
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
ACTIVES_CSV = REPO / "data" / "interim" / "reference_actives.csv"
CONSTITUENTS = REPO / "data" / "interim" / "ligand_manifest.csv"
CACHE = REPO / "data" / "raw" / "chembl"
OUT_CSV = REPO / "data" / "interim" / "decoys.csv"
PROVENANCE = REPO / "data" / "provenance.jsonl"

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
AT1R_TARGET = "CHEMBL227"
LICENCE = "CC BY-SA 3.0 (ChEMBL); share-alike propagates to this table"

# DUD-E-style matching windows. Wide enough that a match exists, tight
# enough that a decoy cannot be told from its active by bulk properties.
WINDOWS = {
    "mw": 25.0,
    "logp": 1.0,
    "rotb": 2,
    "hbd": 1,
    "hba": 2,
}
MAX_TANIMOTO = 0.35

FIELDS = [
    "decoy_chembl_id", "for_active", "smiles", "inchikey",
    "molecular_weight", "alogp", "rotatable_bonds", "hbd", "hba",
    "net_charge", "max_tanimoto_to_actives", "note",
]


def load_05():
    """Import script 05 so decoys are desalted and protonated by the same
    rule as the actives and the constituents. ChEMBL serves neutral SMILES,
    so comparing their formal charge against an active prepared at pH 7.4
    would reject every candidate on a difference the pipeline itself
    created."""
    import importlib.util
    path = REPO / "scripts" / "05_prepare_ligands.py"
    spec = importlib.util.spec_from_file_location("prep05", path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot import {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def prepare_2d(smiles: str, prep):
    """Desalt and protonate in 2D. No embedding: this runs on thousands of
    candidates and only the charge and descriptors are needed."""
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if len(frags) > 1:
        mol = max(frags, key=lambda f: f.GetNumHeavyAtoms())
    mol, _ = prep.protonate(mol)
    return mol


def get(url: str, cache_name: str, retries: int = 3) -> dict | None:
    """curl with an on-disk cache. This connection drops often enough that
    an uncached multi-page pull is not worth attempting twice."""
    CACHE.mkdir(parents=True, exist_ok=True)
    cached = CACHE / f"{cache_name}.json"
    if cached.exists():
        try:
            return json.loads(cached.read_text(encoding="utf-8"))["body"]
        except (json.JSONDecodeError, KeyError):
            pass

    for attempt in range(retries):
        proc = subprocess.run(["curl", "-s", "--max-time", "90", url],
                              capture_output=True)
        if proc.returncode == 0:
            text = proc.stdout.decode(errors="replace")
            try:
                body = json.loads(text)
            except json.JSONDecodeError:
                print(f"    not JSON (attempt {attempt + 1})")
                time.sleep(2 * (attempt + 1))
                continue
            cached.write_text(json.dumps({
                "url": url,
                "fetched_at": datetime.now(timezone.utc).isoformat(),
                "body": body,
            }, ensure_ascii=False), encoding="utf-8")
            return body
        print(f"    curl exited {proc.returncode} (attempt {attempt + 1})")
        time.sleep(2 * (attempt + 1))
    return None


def at1r_binders() -> set[str]:
    """Every molecule with a recorded activity against the AT1R."""
    found: set[str] = set()
    offset, limit = 0, 1000
    while True:
        url = (f"{CHEMBL}/activity.json?target_chembl_id={AT1R_TARGET}"
               f"&limit={limit}&offset={offset}")
        data = get(url, f"at1r_activity_{offset}")
        if data is None:
            print("  could not complete the binder list; refusing to build "
                  "decoys from a partial exclusion set")
            raise SystemExit(3)
        for act in data.get("activities", []):
            mol = act.get("molecule_chembl_id")
            if mol:
                found.add(mol)
        total = data["page_meta"]["total_count"]
        offset += limit
        print(f"  AT1R activities {min(offset, total)}/{total}, "
              f"{len(found)} distinct molecules")
        if offset >= total:
            break
    return found


def active_properties() -> list[dict]:
    """Read the actives, keeping the form script 05's rule produced, since
    that is the form the constituents were prepared in."""
    seen: dict[str, dict] = {}
    with ACTIVES_CSV.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["status"] != "ok" or row["form"] != "rule":
                continue
            seen[row["name"]] = row
    return list(seen.values())


def query_candidates(prop: dict, want: int, exclude: set[str],
                     actives_fps, constituent_keys: set[str],
                     prep) -> list[dict]:
    from rdkit import Chem
    from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
    from rdkit import DataStructs

    mw = float(prop["molecular_weight"])
    charge = int(prop["net_charge"])
    rotb = int(prop["rotatable_bonds"])

    kept: list[dict] = []
    offset, limit = 0, 1000
    scanned = 0
    while len(kept) < want and offset < 20000:
        url = (f"{CHEMBL}/molecule.json"
               f"?molecule_properties__full_mwt__gte={mw - WINDOWS['mw']:.1f}"
               f"&molecule_properties__full_mwt__lte={mw + WINDOWS['mw']:.1f}"
               f"&molecule_properties__rtb__gte={max(rotb - WINDOWS['rotb'], 0)}"
               f"&molecule_properties__rtb__lte={rotb + WINDOWS['rotb']}"
               f"&limit={limit}&offset={offset}")
        data = get(url, f"cand_{prop['name']}_{offset}")
        if data is None:
            break
        mols = data.get("molecules", [])
        if not mols:
            break
        for m in mols:
            scanned += 1
            cid = m.get("molecule_chembl_id")
            if not cid or cid in exclude:
                continue
            struct = m.get("molecule_structures") or {}
            smiles = struct.get("canonical_smiles")
            ikey = struct.get("standard_inchi_key") or ""
            if not smiles:
                continue
            if ikey.split("-")[0] in constituent_keys:
                continue
            mol = prepare_2d(smiles, prep)
            if mol is None:
                continue

            fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
            sims = [DataStructs.TanimotoSimilarity(fp, afp)
                    for afp in actives_fps]
            if max(sims) >= MAX_TANIMOTO:
                continue

            logp = Descriptors.MolLogP(mol)
            hbd = rdMolDescriptors.CalcNumHBD(mol)
            hba = rdMolDescriptors.CalcNumHBA(mol)
            fcharge = Chem.GetFormalCharge(mol)
            if fcharge != charge:
                continue
            ref_logp = prop.get("_logp")
            if ref_logp is not None and abs(logp - ref_logp) > WINDOWS["logp"]:
                continue
            ref_hbd, ref_hba = prop.get("_hbd"), prop.get("_hba")
            if ref_hbd is not None and abs(hbd - ref_hbd) > WINDOWS["hbd"]:
                continue
            if ref_hba is not None and abs(hba - ref_hba) > WINDOWS["hba"]:
                continue

            kept.append({
                "decoy_chembl_id": cid,
                "for_active": prop["name"],
                "smiles": smiles,
                "inchikey": ikey,
                "molecular_weight": f"{Descriptors.MolWt(mol):.2f}",
                "alogp": f"{logp:.2f}",
                "rotatable_bonds": Descriptors.NumRotatableBonds(mol),
                "hbd": hbd, "hba": hba, "net_charge": fcharge,
                "max_tanimoto_to_actives": f"{max(sims):.3f}",
                "note": "",
            })
            if len(kept) >= want:
                break
        offset += limit
        print(f"    {prop['name']}: scanned {scanned}, kept {len(kept)}")
    return kept


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-active", type=int, default=50)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args(argv)

    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
        RDLogger.DisableLog("rdApp.*")
    except ImportError as exc:
        print(f"import failed: {exc}", file=sys.stderr)
        print("activate the WSL project venv: "
              "source ~/.venvs/ehirta/bin/activate", file=sys.stderr)
        return 2

    actives = active_properties()
    if not actives:
        print("no reference actives found; run script 10 first",
              file=sys.stderr)
        return 2

    print(f"actives     : {', '.join(a['name'] for a in actives)}")
    print(f"per active  : {args.per_active} decoys")
    print(f"windows     : MW +-{WINDOWS['mw']}, logP +-{WINDOWS['logp']}, "
          f"rotB +-{WINDOWS['rotb']}, HBD +-{WINDOWS['hbd']}, "
          f"HBA +-{WINDOWS['hba']}, charge exact")
    print(f"topology    : ECFP4 Tanimoto < {MAX_TANIMOTO} to every active")
    print(f"licence     : {LICENCE}")
    if args.dry_run:
        print("\ndry run, nothing fetched")
        return 0

    # Reference descriptors come from the prepared structure, not from
    # ChEMBL's precomputed fields, so that decoy and active are measured the
    # same way.
    actives_fps = []
    for a in actives:
        sdf = REPO / "data" / "interim" / "reference_actives" / f"{a['name']}.sdf"
        mol = Chem.MolFromMolFile(str(sdf))
        if mol is None:
            print(f"cannot read {sdf}", file=sys.stderr)
            return 2
        a["_logp"] = Descriptors.MolLogP(mol)
        a["_hbd"] = rdMolDescriptors.CalcNumHBD(mol)
        a["_hba"] = rdMolDescriptors.CalcNumHBA(mol)
        actives_fps.append(
            AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048))
        print(f"  {a['name']}: MW {a['molecular_weight']}, "
              f"logP {a['_logp']:.2f}, rotB {a['rotatable_bonds']}, "
              f"HBD {a['_hbd']}, HBA {a['_hba']}, charge {a['net_charge']}")

    constituent_keys = set()
    if CONSTITUENTS.exists():
        with CONSTITUENTS.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                constituent_keys.add(row["inchikey_skeleton"])
    print(f"\nexcluding {len(constituent_keys)} constituent skeletons")

    print("\nfetching AT1R binders to exclude")
    binders = at1r_binders()
    print(f"  {len(binders)} molecules have recorded AT1R activity")

    prep = load_05()
    rows: list[dict] = []
    # Three actives with overlapping property windows will otherwise select
    # the same molecule more than once, and a decoy counted twice inflates
    # the set it is measured against. Each selection is excluded from the
    # next active's pool, so the pooled set is as large as it claims.
    taken: set[str] = set()
    print("\nselecting decoys")
    for a in actives:
        got = query_candidates(a, args.per_active, binders | taken,
                               actives_fps, constituent_keys, prep)
        taken.update(r["decoy_chembl_id"] for r in got)
        if len(got) < args.per_active:
            print(f"  {a['name']}: only {len(got)} of {args.per_active} "
                  f"found; reporting the shortfall rather than widening "
                  f"the windows")
        rows.extend(got)

    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in FIELDS})

    with PROVENANCE.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps({
            "step": "11_build_decoys",
            "source": "ChEMBL REST API",
            "base_url": CHEMBL,
            "excluded_target": AT1R_TARGET,
            "excluded_binders": len(binders),
            "licence": LICENCE,
            "windows": WINDOWS,
            "max_tanimoto": MAX_TANIMOTO,
            "decoys": len(rows),
            "recorded_at": datetime.now(timezone.utc).isoformat(),
        }, ensure_ascii=False) + "\n")

    print(f"\nwrote {OUT_CSV.relative_to(REPO)}  ({len(rows)} decoys)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
