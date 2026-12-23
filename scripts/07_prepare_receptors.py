"""Prepare receptors for docking: one chain, cofactors kept, everything else gone.

Input : data/raw/pdb/<PDB>.pdb        (from script 01)
        config/targets.csv
Output: data/interim/receptors/<target>_receptor.pdb
        data/interim/receptors/<target>_ref_ligand.pdb   (for redocking, script 08)
        data/interim/receptor_manifest.csv

Pure text processing of PDB records: no RDKit, so this runs anywhere.
PDBQT conversion at the end is attempted only if Open Babel is present, and
its absence is not an error.

What is removed, and why each one matters:

  other chains      a pooled site is not a site; renin and CYP11B2 have 2 and
                    12 copies respectively
  BRIL fusion       4YAY residues 1002-1106 are E. coli cytochrome b562, not
                    human receptor
  waters            standard for rigid-receptor docking
  glycans (NAG)     crystallographic artefacts far from the orthosteric site
  buffer ions       sulfate, chloride, free amino acids left over from
                    crystallisation
  co-crystal ligand saved separately rather than deleted; script 08 needs it

What is kept: the catalytic cofactor named in config/targets.csv. Zn for ACE
and ACE2, heme for CYP11B2. Dropping the zinc removes the interaction that
holds the inhibitor and every score for that target becomes meaningless.

Usage: python scripts/07_prepare_receptors.py [--force]
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
TARGETS = REPO / "config" / "targets.csv"
RAW = REPO / "data" / "raw" / "pdb"
OUT = REPO / "data" / "interim" / "receptors"
MANIFEST = REPO / "data" / "interim" / "receptor_manifest.csv"
PROVENANCE = REPO / "data" / "provenance.jsonl"

# Hetero residues never kept, whatever else the entry contains.
ALWAYS_DROP = {
    "HOH", "DOD", "WAT",            # water
    "NAG", "BMA", "MAN", "FUC",     # glycans
    "SO4", "PO4", "CL", "NA", "K", "MG", "CA", "ACT", "GOL", "EDO", "PEG",
    "GLY", "ALA",                   # free amino acids as crystallisation additives
}


def parse_ranges(spec: str) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for chunk in (spec or "").split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue
        lo, _, hi = chunk.partition("-")
        out.append((int(lo), int(hi or lo)))
    return out


def in_ranges(resseq: int, ranges: list[tuple[int, int]]) -> bool:
    return any(lo <= resseq <= hi for lo, hi in ranges)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def prepare(target: dict) -> dict:
    pdb_id = target["pdb_id"].strip().upper()
    chain = target["use_chain"].strip()
    lig = target["cocrystal_ligand"].strip()
    cofactor = (target.get("catalytic_cofactor") or "").strip()
    drop_ranges = parse_ranges(target.get("delete_residue_ranges", ""))

    src = RAW / f"{pdb_id}.pdb"
    rec = {
        "target_key": target["target_key"], "pdb_id": pdb_id, "chain": chain,
        "protein_atoms": 0, "cofactor": cofactor, "cofactor_atoms": 0,
        "ligand_atoms": 0, "dropped_fusion_residues": 0, "dropped_hetero": "",
        "altloc_resolved": 0, "receptor_path": "", "ref_ligand_path": "",
        "pdbqt_path": "", "pdbqt_atoms": "", "pdbqt_check": "", "status": "",
    }

    if not src.exists():
        rec["status"] = "coordinates missing; run 01_fetch_receptors.py"
        return rec

    receptor_lines: list[str] = []
    ligand_lines: list[str] = []
    dropped: dict[str, int] = {}
    fusion_atoms = 0
    altloc_resolved = 0

    for line in src.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[21] != chain:
            continue

        altloc = line[16]
        if altloc not in (" ", "A"):
            continue
        if altloc == "A":
            altloc_resolved += 1
            line = line[:16] + " " + line[17:]

        resname = line[17:20].strip()
        try:
            resseq = int(line[22:26])
        except ValueError:
            continue

        if line.startswith("ATOM"):
            if in_ranges(resseq, drop_ranges):
                fusion_atoms += 1
                continue
            receptor_lines.append(line)
            rec["protein_atoms"] += 1
            continue

        # HETATM from here
        if resname == lig:
            ligand_lines.append(line)
            rec["ligand_atoms"] += 1
        elif cofactor and resname == cofactor:
            receptor_lines.append(line)
            rec["cofactor_atoms"] += 1
        else:
            dropped[resname] = dropped.get(resname, 0) + 1

    rec["dropped_fusion_residues"] = fusion_atoms
    rec["altloc_resolved"] = altloc_resolved
    rec["dropped_hetero"] = ";".join(f"{k}:{v}" for k, v in sorted(dropped.items()))

    if not receptor_lines:
        rec["status"] = f"no atoms kept for chain {chain}"
        return rec
    if cofactor and rec["cofactor_atoms"] == 0:
        rec["status"] = f"cofactor {cofactor} not found in chain {chain}"
        return rec
    if not ligand_lines:
        rec["status"] = f"co-crystal ligand {lig} not found in chain {chain}"
        return rec

    OUT.mkdir(parents=True, exist_ok=True)
    rpath = OUT / f"{target['target_key']}_receptor.pdb"
    lpath = OUT / f"{target['target_key']}_ref_ligand.pdb"
    rpath.write_text("\n".join(receptor_lines) + "\nTER\nEND\n", encoding="utf-8")
    lpath.write_text("\n".join(ligand_lines) + "\nTER\nEND\n", encoding="utf-8")
    rec["receptor_path"] = str(rpath.relative_to(REPO))
    rec["ref_ligand_path"] = str(lpath.relative_to(REPO))
    rec["status"] = "ok"
    return rec


def to_pdbqt(rec: dict) -> None:
    """Rigid receptor PDBQT. Optional: absence of Open Babel is not an error.

    No partial-charge model is requested, and that is deliberate.

    `--partialcharge gasteiger` fails on metal centres. Open Babel exits 0,
    prints only an unrelated bond-perception warning, and writes a zero-byte
    file. It did exactly that for ACE, ACE2 and CYP11B2 here, which is to say
    for every receptor carrying a cofactor, while the two without cofactors
    converted fine. An earlier version of this function reported all five as
    successes because it checked only the exit status and that the path
    existed; an empty file satisfies both.

    Omitting the charge model converts all 4661 ACE atoms with the zinc
    retained. This is sound for the default Vina scoring function, which has
    no electrostatic term and does not read receptor partial charges. It is
    NOT sufficient for `--scoring ad4`, which does. If AD4 scoring is ever
    wanted, these receptors must be re-prepared with a tool that can charge a
    metalloprotein; Open Babel's Gasteiger cannot.

    The output is verified rather than assumed: non-empty, parseable, atom
    count matching the source, and the cofactor still present.
    """
    binary = shutil.which("obabel") or shutil.which("obabel.exe")
    if not binary or rec["status"] != "ok":
        return
    src = REPO / rec["receptor_path"]
    dest = src.with_suffix(".pdbqt")
    proc = subprocess.run(
        [binary, str(src), "-O", str(dest), "-xr"],
        capture_output=True, timeout=600,
    )

    if proc.returncode != 0:
        rec["pdbqt_check"] = f"obabel returned {proc.returncode}"
        return
    if not dest.exists() or dest.stat().st_size == 0:
        rec["pdbqt_check"] = "obabel wrote an empty file (exit status was 0)"
        return

    want = rec["protein_atoms"] + rec["cofactor_atoms"]
    atoms = 0
    cofactor_atoms = 0
    cofactor_el = (rec["cofactor"] or "").strip()
    want_el = {"ZN": "Zn", "HEM": "Fe"}.get(cofactor_el, "")
    for line in dest.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("ATOM", "HETATM")):
            atoms += 1
            if want_el and line[77:79].strip().upper() == want_el.upper():
                cofactor_atoms += 1

    problems = []
    if atoms != want:
        problems.append(f"{atoms} atoms in pdbqt vs {want} prepared")
    if want_el and cofactor_atoms == 0:
        problems.append(f"{cofactor_el} ({want_el}) absent from pdbqt")

    if problems:
        rec["pdbqt_check"] = "; ".join(problems)
        return

    rec["pdbqt_check"] = "ok"
    rec["pdbqt_atoms"] = atoms
    rec["pdbqt_path"] = str(dest.relative_to(REPO))


def main(argv: list[str]) -> int:
    with TARGETS.open(newline="", encoding="utf-8") as fh:
        targets = list(csv.DictReader(fh))

    print(f"preparing {len(targets)} receptors")
    print()

    manifest = []
    for t in targets:
        rec = prepare(t)
        to_pdbqt(rec)
        manifest.append(rec)

        mark = "OK " if rec["status"] == "ok" else "!! "
        print(f"{mark}{rec['target_key']:<9} {rec['pdb_id']} chain {rec['chain']}  "
              f"{rec['protein_atoms']} protein atoms")
        if rec["status"] != "ok":
            print(f"     {rec['status']}")
            continue
        if rec["cofactor"]:
            print(f"     kept {rec['cofactor']}: {rec['cofactor_atoms']} atoms")
        if rec["dropped_fusion_residues"]:
            print(f"     deleted fusion//excluded range: {rec['dropped_fusion_residues']} atoms")
        if rec["altloc_resolved"]:
            print(f"     alternate locations resolved to A: {rec['altloc_resolved']} atoms")
        print(f"     reference ligand {rec['ligand_atoms']} atoms -> {rec['ref_ligand_path']}")
        if rec["dropped_hetero"]:
            print(f"     dropped hetero: {rec['dropped_hetero']}")
        if rec["pdbqt_path"]:
            print(f"     pdbqt: {rec['pdbqt_path']}  ({rec['pdbqt_atoms']} atoms verified)")
        elif rec["pdbqt_check"]:
            print(f"     pdbqt: NOT USABLE - {rec['pdbqt_check']}")
        else:
            print("     pdbqt: not written (Open Babel not on PATH)")

    with MANIFEST.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(manifest[0].keys()))
        w.writeheader()
        w.writerows(manifest)

    ok = sum(1 for m in manifest if m["status"] == "ok")
    pdbqt = sum(1 for m in manifest if m["pdbqt_path"])
    print()
    print(f"prepared : {ok}/{len(targets)}")
    print(f"pdbqt    : {pdbqt}/{len(targets)}")
    print(f"manifest : {MANIFEST}")
    print()
    print("Next: redocking validation (script 08). No docking result counts")
    print("until each reference ligand returns to its crystal pose.")

    entry = {
        "name": "receptors_prepared",
        "kind": "derived_structures",
        "written_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "local_path": str(OUT),
        "rows": ok,
        "licence": "Derived from RCSB PDB coordinates, CC0 1.0",
        "parameters": {
            "single_chain_per_target": True,
            "cofactors_retained": {m["target_key"]: m["cofactor"] for m in manifest if m["cofactor"]},
            "altloc_policy": "blank or A, rewritten to blank",
            "receptor_partial_charges": (
                "none; Open Babel Gasteiger fails on metal centres and writes an "
                "empty file. Valid for the default Vina scoring function, which has "
                "no electrostatic term. NOT valid for --scoring ad4."
            ),
            "always_dropped_hetero": sorted(ALWAYS_DROP),
        },
        "notes": (
            f"{ok} of {len(targets)} receptors prepared, {pdbqt} converted to PDBQT. "
            "Co-crystal ligands written separately for redocking validation."
        ),
    }
    with PROVENANCE.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(entry, ensure_ascii=False) + "\n")

    return 0 if ok == len(targets) else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
