"""Build 3D, protonated, energy-minimised ligands from the resolved set.

Input : data/interim/constituent_set_resolved.csv
Output: data/interim/ligands/<skeleton>.sdf, one per structure
        data/interim/ligands_3d.sdf, all of them concatenated
        data/interim/ligand_manifest.csv, per-ligand status and properties

Stops at SDF. Conversion to PDBQT needs Open Babel and is script 06, kept
separate so that a missing Open Babel cannot invalidate this step.

Reproducibility: the embedding random seed is fixed and recorded. Re-running
this script on the same input produces byte-identical coordinates. The RDKit
version is written to the provenance log, because conformer generation is
version-sensitive and a later RDKit will not reproduce these coordinates
exactly.

Usage:
    python scripts/05_prepare_ligands.py [--seed 0xF00D] [--conformers 1]
                                         [--limit N] [--no-protonate]
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import sys
from pathlib import Path

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
except ImportError:  # pragma: no cover
    print("RDKit is not importable. Activate the project virtual environment:", file=sys.stderr)
    print(r"  research\.venv\Scripts\python.exe scripts\05_prepare_ligands.py", file=sys.stderr)
    raise SystemExit(2)

REPO = Path(__file__).resolve().parent.parent
RESOLVED = REPO / "data" / "interim" / "constituent_set_resolved.csv"
LIG_DIR = REPO / "data" / "interim" / "ligands"
COMBINED = REPO / "data" / "interim" / "ligands_3d.sdf"
MANIFEST = REPO / "data" / "interim" / "ligand_manifest.csv"
PROVENANCE = REPO / "data" / "provenance.jsonl"

DEFAULT_SEED = 0xF00D

# Rule-based protonation at pH 7.4.
#
# This is not pKa prediction. It applies two deterministic rules that are
# right for the overwhelming majority of plant secondary metabolites, and it
# records every change it makes so the assumption stays visible.
#
# Phenols are deliberately left neutral: phenol pKa sits near 10, and the
# flavonoids and phenolic acids that dominate this set are neutral on their
# hydroxyls at 7.4. Carboxylates and aliphatic amines are not.
ACID_SMARTS = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
AMINE_SMARTS = Chem.MolFromSmarts(
    "[NX3;H2,H1,H0;!$(N[CX3]=[O,N,S]);!$(N-[a]);!$(N[SX4](=O)=O);!$([N+])]"
)


def protonate(mol: Chem.Mol) -> tuple[Chem.Mol, list[str]]:
    """Deprotonate carboxylic acids, protonate basic aliphatic amines."""
    rw = Chem.RWMol(mol)
    changes: list[str] = []

    for match in mol.GetSubstructMatches(ACID_SMARTS):
        oh_idx = match[2]
        atom = rw.GetAtomWithIdx(oh_idx)
        if atom.GetFormalCharge() == 0:
            atom.SetFormalCharge(-1)
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(0)
            changes.append(f"COOH->COO- @{oh_idx}")

    for match in mol.GetSubstructMatches(AMINE_SMARTS):
        n_idx = match[0]
        atom = rw.GetAtomWithIdx(n_idx)
        if atom.GetFormalCharge() == 0:
            atom.SetFormalCharge(1)
            atom.SetNumExplicitHs(atom.GetTotalNumHs() + 1)
            atom.SetNoImplicit(True)
            changes.append(f"N->NH+ @{n_idx}")

    out = rw.GetMol()
    try:
        Chem.SanitizeMol(out)
    except Exception as exc:
        return mol, [f"protonation reverted: {type(exc).__name__}"]
    return out, changes


def build(smiles: str, seed: int, n_conf: int, do_protonate: bool) -> tuple[Chem.Mol | None, dict]:
    info: dict = {
        "status": "", "forcefield": "", "converged": "", "energy": "",
        "protonation_changes": "", "net_charge": "", "desalted": "", "note": "",
    }

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        info["status"] = "smiles_parse_failed"
        return None, info

    # Desalt before anything else. A counter-ion is a crystallisation artefact,
    # not part of the phytochemical, and two disconnected fragments cannot be
    # embedded meaningfully: their relative placement is arbitrary, and the
    # resulting PDBQT would carry two ROOT records, which Vina cannot dock.
    # Keep the largest fragment by heavy-atom count and record what was removed.
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if len(frags) > 1:
        kept = max(frags, key=lambda f: f.GetNumHeavyAtoms())
        removed = [Chem.MolToSmiles(f) for f in frags if f is not kept]
        info["desalted"] = "; ".join(removed)
        mol = kept

    if do_protonate:
        mol, changes = protonate(mol)
        info["protonation_changes"] = "; ".join(changes)

    info["net_charge"] = Chem.GetFormalCharge(mol)
    mol = Chem.AddHs(mol)

    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.useSmallRingTorsions = True

    cids = AllChem.EmbedMultipleConfs(mol, numConfs=n_conf, params=params)
    if not cids:
        # Macrocycles and heavily substituted polyphenols fail ETKDG with
        # default settings often enough to be worth one retry.
        params.useRandomCoords = True
        cids = AllChem.EmbedMultipleConfs(mol, numConfs=n_conf, params=params)
        if cids:
            info["note"] = "embedded only with random starting coordinates"
    if not cids:
        info["status"] = "embedding_failed"
        return None, info

    ff_used = "MMFF94"
    results = []
    if AllChem.MMFFHasAllMoleculeParams(mol):
        results = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=2000)
    else:
        ff_used = "UFF"
        info["note"] = (info["note"] + "; " if info["note"] else "") + \
            "no MMFF94 parameters, UFF used"
        results = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=2000)

    if not results:
        info["status"] = "minimisation_failed"
        return None, info

    best_i = min(range(len(results)), key=lambda i: results[i][1])
    not_converged, energy = results[best_i]

    keep = cids[best_i]
    for cid in list(cids):
        if cid != keep:
            mol.RemoveConformer(cid)
    mol.GetConformer(keep).SetId(0)

    info["forcefield"] = ff_used
    info["converged"] = "no" if not_converged else "yes"
    info["energy"] = f"{energy:.3f}"
    info["status"] = "ok"
    return mol, info


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main(argv: list[str]) -> int:
    seed = DEFAULT_SEED
    n_conf = 1
    limit = None
    do_protonate = "--no-protonate" not in argv
    if "--seed" in argv:
        seed = int(argv[argv.index("--seed") + 1], 0)
    if "--conformers" in argv:
        n_conf = int(argv[argv.index("--conformers") + 1])
    if "--limit" in argv:
        limit = int(argv[argv.index("--limit") + 1])

    if not RESOLVED.exists():
        print(f"missing {RESOLVED}; run 04_resolve_structures.py first", file=sys.stderr)
        return 1

    RDLogger.DisableLog("rdApp.*")

    with RESOLVED.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if limit:
        rows = rows[:limit]

    LIG_DIR.mkdir(parents=True, exist_ok=True)
    print(f"preparing {len(rows)} ligands  seed={seed:#x}  conformers={n_conf}  "
          f"protonation={'on' if do_protonate else 'off'}")
    print()

    manifest: list[dict] = []
    writer = Chem.SDWriter(str(COMBINED))
    ok = 0

    for i, row in enumerate(rows, 1):
        skel = row["inchikey_skeleton"]
        smiles = row["smiles"]
        mol, info = build(smiles, seed, n_conf, do_protonate)

        rec = {
            "inchikey_skeleton": skel,
            "cids": row.get("cids", ""),
            "duke_names": row.get("duke_names", ""),
            "sources": row.get("sources", ""),
            "status": info["status"],
            "forcefield": info["forcefield"],
            "converged": info["converged"],
            "energy_kcal_mol": info["energy"],
            "net_charge": info["net_charge"],
            "protonation_changes": info["protonation_changes"],
            "desalted": info["desalted"],
            "rotatable_bonds": "",
            "heavy_atoms": "",
            "mw": row.get("molecular_weight", ""),
            "vina_flexibility_flag": row.get("vina_flexibility_flag", ""),
            "needs_manual_check": row.get("needs_manual_check", ""),
            "sdf_path": "",
            "note": info["note"],
        }

        if mol is not None:
            mol.SetProp("_Name", skel)
            mol.SetProp("inchikey_skeleton", skel)
            mol.SetProp("cids", row.get("cids", ""))
            mol.SetProp("duke_names", row.get("duke_names", ""))
            mol.SetProp("sources", row.get("sources", ""))
            mol.SetProp("net_charge", str(info["net_charge"]))
            mol.SetProp("forcefield", info["forcefield"])
            mol.SetProp("protonation_changes", info["protonation_changes"])

            rec["rotatable_bonds"] = rdMolDescriptors.CalcNumRotatableBonds(mol)
            rec["heavy_atoms"] = mol.GetNumHeavyAtoms()

            dest = LIG_DIR / f"{skel}.sdf"
            w = Chem.SDWriter(str(dest))
            w.write(mol)
            w.close()
            rec["sdf_path"] = str(dest.relative_to(REPO))

            writer.write(mol)
            ok += 1
        else:
            print(f"  FAILED {skel}  {info['status']}  {row.get('duke_names','')[:30]}")

        manifest.append(rec)
        if i % 25 == 0:
            print(f"  {i}/{len(rows)} ... {ok} built")

    writer.close()

    with MANIFEST.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(manifest[0].keys()))
        w.writeheader()
        w.writerows(manifest)

    failed = [m for m in manifest if m["status"] != "ok"]
    charged = [m for m in manifest if m["status"] == "ok" and m["net_charge"] not in (0, "0")]
    unconverged = [m for m in manifest if m["converged"] == "no"]
    uff = [m for m in manifest if m["forcefield"] == "UFF"]
    desalted = [m for m in manifest if m.get("desalted")]

    print()
    print(f"built                 : {ok}/{len(rows)}")
    print(f"failed                : {len(failed)}")
    print(f"non-zero net charge   : {len(charged)}")
    print(f"desalted              : {len(desalted)}")
    print(f"minimisation not converged in 2000 steps : {len(unconverged)}")
    print(f"fell back to UFF      : {len(uff)}")
    for m in desalted:
        print(f"  {m['inchikey_skeleton']}: removed {m['desalted']}")
    print()
    print(f"written: {COMBINED}")
    print(f"written: {MANIFEST}")
    print(f"written: {LIG_DIR / '<skeleton>.sdf'}")
    print()
    print("Next: PDBQT conversion with Meeko (script 06).")

    entry = {
        "name": "ligands_3d",
        "kind": "derived_structures",
        "written_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "local_path": str(COMBINED),
        "bytes": COMBINED.stat().st_size,
        "sha256": sha256(COMBINED),
        "rows": ok,
        "licence": "Derived from PubChem structures; free to use and redistribute",
        "software": {
            "rdkit": Chem.rdBase.rdkitVersion,
            "python": "%d.%d.%d" % sys.version_info[:3],
        },
        "parameters": {
            "embedding": "ETKDGv3",
            "random_seed": seed,
            "conformers_embedded": n_conf,
            "minimisation": "MMFF94 where parameterised, UFF otherwise, maxIters=2000",
            "protonation": "rule-based at pH 7.4: COOH deprotonated, basic aliphatic amines protonated"
                           if do_protonate else "none",
        },
        "notes": (
            f"{ok} of {len(rows)} structures built. {len(failed)} failed, "
            f"{len(unconverged)} did not converge, {len(uff)} used UFF. "
            "Conformer generation is RDKit-version-sensitive; the version above "
            "is required to reproduce these coordinates exactly."
        ),
    }
    with PROVENANCE.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(entry, ensure_ascii=False) + "\n")

    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
