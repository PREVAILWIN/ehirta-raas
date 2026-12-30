#!/usr/bin/env python3
"""Dock known AT1R antagonists against the same receptor and box as the
constituent screen, so the constituent ranking can be read against drugs
that are known to bind.

Protocol section 5.2 names losartan, olmesartan and candesartan for AT1R and
says why losartan in particular matters: it was the positive control in the
animal experiment behind this study. If the pipeline cannot rank losartan
sensibly against AT1R, the in silico work has no claim to explain the in vivo
result.

Two stages are run, and the distinction is the whole point.

  screen    exhaustiveness 8, one seed. Identical to the settings the 95
            constituents were run at, and therefore the only numbers that
            may be compared with the constituent ranking.
  protocol  exhaustiveness 32, three seeds. The reportable number for each
            active, with its seed spread.

Comparing a protocol-settings active against a screen-settings constituent
would be a settings artefact dressed up as a result, so the two stages are
written to separate rows and the stage is recorded on every row.

Preparation is not reimplemented here. build() is imported from script 05 so
that an active and a constituent go through the same desalting, protonation,
embedding and minimisation. A second code path would be a second set of
assumptions, and any difference in score could then be the preparation
rather than the molecule.

Usage, inside WSL with the project venv active:

    python scripts/10_reference_actives.py [--stage screen|protocol|both]
                                           [--target at1r] [--dry-run]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SCRIPTS = REPO / "scripts"
TARGETS = REPO / "config" / "targets.csv"
RECEPTORS = REPO / "data" / "interim" / "receptors"
OUT_DIR = REPO / "data" / "interim" / "reference_actives"
OUT_CSV = REPO / "data" / "interim" / "reference_actives.csv"
POSES = REPO / "data" / "interim" / "docking" / "actives"
CACHE = REPO / "data" / "raw" / "pubchem"
PROVENANCE = REPO / "data" / "provenance.jsonl"

# Matched to script 05 and script 09 exactly. Changing either here without
# changing it there would silently make the actives incomparable.
LIGAND_SEED = 0xF00D
N_CONF = 1
BASE_SEED = 61453
NUM_MODES = 9
SCREEN = {"stage": "screen", "exhaustiveness": 8, "seeds": 1}
PROTOCOL = {"stage": "protocol", "exhaustiveness": 32, "seeds": 3}

PUBCHEM = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}"
           "/property/SMILES,MolecularFormula,MolecularWeight,InChIKey/JSON")

# Protocol section 5.2. The free acids, not the prodrug esters: olmesartan
# medoxomil and candesartan cilexetil are hydrolysed before they reach the
# receptor, so docking the ester would be docking a molecule that never binds.
ACTIVES = {
    "at1r": [
        {"name": "losartan", "role": "positive control in the animal experiment"},
        {"name": "olmesartan", "role": "AT1R antagonist, free acid"},
        {"name": "candesartan", "role": "AT1R antagonist, free acid"},
    ],
}

FIELDS = [
    "target_key", "name", "form", "role", "cid", "inchikey",
    "molecular_formula", "molecular_weight", "net_charge", "rotatable_bonds",
    "heavy_atoms", "torsdof", "stage", "exhaustiveness", "seeds",
    "seed_scores", "affinity_mean", "affinity_sd", "affinity_best",
    "affinity_spread", "converged", "status", "note",
]


# Script 05's protonation rule covers carboxylic acids and aliphatic amines.
# It does not cover tetrazoles, whose pKa sits near 5, so every sartan here
# comes out of it one unit less negative than it should be at pH 7.4. The
# rule is applied to the constituents too and is documented as an
# approximation, so it is not silently changed here; instead the correctly
# ionised form is docked alongside and both numbers are reported.
def deprotonate_tetrazole(smiles: str):
    """Return (smiles, n_changed). Leaves the molecule alone if it has none.

    The ring is identified by composition rather than by a ring SMARTS. A
    pattern such as [nH]1nnnc1 fixes one traversal order around the ring,
    and RDKit canonicalises 5-substituted tetrazole as c1nn[nH]n1, so that
    pattern silently matches nothing. Counting atoms in the ring cannot go
    wrong the same way.
    """
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles, 0

    targets = []
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) != 5:
            continue
        atoms = [mol.GetAtomWithIdx(i) for i in ring]
        if sum(a.GetSymbol() == "N" for a in atoms) != 4:
            continue
        if sum(a.GetSymbol() == "C" for a in atoms) != 1:
            continue
        for a in atoms:
            if (a.GetSymbol() == "N" and a.GetTotalNumHs() == 1
                    and a.GetFormalCharge() == 0):
                targets.append(a.GetIdx())
                break
    if not targets:
        return smiles, 0

    rw = Chem.RWMol(mol)
    for idx in targets:
        atom = rw.GetAtomWithIdx(idx)
        atom.SetFormalCharge(-1)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(True)
    out = rw.GetMol()
    try:
        Chem.SanitizeMol(out)
    except Exception:
        return smiles, 0
    return Chem.MolToSmiles(out), len(targets)


def load_05():
    """Import script 05 so build() and protonate() are shared, not copied."""
    path = SCRIPTS / "05_prepare_ligands.py"
    spec = importlib.util.spec_from_file_location("prep05", path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot import {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def fetch(name: str) -> dict:
    """PubChem by name, cached on disk.

    curl rather than urllib, because this machine's Python has repeatedly
    failed certificate verification against PubChem while curl succeeds.

    The response is cached under data/raw/pubchem, as the rest of the
    pipeline caches its pulls. This machine's connection drops often enough
    that an uncached fetch turned a working run into two failed compounds,
    and a cached molecular identity does not go stale in any way that
    matters.
    """
    url = PUBCHEM.format(name=name)
    cache = CACHE / f"name_{name}.json"
    payload = None

    if cache.exists():
        try:
            payload = json.loads(cache.read_text(encoding="utf-8"))["body"]
        except (json.JSONDecodeError, KeyError):
            payload = None

    if payload is None:
        proc = subprocess.run(["curl", "-s", "--max-time", "60", url],
                              capture_output=True)
        if proc.returncode != 0:
            hint = {6: "could not resolve pubchem.ncbi.nlm.nih.gov",
                    7: "could not connect",
                    28: "timed out"}.get(proc.returncode, "")
            return {"error": f"curl exited {proc.returncode}"
                             + (f" ({hint})" if hint else "")}
        payload = proc.stdout.decode(errors="replace")
        CACHE.mkdir(parents=True, exist_ok=True)
        cache.write_text(json.dumps({
            "query": name, "kind": "name", "url": url,
            "fetched_at": datetime.now(timezone.utc).isoformat(),
            "body": payload,
        }, ensure_ascii=False), encoding="utf-8")

    try:
        data = json.loads(payload)
    except json.JSONDecodeError:
        return {"error": "PubChem did not return JSON"}
    props = data.get("PropertyTable", {}).get("Properties", [])
    if not props:
        return {"error": "PubChem returned no properties"}
    p = props[0]
    # Request SMILES, never CanonicalSMILES: PubChem now serves the latter as
    # ConnectivitySMILES, which has the stereochemistry stripped out.
    smiles = p.get("SMILES") or p.get("IsomericSMILES") or ""
    if not smiles:
        return {"error": "PubChem returned no SMILES"}
    return {
        "cid": str(p.get("CID", "")),
        "smiles": smiles,
        "formula": p.get("MolecularFormula", ""),
        "mw": p.get("MolecularWeight", ""),
        "inchikey": p.get("InChIKey", ""),
        "url": url,
    }


def to_pdbqt(sdf: Path, out: Path) -> tuple[bool, str]:
    """Meeko, invoked exactly as script 06 invokes it.

    mk_prepare_ligand.py goes SDF -> PDBQT. mk_export.py goes the other way,
    PDBQT -> SDF, and handed an SDF it reports "read 0 atoms" rather than
    refusing the input outright, which is a confusing way to fail.
    """
    mk = (shutil.which("mk_prepare_ligand.py")
          or shutil.which("mk_prepare_ligand"))
    if not mk:
        return False, "mk_prepare_ligand.py not on PATH; activate the venv"
    proc = subprocess.run([mk, "-i", str(sdf), "-o", str(out)],
                          capture_output=True, timeout=600)
    combined = (proc.stdout + proc.stderr).decode(errors="replace")
    if not out.exists() or "No PDBQT files were written" in combined:
        detail = [ln.strip() for ln in combined.splitlines()
                  if ln.strip() and "error" in ln.lower()]
        return False, ("; ".join(detail)
                       or f"meeko returned {proc.returncode}")[:200]
    if out.stat().st_size == 0:
        return False, "meeko wrote an empty PDBQT"
    return True, ""


def pdbqt_torsdof(path: Path) -> str:
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("TORSDOF"):
            return line.split()[1]
    return ""


def load_target(key: str) -> dict:
    with TARGETS.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["target_key"] == key:
                return row
    raise SystemExit(f"target {key} is not in {TARGETS}")


def run_vina(target: dict, ligand: Path, out: Path, seed: int,
             exhaustiveness: int) -> tuple[list[float], str]:
    vina = shutil.which("vina")
    if not vina:
        return [], "vina is not on PATH"
    cmd = [
        vina,
        "--receptor", str(RECEPTORS / f"{target['target_key']}_receptor.pdbqt"),
        "--ligand", str(ligand),
        "--center_x", target["center_x"], "--center_y", target["center_y"],
        "--center_z", target["center_z"],
        "--size_x", target["size_x"], "--size_y", target["size_y"],
        "--size_z", target["size_z"],
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", str(NUM_MODES),
        "--seed", str(seed),
        "--out", str(out),
    ]
    try:
        proc = subprocess.run(cmd, capture_output=True, timeout=7200)
    except subprocess.TimeoutExpired:
        return [], "vina exceeded the two hour timeout"
    if proc.returncode == -9:
        return [], "killed, out of memory"
    if proc.returncode != 0 or not out.exists():
        err = proc.stderr.decode(errors="replace").strip().splitlines()
        return [], (err[-1] if err else f"vina returned {proc.returncode}")[:160]
    scores = []
    for line in out.read_text(errors="replace").splitlines():
        if line.startswith("REMARK VINA RESULT"):
            try:
                scores.append(float(line.split()[3]))
            except (ValueError, IndexError):
                pass
    if not scores:
        return [], "vina wrote an output file with no VINA RESULT records"
    return scores, ""


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def log_provenance(entry: dict) -> None:
    entry["recorded_at"] = datetime.now(timezone.utc).isoformat()
    with PROVENANCE.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(entry, ensure_ascii=False) + "\n")


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default="at1r")
    ap.add_argument("--stage", default="both",
                    choices=["screen", "protocol", "both"])
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args(argv)

    actives = ACTIVES.get(args.target)
    if not actives:
        print(f"no reference actives are defined for {args.target}",
              file=sys.stderr)
        return 2

    target = load_target(args.target)
    receptor = RECEPTORS / f"{args.target}_receptor.pdbqt"
    if not receptor.exists():
        print(f"receptor missing: {receptor}", file=sys.stderr)
        print("run scripts/07_prepare_receptors.py first", file=sys.stderr)
        return 2

    stages = {"screen": [SCREEN], "protocol": [PROTOCOL],
              "both": [SCREEN, PROTOCOL]}[args.stage]

    print(f"target      : {args.target} ({target['pdb_id']}, chain "
          f"{target['use_chain']})")
    print(f"box         : centre {target['center_x']}, {target['center_y']}, "
          f"{target['center_z']}")
    print(f"actives     : {', '.join(a['name'] for a in actives)}")
    print(f"stages      : {', '.join(s['stage'] for s in stages)}")
    total = sum(len(actives) * s["seeds"] for s in stages)
    print(f"calculations: {total}")
    if args.dry_run:
        print("\ndry run, nothing executed")
        return 0

    prep = load_05()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    POSES.mkdir(parents=True, exist_ok=True)

    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import Descriptors
        RDLogger.DisableLog("rdApp.*")
    except ImportError as exc:
        # Report what actually failed. An earlier version printed a generic
        # "activate the venv" message for every ImportError, which sent me
        # looking at the environment when the real fault was this import.
        print(f"import failed: {exc}", file=sys.stderr)
        print("if this names rdkit itself, activate the WSL project venv:",
              file=sys.stderr)
        print("  source ~/.venvs/ehirta/bin/activate", file=sys.stderr)
        return 2

    rows: list[dict] = []
    for active in actives:
        name = active["name"]
        print(f"\n{name}")
        meta = fetch(name)
        if "error" in meta:
            print(f"  PubChem: {meta['error']}")
            rows.append({"target_key": args.target, "name": name,
                         "role": active["role"], "status": "fetch_failed",
                         "note": meta["error"]})
            continue
        print(f"  CID {meta['cid']}  {meta['formula']}  MW {meta['mw']}")

        # Dock both ionisation states when the molecule has a tetrazole: the
        # one script 05's rule produces, which is what the constituents got,
        # and the one that is correct at pH 7.4. Reporting only the second
        # would make the actives incomparable with the constituent ranking;
        # reporting only the first would dock a species that does not exist
        # in solution. Both are reported and the difference is the finding.
        tz_smiles, n_tz = deprotonate_tetrazole(meta["smiles"])
        variants = [("rule", meta["smiles"])]
        if n_tz:
            variants.append(("tetrazolate", tz_smiles))
            print(f"  tetrazole found: {n_tz} ring(s), docking both forms")

        for form, smiles in variants:
            dock_variant(form, smiles, active, meta, args, target, prep,
                         stages, rows)
    return finish(rows, OUT_CSV)


def dock_variant(form, smiles, active, meta, args, target, prep, stages,
                 rows) -> None:
    """Prepare and dock one ionisation state of one active."""
    from rdkit import Chem
    from rdkit.Chem import Descriptors

    name = active["name"]
    tag = name if form == "rule" else f"{name}_{form}"
    base = {"target_key": args.target, "name": name, "form": form,
            "role": active["role"], "cid": meta["cid"],
            "inchikey": meta["inchikey"],
            "molecular_formula": meta["formula"],
            "molecular_weight": meta["mw"]}

    mol, info = prep.build(smiles, LIGAND_SEED, N_CONF, True)
    if mol is None:
        print(f"  [{form}] preparation failed: {info['status']}")
        rows.append({**base, "status": info["status"],
                     "note": info.get("note", "")})
        return

    charge = info["net_charge"]
    changes = info["protonation_changes"] or "none"
    print(f"  [{form}] prepared: {info['forcefield']}, net charge {charge}, "
          f"protonation {changes}")

    sdf = OUT_DIR / f"{tag}.sdf"
    writer = Chem.SDWriter(str(sdf))
    writer.write(mol)
    writer.close()

    pdbqt = OUT_DIR / f"{tag}.pdbqt"
    ok, err = to_pdbqt(sdf, pdbqt)
    if not ok:
        print(f"  [{form}] PDBQT failed: {err}")
        rows.append({**base, "status": "pdbqt_failed", "note": err})
        return

    tors = pdbqt_torsdof(pdbqt)
    heavy = mol.GetNumHeavyAtoms()
    rotb = Descriptors.NumRotatableBonds(Chem.RemoveHs(mol))
    print(f"  [{form}] pdbqt: {heavy} heavy atoms, {tors} torsions")

    log_provenance({
        "step": "10_reference_actives",
        "source": "PubChem PUG REST",
        "url": meta["url"],
        "compound": name,
        "ionisation": form,
        "cid": meta["cid"],
        "inchikey": meta["inchikey"],
        "licence": "PubChem data are free to use",
        "sdf_sha256": sha256(sdf),
        "pdbqt_sha256": sha256(pdbqt),
    })

    for st in stages:
        scores: list[float] = []
        note = ""
        for n in range(st["seeds"]):
            seed = BASE_SEED + n
            with tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp) / "pose.pdbqt"
                modes, err = run_vina(target, pdbqt, out, seed,
                                      st["exhaustiveness"])
                if err:
                    note = err
                    break
                scores.append(modes[0])
                if n == 0:
                    keep = POSES / f"{tag}_{st['stage']}.pdbqt"
                    keep.write_bytes(out.read_bytes())
        if not scores:
            print(f"  [{form}] {st['stage']}: failed, {note}")
            rows.append({**base, "stage": st["stage"], "status": "error",
                         "note": note})
            continue

        mean = sum(scores) / len(scores)
        spread = max(scores) - min(scores)
        if len(scores) > 1:
            var = sum((s - mean) ** 2 for s in scores) / (len(scores) - 1)
            sd = var ** 0.5
            conv = "yes" if spread <= 1.0 else "no"
        else:
            # One seed gives no spread to measure, so convergence is not
            # assessed rather than silently reported as agreement.
            sd = 0.0
            conv = "n/a, single seed"
        print(f"  [{form}] {st['stage']}: best {min(scores):.2f} kcal/mol "
              f"(mean {mean:.2f}, spread {spread:.2f})")
        rows.append({
            **base, "net_charge": charge, "rotatable_bonds": rotb,
            "heavy_atoms": heavy, "torsdof": tors, "stage": st["stage"],
            "exhaustiveness": st["exhaustiveness"], "seeds": st["seeds"],
            "seed_scores": "; ".join(f"{s:.2f}" for s in scores),
            "affinity_mean": f"{mean:.3f}", "affinity_sd": f"{sd:.3f}",
            "affinity_best": f"{min(scores):.2f}",
            "affinity_spread": f"{spread:.2f}",
            "converged": conv, "status": "ok", "note": note,
        })


def finish(rows: list[dict], out_csv: Path) -> int:
    """Merge this run's rows into the file, keyed on compound/form/stage.

    An earlier version truncated the file and wrote only the current run.
    One dropped network connection then replaced two good results with two
    fetch_failed rows, and the only copy of those numbers was a log. A row
    is now replaced only by a row for the same compound, ionisation state
    and stage, and a failure does not displace a success.
    """
    def key(r: dict) -> tuple:
        return (r.get("target_key", ""), r.get("name", ""),
                r.get("form", ""), r.get("stage", ""))

    merged: dict[tuple, dict] = {}
    if out_csv.exists():
        with out_csv.open(newline="", encoding="utf-8") as fh:
            for old in csv.DictReader(fh):
                merged[key(old)] = old

    for r in rows:
        k = key(r)
        if (r.get("status") != "ok" and k in merged
                and merged[k].get("status") == "ok"):
            print(f"  keeping existing result for {k[1]} {k[2]} {k[3]}; "
                  f"this run reported {r.get('status')}")
            continue
        merged[k] = r

    # A fetch failure carries no form and no stage, so it keys differently
    # from that compound's results and would otherwise sit beside them as a
    # phantom row saying the compound failed when it did not.
    have_results = {r.get("name") for r in merged.values()
                    if r.get("status") == "ok"}
    merged = {k: r for k, r in merged.items()
              if not (r.get("status") != "ok" and not r.get("stage")
                      and r.get("name") in have_results)}

    ordered = sorted(merged.values(),
                     key=lambda r: (r.get("name", ""), r.get("form", ""),
                                    r.get("stage", "")))
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        for r in ordered:
            w.writerow({k: r.get(k, "") for k in FIELDS})
    rows = ordered
    print(f"\nwrote {out_csv.relative_to(REPO)}  ({len(rows)} rows)")

    ok = [r for r in rows if r.get("status") == "ok"
          and r.get("stage") == "screen"]
    if ok:
        print("\nScreen settings, comparable with the constituent ranking:")
        for r in sorted(ok, key=lambda r: float(r["affinity_best"])):
            label = r["name"] if r["form"] == "rule" else \
                f"{r['name']} ({r['form']})"
            print(f"  {label:<26} {r['affinity_best']:>7} kcal/mol "
                  f"charge {r['net_charge']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
