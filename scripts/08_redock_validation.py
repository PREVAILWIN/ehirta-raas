"""Redocking validation: can Vina reproduce each crystal pose it was given?

Input : data/interim/receptors/<target>_receptor.pdbqt   (script 07)
        data/interim/receptors/<target>_ref_ligand.pdb    (script 07)
        config/targets.csv
Output: data/interim/redock/<target>_seed<N>_out.pdbqt
        data/interim/redock_validation.csv

This is the gate. Until a target's own co-crystal ligand docks back into its
own box and returns to within about 2 A of where crystallography put it, a
docking score from that target means nothing, and no amount of ranking
downstream will rescue it. Failure here points at the box, the receptor
preparation, or the protonation state, and all three are fixable; a score
produced before this check is not interpretable at all.

Two decisions below are what make the number trustworthy.

**RMSD is computed in place, with rdMolAlign.CalcRMS, never GetBestRMS.**
GetBestRMS superimposes the two molecules before measuring, which answers a
different question: "is the docked conformer the same shape?" rather than "is
it in the same place?" A pose docked into the wrong subsite, or flipped end
for end, can superimpose onto the crystal pose beautifully and report an
excellent RMSD while sitting nowhere near the real site. CalcRMS keeps both
molecules in their crystal frame, which is the only comparison that tests
what redocking is supposed to test. Both functions are symmetry-aware, and
symmetry matters here: a phenyl ring flipped 180 degrees is the same physical
pose, and a naive atom-by-atom RMSD would wrongly penalise it.

**Two RMSDs are reported, not one.** `rmsd_top` is the pose Vina ranked
first, which is what a production run would actually use. `rmsd_best` is the
closest pose anywhere in the output. When the top pose is wrong but a later
one is right, the sampling worked and the scoring misranked it; that is a
different diagnosis from sampling never finding the pose at all, and
collapsing them into one number hides it.

Bond orders come from the RCSB ideal SDF for each component, because a PDB
record carries coordinates and element symbols but no bond orders, and
perceiving them from geometry is exactly where silent errors enter.

Usage:
  python scripts/08_redock_validation.py [--target KEY] [--seeds N]
                                         [--exhaustiveness N] [--cpu N]
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import shutil
import subprocess
import sys
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
TARGETS = REPO / "config" / "targets.csv"
RECEPTORS = REPO / "data" / "interim" / "receptors"
REDOCK = REPO / "data" / "interim" / "redock"
COMPONENTS = REPO / "data" / "raw" / "components"
OUT_CSV = REPO / "data" / "interim" / "redock_validation.csv"
PROVENANCE = REPO / "data" / "provenance.jsonl"

IDEAL_SDF_URL = "https://files.rcsb.org/ligands/download/{lig}_ideal.sdf"

# The conventional threshold. 2.0 A is what the docking literature treats as a
# reproduced pose; it is a convention, not a law of nature, and it is recorded
# here so the number is not mistaken for something derived.
RMSD_PASS = 2.0

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, rdMolAlign
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    print("RDKit is required. Run this inside the WSL environment:", file=sys.stderr)
    print("  source ~/.venvs/ehirta/bin/activate", file=sys.stderr)
    raise SystemExit(2)


def load_protonate():
    """Borrow the protonation rules from script 05 rather than restate them.

    The reference ligand must be prepared exactly as the 96 test ligands were,
    or the validation does not validate the pipeline that will actually be
    run. Lisinopril makes the point: at pH 7.4 it is a zwitterion, two
    carboxylates deprotonated and the primary amine protonated, net -1.
    Docking it neutral against test ligands prepared as ions would compare two
    different preparations and call the result a control.

    Script 05's module name begins with a digit, so it cannot be imported by
    name; it is loaded by path. If the rules there change, they change here.
    """
    import importlib.util
    src = Path(__file__).resolve().parent / "05_prepare_ligands.py"
    spec = importlib.util.spec_from_file_location("prep05", src)
    if spec is None or spec.loader is None:
        return None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return getattr(module, "protonate", None)


def need(binary: str, hint: str) -> str:
    found = shutil.which(binary)
    if not found:
        print(f"{binary} not found on PATH. {hint}", file=sys.stderr)
        raise SystemExit(2)
    return found


def fetch_ideal_sdf(lig: str) -> Path | None:
    """RCSB ideal SDF for a chemical component. Cached; CC0."""
    COMPONENTS.mkdir(parents=True, exist_ok=True)
    dest = COMPONENTS / f"{lig}_ideal.sdf"
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    url = IDEAL_SDF_URL.format(lig=lig)
    try:
        with urllib.request.urlopen(url, timeout=60) as r:
            dest.write_bytes(r.read())
    except Exception:
        curl = shutil.which("curl")
        if not curl:
            return None
        proc = subprocess.run([curl, "-sS", "-L", "-o", str(dest), url],
                              capture_output=True, timeout=120)
        if proc.returncode != 0:
            return None
    if not dest.exists() or dest.stat().st_size == 0:
        return None
    with PROVENANCE.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps({
            "name": f"component_{lig.lower()}_ideal",
            "kind": "reference_structure",
            "source_url": url,
            "accessed_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "licence": "RCSB PDB, CC0 1.0",
            "local_path": str(dest),
            "notes": "Ideal-geometry SDF, used only as a bond-order template; "
                     "its coordinates are discarded.",
        }, ensure_ascii=False) + "\n")
    return dest


def reference_molecule(target: dict) -> tuple[Chem.Mol | None, str]:
    """Crystal coordinates with correct bond orders.

    The PDB record gives coordinates and elements, no bond orders. Perceiving
    them from geometry at 2-3 A resolution is unreliable, so the component's
    ideal SDF supplies the bond orders and the crystal record supplies the
    positions. The ideal SDF's own coordinates are never used.
    """
    lig = target["cocrystal_ligand"].strip()
    pdb = RECEPTORS / f"{target['target_key']}_ref_ligand.pdb"
    if not pdb.exists():
        return None, "reference ligand PDB missing; run 07_prepare_receptors.py"

    mol = Chem.MolFromPDBFile(str(pdb), removeHs=False, sanitize=False)
    if mol is None:
        return None, "could not read reference ligand PDB"

    template_path = fetch_ideal_sdf(lig)
    if template_path is None:
        return None, f"could not fetch ideal SDF for component {lig}"

    template = Chem.MolFromMolFile(str(template_path), sanitize=True)
    if template is None:
        return None, f"could not parse ideal SDF for {lig}"
    template = Chem.RemoveHs(template)

    try:
        mol = AllChem.AssignBondOrdersFromTemplate(template, mol)
    except Exception as exc:
        return None, f"bond-order assignment failed for {lig}: {type(exc).__name__}"

    try:
        Chem.SanitizeMol(mol)
    except Exception as exc:
        return None, f"sanitisation failed for {lig}: {type(exc).__name__}"

    # Same protonation rules as the test ligands, then explicit hydrogens.
    # Meeko refuses a molecule with implicit Hs, and the crystal record has
    # none; addCoords places them geometrically and leaves every heavy atom
    # exactly where crystallography put it, which the RMSD depends on.
    protonate = load_protonate()
    if protonate is None:
        return None, "could not load protonation rules from 05_prepare_ligands.py"
    mol, changes = protonate(mol)
    mol = Chem.AddHs(mol, addCoords=True)
    if mol.GetNumConformers() == 0:
        return None, "hydrogen addition lost the crystal conformer"
    return mol, "; ".join(changes)


def run_vina(vina: str, target: dict, ligand: Path, out: Path,
             seed: int, exhaustiveness: int, cpu: int) -> tuple[float | None, str]:
    cmd = [
        vina,
        "--receptor", str(RECEPTORS / f"{target['target_key']}_receptor.pdbqt"),
        "--ligand", str(ligand),
        "--center_x", target["center_x"], "--center_y", target["center_y"],
        "--center_z", target["center_z"],
        "--size_x", target["size_x"], "--size_y", target["size_y"],
        "--size_z", target["size_z"],
        "--exhaustiveness", str(exhaustiveness),
        "--seed", str(seed), "--cpu", str(cpu),
        "--out", str(out),
    ]
    proc = subprocess.run(cmd, capture_output=True, timeout=7200)
    if proc.returncode != 0 or not out.exists():
        err = proc.stderr.decode(errors="replace").strip().splitlines()
        return None, (err[-1] if err else f"vina returned {proc.returncode}")[:160]
    best = None
    for line in out.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("REMARK VINA RESULT"):
            try:
                best = float(line.split()[3])
                break
            except (ValueError, IndexError):
                pass
    return best, ""


def poses_from_pdbqt(mk_export: str, docked: Path) -> tuple[list[Chem.Mol], str]:
    """Rebuild docked poses as molecules via Meeko, which stores the input
    SMILES in the PDBQT so the reconstruction is exact rather than perceived.

    Returns the poses and an error string. An earlier version returned only the
    poses, so a missing dependency inside mk_export surfaced as "no poses
    parsed" with the real traceback discarded. Report what failed.
    """
    sdf = docked.with_suffix(".sdf")
    # mk_export takes the docking result positionally and writes SDF with -s.
    proc = subprocess.run([mk_export, str(docked), "-s", str(sdf)],
                          capture_output=True, timeout=600)
    combined = (proc.stdout + proc.stderr).decode(errors="replace")
    if not sdf.exists() or sdf.stat().st_size == 0:
        last = [ln.strip() for ln in combined.splitlines() if ln.strip()]
        return [], (last[-1] if last else f"mk_export returned {proc.returncode}")[:160]
    supplier = Chem.SDMolSupplier(str(sdf), removeHs=True, sanitize=True)
    poses = [m for m in supplier if m is not None]
    if not poses:
        return [], "mk_export wrote an SDF but no pose could be parsed from it"
    return poses, ""


def main(argv: list[str]) -> int:
    only = argv[argv.index("--target") + 1] if "--target" in argv else None
    seeds_n = int(argv[argv.index("--seeds") + 1]) if "--seeds" in argv else 3
    exh = int(argv[argv.index("--exhaustiveness") + 1]) if "--exhaustiveness" in argv else 32
    cpu = int(argv[argv.index("--cpu") + 1]) if "--cpu" in argv else 8

    vina = need("vina", "Install with: sudo apt-get install -y autodock-vina")
    mk_prep = need("mk_prepare_ligand.py", "pip install meeko gemmi")
    mk_export = need("mk_export.py", "pip install meeko gemmi")

    with TARGETS.open(newline="", encoding="utf-8") as fh:
        targets = [t for t in csv.DictReader(fh)
                   if only is None or t["target_key"] == only]
    if not targets:
        print(f"no target matching {only!r}", file=sys.stderr)
        return 1

    REDOCK.mkdir(parents=True, exist_ok=True)
    seeds = [0xF00D + i for i in range(seeds_n)]

    print(f"redocking {len(targets)} target(s)")
    print(f"exhaustiveness={exh}  seeds={seeds}  cpu={cpu}  pass<= {RMSD_PASS} A")
    print()

    rows: list[dict] = []
    for t in targets:
        key = t["target_key"]
        rec: dict = {
            "target_key": key, "pdb_id": t["pdb_id"],
            "cocrystal_ligand": t["cocrystal_ligand"],
            "cocrystal_name": t["cocrystal_name"],
            "redock_control": t["redock_control"],
            "exhaustiveness": exh, "seeds": " ".join(str(s) for s in seeds),
            "affinity_top": "", "rmsd_top": "", "rmsd_best": "",
            "rmsd_top_per_seed": "", "n_poses": "",
            "net_charge": "", "protonation_changes": "",
            "verdict": "", "note": "",
        }

        ref, detail = reference_molecule(t)
        if ref is None:
            rec["verdict"] = "error"
            rec["note"] = detail
            rows.append(rec)
            print(f"!! {key:<9} {detail}")
            continue
        rec["protonation_changes"] = detail

        ref_noh = Chem.RemoveHs(ref)
        ref_sdf = REDOCK / f"{key}_ref.sdf"
        w = Chem.SDWriter(str(ref_sdf))
        w.write(ref)
        w.close()

        ref_pdbqt = REDOCK / f"{key}_ref.pdbqt"
        proc = subprocess.run([mk_prep, "-i", str(ref_sdf), "-o", str(ref_pdbqt)],
                              capture_output=True, timeout=600)
        if not ref_pdbqt.exists():
            detail = (proc.stdout + proc.stderr).decode(errors="replace")
            rec["verdict"] = "error"
            rec["note"] = f"meeko could not prepare the reference ligand: {detail.strip()[:120]}"
            rows.append(rec)
            print(f"!! {key:<9} {rec['note']}")
            continue

        rec["net_charge"] = Chem.GetFormalCharge(ref)
        print(f"   {key:<9} {t['cocrystal_ligand']} ({t['cocrystal_name']}) "
              f"{ref_noh.GetNumAtoms()} heavy atoms  "
              f"net charge {rec['net_charge']:+d}")
        if detail:
            print(f"       protonation: {detail}")

        per_seed: list[str] = []
        all_rmsd: list[float] = []
        top_rmsds: list[float] = []
        affinity_top = None
        n_poses = 0

        for seed in seeds:
            out = REDOCK / f"{key}_seed{seed}_out.pdbqt"
            aff, verr = run_vina(vina, t, ref_pdbqt, out, seed, exh, cpu)
            if aff is None:
                per_seed.append(f"{seed}:vina_failed")
                rec["note"] = verr
                continue
            if affinity_top is None:
                affinity_top = aff

            poses, perr = poses_from_pdbqt(mk_export, out)
            if not poses:
                per_seed.append(f"{seed}:export_failed")
                rec["note"] = perr
                print(f"       seed {seed}: docked (affinity {aff:+.2f}) but export "
                      f"failed: {perr}")
                continue
            n_poses = max(n_poses, len(poses))

            seed_rmsds = []
            for pose in poses:
                try:
                    # CalcRMS, not GetBestRMS: in place, no superposition.
                    seed_rmsds.append(rdMolAlign.CalcRMS(Chem.RemoveHs(pose), ref_noh))
                except Exception:
                    continue
            if not seed_rmsds:
                per_seed.append(f"{seed}:rmsd_failed")
                continue

            top_rmsds.append(seed_rmsds[0])
            all_rmsd.extend(seed_rmsds)
            per_seed.append(f"{seed}:{seed_rmsds[0]:.2f}")
            print(f"       seed {seed}: affinity {aff:+.2f} kcal/mol  "
                  f"top-pose RMSD {seed_rmsds[0]:.2f} A  "
                  f"best-of-{len(seed_rmsds)} {min(seed_rmsds):.2f} A")

        rec["affinity_top"] = f"{affinity_top:+.2f}" if affinity_top is not None else ""
        rec["rmsd_top_per_seed"] = "; ".join(per_seed)
        rec["n_poses"] = n_poses
        if top_rmsds:
            rec["rmsd_top"] = f"{min(top_rmsds):.2f}"
        if all_rmsd:
            rec["rmsd_best"] = f"{min(all_rmsd):.2f}"

        if not top_rmsds:
            rec["verdict"] = "error"
            rec["note"] = rec["note"] or "no pose could be compared"
        elif min(top_rmsds) <= RMSD_PASS:
            rec["verdict"] = "pass"
        elif all_rmsd and min(all_rmsd) <= RMSD_PASS:
            rec["verdict"] = "scoring_misranked"
            rec["note"] = ("sampling found the crystal pose but Vina did not rank it "
                           "first; treat this target's ranking with caution")
        else:
            rec["verdict"] = "fail"
            rec["note"] = ("crystal pose not reproduced; check the grid box, chain "
                           "selection and protonation before using this target")

        print(f"       verdict: {rec['verdict'].upper()}")
        print()
        rows.append(rec)

    # Merge rather than overwrite. A --target run must not erase the verdicts
    # of targets it did not touch: this file is the record of which targets may
    # be carried into script 09, and silently shrinking it to one row would
    # make a single-target rerun look like the whole validation.
    merged: dict[str, dict] = {}
    if OUT_CSV.exists():
        with OUT_CSV.open(newline="", encoding="utf-8") as fh:
            for prior in csv.DictReader(fh):
                merged[prior["target_key"]] = prior
    for r in rows:
        merged[r["target_key"]] = r

    order = [t["target_key"] for t in csv.DictReader(TARGETS.open(newline="", encoding="utf-8"))]
    ordered = ([merged[k] for k in order if k in merged] +
               [v for k, v in merged.items() if k not in order])
    fields = list(rows[0].keys())
    for extra in ordered:
        for k in extra:
            if k not in fields:
                fields.append(k)
    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=fields)
        wr.writeheader()
        wr.writerows({k: row.get(k, "") for k in fields} for row in ordered)

    passed = [r for r in rows if r["verdict"] == "pass"]
    misranked = [r for r in rows if r["verdict"] == "scoring_misranked"]
    failed = [r for r in rows if r["verdict"] in ("fail", "error")]

    print("=" * 62)
    print(f"this run          : {' '.join(r['target_key'] for r in rows)}")
    print(f"pass              : {len(passed)}/{len(rows)}")
    print(f"scoring misranked : {len(misranked)}")
    print(f"fail or error     : {len(failed)}")
    print(f"written           : {OUT_CSV}")
    print()
    for r in rows:
        print(f"  {r['target_key']:<9} {r['verdict']:<18} "
              f"top={r['rmsd_top'] or '-':>5}  best={r['rmsd_best'] or '-':>5}  "
              f"{r['cocrystal_name']}")
    print()
    # Judge the WHOLE record, not just this run. Printing "all targets
    # reproduce their crystal pose, docking may proceed" after a single
    # --target run is how a one-target pass gets mistaken for a validated
    # project, so the verdict below counts every target in config/targets.csv
    # and names the ones still untested.
    all_verdicts = {r["target_key"]: r.get("verdict", "") for r in ordered}
    untested = [k for k in order if all_verdicts.get(k) in (None, "")]
    not_passing = [k for k in order
                   if all_verdicts.get(k) not in ("", "pass", None)]

    print()
    print("-" * 62)
    print("WHOLE PROJECT, from the merged record:")
    print(f"  targets in config : {len(order)}")
    print(f"  passing           : {sum(1 for k in order if all_verdicts.get(k) == 'pass')}")
    print(f"  not passing       : {', '.join(not_passing) or 'none'}")
    print(f"  never tested      : {', '.join(untested) or 'none'}")
    print()
    if not_passing or untested:
        print("Docking may NOT proceed for every target. A target that has not")
        print("passed must not be carried into script 09 as though its scores")
        print("were comparable: fix the preparation, or drop it and say so in")
        print("the write-up.")
    else:
        print("Every target in config/targets.csv reproduces its crystal pose.")
        print("Docking may proceed.")

    with PROVENANCE.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps({
            "name": "redock_validation",
            "kind": "validation",
            "written_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "local_path": str(OUT_CSV),
            "rows": len(rows),
            "software": {"autodock_vina": "1.2.7", "rmsd": "RDKit rdMolAlign.CalcRMS"},
            "parameters": {
                "exhaustiveness": exh, "seeds": seeds, "cpu": cpu,
                "rmsd_threshold_angstrom": RMSD_PASS,
                "rmsd_method": ("CalcRMS, symmetry-aware and computed in place; "
                                "GetBestRMS deliberately not used, as superposition "
                                "would mask a pose docked in the wrong location"),
                "bond_orders": "RCSB ideal SDF template; crystal coordinates retained",
            },
            "result": {r["target_key"]: r["verdict"] for r in rows},
            "notes": f"{len(passed)} of {len(rows)} targets reproduced the crystal pose "
                     f"within {RMSD_PASS} A.",
        }, ensure_ascii=False) + "\n")

    return 0 if len(passed) == len(rows) else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
