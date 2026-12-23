"""Convert the prepared 3D ligands to PDBQT with Meeko, and check the result.

Input : data/interim/ligands/<skeleton>.sdf   (from script 05)
Output: data/interim/ligands_pdbqt/<skeleton>.pdbqt
        data/interim/pdbqt_manifest.csv

Meeko, not Open Babel, and the reasons are worth stating precisely because it
is easy to overstate them.

Two things were measured on the same molecule, chlorogenic acid, deprotonated
to -1 by script 05:

  Open Babel 3.1.1, --partialcharge gasteiger : charges sum to +0.002
  Meeko 0.9.0                                 : charges sum to -0.999

Open Babel's Gasteiger implementation sums to zero regardless of formal
charge, so every carboxylate in the set came out electrically neutral. How
much that matters depends on the scoring function, and the honest answer is
that it depends:

  Vina (default)  has no electrostatic term. It scores on atom types, so the
                  partial charges are not read and this error alone would not
                  move a default-Vina score.
  AD4 (--scoring ad4)  does use partial charges. There the error is real.

The defect that bites under either scoring function is different: Open Babel
wrote all 42 atoms, where Meeko writes 30. Meeko merges non-polar hydrogens,
which is the AutoDock united-atom convention the engine's atom typing assumes.
Open Babel's all-atom output is not that convention.

Meeko is also the ligand preparation tool that ships with AutoDock Vina 1.2,
so its atom typing and torsion tree are what the engine expects. Merging
non-polar hydrogens does not change heavy atom counts, which is why the
parity check below still applies.

Every output is parsed back and checked rather than trusted:

  - heavy atom count matches the SDF it came from
  - exactly one ROOT record (more than one means a disconnected structure,
    which Vina cannot dock; script 05 now desalts, so this should not recur)
  - a TORSDOF record exists
  - net charge is within tolerance of the formal charge from script 05

Anything failing a check is reported and excluded from the clean set. It is
not silently repaired.

Usage: python scripts/06_ligands_to_pdbqt.py [--limit N] [--force]
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
LIG_SDF = REPO / "data" / "interim" / "ligands"
LIG_PDBQT = REPO / "data" / "interim" / "ligands_pdbqt"
LIG_MANIFEST = REPO / "data" / "interim" / "ligand_manifest.csv"
OUT_MANIFEST = REPO / "data" / "interim" / "pdbqt_manifest.csv"
PROVENANCE = REPO / "data" / "provenance.jsonl"

# Meeko reproduces formal charge closely; 0.05 is generous for rounding in the
# six-character PDBQT charge field and tight enough to catch a lost charge.
CHARGE_TOLERANCE = 0.05

# Meeko macrocycle glue pseudo-atoms: G followed by a digit. CG is a real
# carbon and deliberately does not match.
PSEUDO_ATOM = re.compile(r"G\d+")


def meeko_binary() -> str:
    for name in ("mk_prepare_ligand.py", "mk_prepare_ligand"):
        found = shutil.which(name)
        if found:
            return found
    print("Meeko not found on PATH.", file=sys.stderr)
    print("Install it with:  pip install meeko gemmi", file=sys.stderr)
    print("(gemmi is an undeclared runtime dependency of meeko 0.9.)", file=sys.stderr)
    print("scripts/00_setup_wsl.sh installs both.", file=sys.stderr)
    raise SystemExit(2)


def meeko_version() -> str:
    try:
        out = subprocess.run(
            [sys.executable, "-c", "import meeko; print(meeko.__version__)"],
            capture_output=True, timeout=60,
        )
        return out.stdout.decode(errors="replace").strip() or "unknown"
    except Exception:
        return "unknown"


def sdf_heavy_atoms(path: Path) -> int:
    """Heavy atom count from the V2000 counts line, without needing RDKit."""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 4:
        return -1
    try:
        n_atoms = int(lines[3][0:3])
    except (ValueError, IndexError):
        return -1
    heavy = 0
    for line in lines[4:4 + n_atoms]:
        if len(line) >= 34 and line[31:34].strip() not in ("", "H"):
            heavy += 1
    return heavy


def parse_pdbqt(path: Path) -> dict:
    """Parse a Meeko PDBQT.

    Atom typing note. Meeko breaks macrocycles so Vina can sample ring
    conformations, and writes two kinds of extra record to do it:

      G0, G1, ...  pseudo-atoms holding the broken bond closed. Not real
                   atoms, and must not be counted when comparing against the
                   source SDF.
      CG           a real carbon at the break point, retyped. Counted.

    Reading G0/G1 as heavy atoms is what made twelve macrocyclic ligands look
    as though Meeko had invented atoms.
    """
    atoms = heavy = branches = roots = pseudo = 0
    charge = 0.0
    torsdof = None
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("ATOM", "HETATM")):
            atoms += 1
            try:
                charge += float(line[70:76])
            except (ValueError, IndexError):
                pass
            atype = line[77:79].strip()
            if PSEUDO_ATOM.fullmatch(atype):
                pseudo += 1
            elif atype[:1] not in ("H", ""):
                heavy += 1
        elif line.startswith("TORSDOF"):
            try:
                torsdof = int(line.split()[1])
            except (ValueError, IndexError):
                torsdof = -1
        elif line.startswith("BRANCH"):
            branches += 1
        elif line.startswith("ROOT"):
            roots += 1
    return {"atoms": atoms, "heavy": heavy, "charge": charge, "pseudo": pseudo,
            "torsdof": torsdof, "branches": branches, "roots": roots}


def main(argv: list[str]) -> int:
    limit = int(argv[argv.index("--limit") + 1]) if "--limit" in argv else None
    force = "--force" in argv

    if not LIG_SDF.is_dir() or not any(LIG_SDF.glob("*.sdf")):
        print(f"no ligand SDFs in {LIG_SDF}; run 05_prepare_ligands.py first", file=sys.stderr)
        return 1

    binary = meeko_binary()
    version = meeko_version()
    print(f"meeko: {version}  ({binary})")

    expected_charge: dict[str, str] = {}
    if LIG_MANIFEST.exists():
        with LIG_MANIFEST.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                expected_charge[row["inchikey_skeleton"]] = row.get("net_charge", "")

    sdfs = sorted(LIG_SDF.glob("*.sdf"))
    if limit:
        sdfs = sdfs[:limit]
    LIG_PDBQT.mkdir(parents=True, exist_ok=True)

    print(f"converting {len(sdfs)} ligands")
    print()

    manifest: list[dict] = []
    clean = 0

    for i, sdf in enumerate(sdfs, 1):
        skel = sdf.stem
        dest = LIG_PDBQT / f"{skel}.pdbqt"
        rec: dict = {
            "inchikey_skeleton": skel, "status": "", "sdf_heavy_atoms": "",
            "pdbqt_heavy_atoms": "", "pdbqt_atom_records": "", "torsdof": "",
            "branches": "", "macrocycle_pseudo_atoms": "",
            "net_charge_expected": expected_charge.get(skel, ""),
            "net_charge_pdbqt": "", "checks_failed": "", "pdbqt_path": "",
        }

        if dest.exists() and not force:
            rec["status"] = "exists"
        else:
            proc = subprocess.run(
                [binary, "-i", str(sdf), "-o", str(dest)],
                capture_output=True, timeout=300,
            )
            combined = (proc.stdout + proc.stderr).decode(errors="replace")
            if not dest.exists() or "No PDBQT files were written" in combined:
                rec["status"] = "meeko_failed"
                detail = [ln.strip() for ln in combined.splitlines()
                          if ln.strip() and "error" in ln.lower()]
                rec["checks_failed"] = ("; ".join(detail) or
                                        f"meeko returned {proc.returncode}")[:200]
                manifest.append(rec)
                print(f"  FAILED {skel}: {rec['checks_failed']}")
                continue
            rec["status"] = "converted"

        want_heavy = sdf_heavy_atoms(sdf)
        got = parse_pdbqt(dest)
        rec["sdf_heavy_atoms"] = want_heavy
        rec["pdbqt_heavy_atoms"] = got["heavy"]
        rec["pdbqt_atom_records"] = got["atoms"]
        rec["torsdof"] = got["torsdof"] if got["torsdof"] is not None else ""
        rec["branches"] = got["branches"]
        rec["macrocycle_pseudo_atoms"] = got["pseudo"]
        rec["net_charge_pdbqt"] = f"{got['charge']:.3f}"

        failures = []
        if want_heavy >= 0 and got["heavy"] != want_heavy:
            failures.append(f"heavy atoms {got['heavy']} != sdf {want_heavy}")
        if got["torsdof"] is None:
            failures.append("no TORSDOF record")
        if got["roots"] != 1:
            failures.append(f"{got['roots']} ROOT records, expected 1 "
                            "(disconnected structure: Vina cannot dock this)")
        exp = rec["net_charge_expected"]
        if exp not in ("", None):
            try:
                if abs(got["charge"] - float(exp)) > CHARGE_TOLERANCE:
                    failures.append(
                        f"net charge {got['charge']:+.2f} vs expected {float(exp):+.0f}")
            except ValueError:
                pass

        if failures:
            rec["checks_failed"] = "; ".join(failures)
            rec["status"] = "check_failed"
            print(f"  CHECK  {skel}: {rec['checks_failed']}")
        else:
            clean += 1
            rec["pdbqt_path"] = str(dest.relative_to(REPO))

        manifest.append(rec)
        if i % 25 == 0:
            print(f"  {i}/{len(sdfs)} ... {clean} clean")

    with OUT_MANIFEST.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(manifest[0].keys()))
        w.writeheader()
        w.writerows(manifest)

    failed = [m for m in manifest if m["status"] in ("meeko_failed", "check_failed")]
    charged_clean = [m for m in manifest
                     if m["net_charge_expected"] not in ("", "0", 0) and m["pdbqt_path"]]
    print()
    print(f"clean               : {clean}/{len(sdfs)}")
    print(f"failed checks       : {len(failed)}")
    print(f"charged and clean   : {len(charged_clean)}  (formal charge preserved)")
    macro = [m for m in manifest if str(m.get("macrocycle_pseudo_atoms") or "0") not in ("0", "")]
    print(f"macrocyclic         : {len(macro)}  (ring flexibility sampled by Vina)")
    print(f"written             : {OUT_MANIFEST}")
    print()
    if failed:
        print("Ligands failing a check remain in the directory but are excluded")
        print("from the clean count. Inspect them before docking.")
    print("Next: receptor preparation (script 07).")

    entry = {
        "name": "ligands_pdbqt",
        "kind": "derived_structures",
        "written_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "local_path": str(LIG_PDBQT),
        "rows": clean,
        "licence": "Derived from PubChem structures; free to use and redistribute",
        "software": {"meeko": version},
        "parameters": {
            "charge_model": "gasteiger via RDKit, formal charge preserved",
            "nonpolar_hydrogens": "merged (AutoDock convention)",
        },
        "checks": {
            "heavy_atom_parity": "pdbqt vs source sdf",
            "torsion_tree": "exactly one ROOT, TORSDOF present",
            "net_charge_tolerance": CHARGE_TOLERANCE,
        },
        "notes": (
            f"{clean} of {len(sdfs)} ligands passed all checks; {len(failed)} did not. "
            "Meeko replaced Open Babel 3.1.1, which was measured writing Gasteiger "
            "charges summing to zero regardless of formal charge (chlorogenic acid "
            "+0.002 against a formal -1; Meeko -0.999) and which does not merge "
            "non-polar hydrogens. Charge affects AD4 scoring, not the default Vina "
            "scoring function, which has no electrostatic term; the hydrogen "
            "convention affects both."
        ),
    }
    with PROVENANCE.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(entry, ensure_ascii=False) + "\n")

    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
