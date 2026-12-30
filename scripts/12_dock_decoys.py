#!/usr/bin/env python3
"""Prepare and dock the property-matched decoys against AT1R.

Decoys are docked at the screen settings the constituents and the reference
actives were run at (exhaustiveness 8, one seed), because enrichment is a
comparison between actives and decoys and both sides must be measured the
same way. A decoy run at protocol settings against an active run at screen
settings would produce an enrichment figure that reflects the settings.

Results go to their own file. Decoys are not constituents of *Euphorbia
hirta* and must never be merged into the constituent ranking.

Usage, inside WSL with the project venv active:

    python scripts/12_dock_decoys.py [--workers 4] [--limit N] [--dry-run]
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
DECOYS = REPO / "data" / "interim" / "decoys.csv"
TARGETS = REPO / "config" / "targets.csv"
RECEPTORS = REPO / "data" / "interim" / "receptors"
LIG_DIR = REPO / "data" / "interim" / "decoy_ligands"
OUT_CSV = REPO / "data" / "interim" / "decoy_docking.csv"

LIGAND_SEED = 0xF00D
N_CONF = 1
BASE_SEED = 61453
NUM_MODES = 9
EXHAUSTIVENESS = 8
SEED = BASE_SEED

FIELDS = [
    "target_key", "decoy_chembl_id", "for_active", "stage", "exhaustiveness",
    "seeds", "molecular_weight", "net_charge", "heavy_atoms", "torsdof",
    "affinity_best", "status", "note",
]


def load_05():
    import importlib.util
    path = REPO / "scripts" / "05_prepare_ligands.py"
    spec = importlib.util.spec_from_file_location("prep05", path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot import {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_target(key: str) -> dict:
    with TARGETS.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["target_key"] == key:
                return row
    raise SystemExit(f"target {key} is not in {TARGETS}")


def to_pdbqt(sdf: Path, out: Path) -> tuple[bool, str]:
    mk = (shutil.which("mk_prepare_ligand.py")
          or shutil.which("mk_prepare_ligand"))
    if not mk:
        return False, "mk_prepare_ligand.py not on PATH"
    proc = subprocess.run([mk, "-i", str(sdf), "-o", str(out)],
                          capture_output=True, timeout=600)
    combined = (proc.stdout + proc.stderr).decode(errors="replace")
    if not out.exists() or "No PDBQT files were written" in combined:
        detail = [ln.strip() for ln in combined.splitlines()
                  if ln.strip() and "error" in ln.lower()]
        return False, ("; ".join(detail)
                       or f"meeko returned {proc.returncode}")[:200]
    return True, ""


def pdbqt_torsdof(path: Path) -> str:
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("TORSDOF"):
            return line.split()[1]
    return ""


def run_vina(target: dict, ligand: Path, out: Path, cpu: int
             ) -> tuple[float | None, str]:
    vina = shutil.which("vina")
    if not vina:
        return None, "vina is not on PATH"
    cmd = [
        vina,
        "--receptor", str(RECEPTORS / f"{target['target_key']}_receptor.pdbqt"),
        "--ligand", str(ligand),
        "--center_x", target["center_x"], "--center_y", target["center_y"],
        "--center_z", target["center_z"],
        "--size_x", target["size_x"], "--size_y", target["size_y"],
        "--size_z", target["size_z"],
        "--exhaustiveness", str(EXHAUSTIVENESS),
        "--num_modes", str(NUM_MODES),
        "--seed", str(SEED), "--cpu", str(cpu),
        "--out", str(out),
    ]
    try:
        proc = subprocess.run(cmd, capture_output=True, timeout=7200)
    except subprocess.TimeoutExpired:
        return None, "vina exceeded the two hour timeout"
    if proc.returncode == -9:
        return None, "killed, out of memory"
    if proc.returncode != 0 or not out.exists():
        err = proc.stderr.decode(errors="replace").strip().splitlines()
        return None, (err[-1] if err else f"vina returned {proc.returncode}")[:160]
    for line in out.read_text(errors="replace").splitlines():
        if line.startswith("REMARK VINA RESULT"):
            try:
                return float(line.split()[3]), ""
            except (ValueError, IndexError):
                pass
    return None, "no VINA RESULT records"


def already_done(path: Path) -> set[str]:
    if not path.exists():
        return set()
    done = set()
    with path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row.get("status") == "ok":
                done.add(row["decoy_chembl_id"])
    return done


def append_row(path: Path, row: dict) -> None:
    new = not path.exists()
    with path.open("a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        if new:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in FIELDS})


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default="at1r")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--cpu", type=int, default=0)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args(argv)

    if not DECOYS.exists():
        print(f"{DECOYS} missing; run scripts/11_build_decoys.py first",
              file=sys.stderr)
        return 2

    with DECOYS.open(newline="", encoding="utf-8") as fh:
        decoys = list(csv.DictReader(fh))
    if args.limit:
        decoys = decoys[:args.limit]

    target = load_target(args.target)
    done = already_done(OUT_CSV)
    todo = [d for d in decoys if d["decoy_chembl_id"] not in done]

    cpu_each = args.cpu if args.cpu else max(1, 8 // max(args.workers, 1))
    print(f"target     : {args.target}")
    print(f"decoys     : {len(decoys)} total, {len(done)} already docked, "
          f"{len(todo)} to run")
    print(f"settings   : exhaustiveness {EXHAUSTIVENESS}, one seed "
          f"(screen, matching the actives and constituents)")
    print(f"workers    : {args.workers} x {cpu_each} threads")
    if args.dry_run:
        print("\ndry run, nothing executed")
        return 0
    if not todo:
        print("\nnothing to do")
        return 0

    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import Descriptors
        RDLogger.DisableLog("rdApp.*")
    except ImportError as exc:
        print(f"import failed: {exc}", file=sys.stderr)
        return 2

    prep = load_05()
    LIG_DIR.mkdir(parents=True, exist_ok=True)
    lock = threading.Lock()
    started = time.time()
    counter = {"n": 0}

    def one(d: dict) -> dict:
        cid = d["decoy_chembl_id"]
        base = {"target_key": args.target, "decoy_chembl_id": cid,
                "for_active": d["for_active"], "stage": "screen",
                "exhaustiveness": EXHAUSTIVENESS, "seeds": 1,
                "molecular_weight": d["molecular_weight"],
                "net_charge": d["net_charge"]}

        pdbqt = LIG_DIR / f"{cid}.pdbqt"
        if not pdbqt.exists():
            mol, info = prep.build(d["smiles"], LIGAND_SEED, N_CONF, True)
            if mol is None:
                return {**base, "status": info["status"],
                        "note": info.get("note", "")}
            sdf = LIG_DIR / f"{cid}.sdf"
            w = Chem.SDWriter(str(sdf))
            w.write(mol)
            w.close()
            ok, err = to_pdbqt(sdf, pdbqt)
            if not ok:
                return {**base, "status": "pdbqt_failed", "note": err}
            base["heavy_atoms"] = mol.GetNumHeavyAtoms()
        base["torsdof"] = pdbqt_torsdof(pdbqt)

        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "pose.pdbqt"
            score, err = run_vina(target, pdbqt, out, cpu_each)
        if score is None:
            return {**base, "status": "error", "note": err}
        return {**base, "affinity_best": f"{score:.2f}", "status": "ok"}

    with cf.ThreadPoolExecutor(max_workers=args.workers) as pool:
        for row in pool.map(one, todo):
            with lock:
                append_row(OUT_CSV, row)
                counter["n"] += 1
                n = counter["n"]
                rate = (time.time() - started) / n
                left = (len(todo) - n) * rate / 60
                print(f"  [{n}/{len(todo)}] {row['decoy_chembl_id']:<16}"
                      f"{row.get('affinity_best', row['status']):>9}"
                      f"   ~{left:.0f} min left", flush=True)

    with OUT_CSV.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    ok = [r for r in rows if r["status"] == "ok"]
    print(f"\n{len(ok)} of {len(rows)} decoys scored")
    if len(ok) < len(rows):
        bad = [r for r in rows if r["status"] != "ok"]
        print("failures:")
        for r in bad[:10]:
            print(f"  {r['decoy_chembl_id']}: {r['status']} {r['note']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
