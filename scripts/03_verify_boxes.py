"""Re-derive each docking box from the downloaded coordinates and check it
against config/targets.csv.

The box centres in the config were computed from the co-crystal ligand of each
structure. This script recomputes them from scratch so the numbers are
reproducible rather than trusted, and fails loudly on any disagreement.

It also reports how many copies of the ligand are present, because a centroid
pooled across copies is the failure this check exists to catch.

Usage: python scripts/03_verify_boxes.py [--tolerance 0.05]
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
TARGETS = REPO / "config" / "targets.csv"
RAW = REPO / "data" / "raw" / "pdb"

PAD = 10.0
FLOOR = 22.0


def ligand_atoms(pdb_path: Path, resname: str) -> dict[str, list[tuple[float, float, float]]]:
    """Heavy atoms of `resname`, grouped by chain."""
    by_chain: dict[str, list[tuple[float, float, float]]] = {}
    with pdb_path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("HETATM"):
                continue
            if line[17:20].strip() != resname:
                continue
            if line[76:78].strip() == "H":
                continue
            by_chain.setdefault(line[21], []).append(
                (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            )
    return by_chain


def box_for(coords: list[tuple[float, float, float]]) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    n = len(coords)
    centre = tuple(sum(c[i] for c in coords) / n for i in range(3))
    extent = tuple(max(c[i] for c in coords) - min(c[i] for c in coords) for i in range(3))
    size = tuple(max(FLOOR, round(e + PAD, 1)) for e in extent)
    return centre, size  # type: ignore[return-value]


def main(argv: list[str]) -> int:
    tol = 0.05
    if "--tolerance" in argv:
        tol = float(argv[argv.index("--tolerance") + 1])

    with TARGETS.open(newline="", encoding="utf-8") as fh:
        targets = list(csv.DictReader(fh))

    failures = 0
    for t in targets:
        pdb_id = t["pdb_id"].strip().upper()
        lig = t["cocrystal_ligand"].strip()
        want_chain = t["use_chain"].strip()
        path = RAW / f"{pdb_id}.pdb"

        if not path.exists():
            print(f"{pdb_id}: coordinates missing; run 01_fetch_receptors.py first")
            failures += 1
            continue

        by_chain = ligand_atoms(path, lig)
        if not by_chain:
            print(f"{pdb_id}: ligand {lig} not found in coordinates")
            failures += 1
            continue

        copies = sorted(by_chain)
        if want_chain not in by_chain:
            print(f"{pdb_id}: configured chain {want_chain} has no {lig}; present in {copies}")
            failures += 1
            continue

        centre, size = box_for(by_chain[want_chain])
        cfg_centre = (float(t["center_x"]), float(t["center_y"]), float(t["center_z"]))
        cfg_size = (float(t["size_x"]), float(t["size_y"]), float(t["size_z"]))

        ok = all(abs(a - b) <= tol for a, b in zip(centre, cfg_centre)) and \
             all(abs(a - b) <= tol for a, b in zip(size, cfg_size))

        flag = "OK " if ok else "MISMATCH"
        note = f"{len(copies)} copy(ies) in chains {','.join(copies)}"
        if len(copies) > 1:
            note += "  <- pooled centroid would be wrong"
        print(f"{flag} {pdb_id} {lig:>4}  chain {want_chain}  {note}")
        print(f"     computed centre ({centre[0]:.2f}, {centre[1]:.2f}, {centre[2]:.2f})"
              f"  size ({size[0]:.1f}, {size[1]:.1f}, {size[2]:.1f})")
        if not ok:
            print(f"     config   centre ({cfg_centre[0]:.2f}, {cfg_centre[1]:.2f}, {cfg_centre[2]:.2f})"
                  f"  size ({cfg_size[0]:.1f}, {cfg_size[1]:.1f}, {cfg_size[2]:.1f})")
            failures += 1

    print()
    if failures:
        print(f"{failures} target(s) failed verification")
        return 1
    print(f"all {len(targets)} boxes reproduce from the deposited coordinates")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
