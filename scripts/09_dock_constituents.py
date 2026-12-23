"""Production docking: the constituent set against every validated target.

Input : data/interim/ligands_pdbqt/*.pdbqt            (script 06)
        data/interim/receptors/<target>_receptor.pdbqt (script 07)
        data/interim/redock_validation.csv             (script 08)
        config/targets.csv
Output: data/interim/docking/<target>/<skeleton>_seed<N>.pdbqt
        data/interim/docking_results.csv

Two gates stand in front of this script, and both are checked here rather
than trusted.

A target is docked only if `include_in_docking` is `yes` in
`config/targets.csv` AND its verdict in `redock_validation.csv` is `pass`.
The second condition is not redundant. The configuration records a decision a
person made; the validation file records what the method actually did. If
those two ever disagree, the disagreement is a mistake worth stopping for,
not something to resolve silently in favour of either one.

**Results are written after every ligand, not at the end.** A full run is
hundreds of docking calculations over many hours, and a process that holds
everything in memory until the final line is a process that loses a night's
work to one crash, one full disk or one closed laptop. Each completed ligand
is appended immediately, and a rerun skips what the file already contains, so
the work is resumable and interruption costs at most one ligand.

**Three seeds per pair, and the spread is reported, not hidden.** Vina's
search is stochastic. A single score is a sample, not a measurement. Where
three seeds agree to within a few tenths of a kcal/mol the number means
something; where they disagree by more than `CONVERGENCE_TOLERANCE` the
search has not converged on that ligand and the mean is reported with the
pair flagged as unconverged. Such a pair must not be ranked against converged
ones as though the numbers were equivalent.

What this script does NOT do: it computes no enrichment. ROC AUC, BEDROC and
EF1% require known actives and property-matched decoys, which do not exist in
this repository yet; they are the job of later scripts, and until they exist
there is no evidence that any target can separate actives from decoys at all.
A ranking produced here is therefore a ranking, not a claim of activity.

Usage:
  python scripts/09_dock_constituents.py [--target KEY] [--seeds N]
                                         [--exhaustiveness N] [--cpu N]
                                         [--limit N] [--dry-run]
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import datetime as dt
import json
import shutil
import statistics
import subprocess
import sys
import threading
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
TARGETS = REPO / "config" / "targets.csv"
RECEPTORS = REPO / "data" / "interim" / "receptors"
LIGANDS = REPO / "data" / "interim" / "ligands_pdbqt"
PDBQT_MANIFEST = REPO / "data" / "interim" / "pdbqt_manifest.csv"
RESOLVED = REPO / "data" / "interim" / "constituent_set_resolved.csv"
VALIDATION = REPO / "data" / "interim" / "redock_validation.csv"
DOCKING = REPO / "data" / "interim" / "docking"
OUT_CSV = REPO / "data" / "interim" / "docking_results.csv"
PROVENANCE = REPO / "data" / "provenance.jsonl"

# Protocol section 4: exhaustiveness 32, nine modes, three seeds.
EXHAUSTIVENESS = 32
NUM_MODES = 9
SEEDS = 3
BASE_SEED = 61453

# Protocol section 4: a pair whose top score varies by more than this across
# seeds has not converged and is reported as such.
CONVERGENCE_TOLERANCE = 1.0

# A ligand that exhausts memory is recorded and then skipped for the rest of
# the run, including on every later target.
#
# Measured on this machine (WSL, 3.7 GB) with the largest ligand in the set,
# a 135-heavy-atom ellagitannin of 49 torsions: peak RSS was 3.48 GB on two
# threads and 3.50 GB on one, and both were killed. Reducing the thread count
# does not help, because the memory belongs to the search tree over the
# ligand's torsions rather than to the parallel searches. An earlier version
# of this script retried on fewer threads for exactly that mistaken reason;
# the retry was removed once measured.
#
# No torsion threshold is hardcoded. The script attempts each ligand once,
# and a ligand is set aside only after this machine has actually failed to
# dock it, so the limit recorded is a measurement rather than a guess.

# Protocol section 5.4. Fatty acids are in almost every plant extract ever
# assayed. If they rank among the top hits, that is evidence of a scoring
# artefact favouring greasy flexible molecules, not of antihypertensive
# activity. Matched on molecular formula, which is unambiguous, rather than
# on name, which is not.
FATTY_ACID_FORMULAE = {
    "C16H32O2": "palmitic acid",
    "C18H34O2": "oleic acid",
    "C18H32O2": "linoleic acid",
    "C18H30O2": "linolenic acid",
    "C18H36O2": "stearic acid",
    "C14H28O2": "myristic acid",
}

FIELDS = [
    "target_key", "inchikey_skeleton", "label", "stage", "exhaustiveness",
    "seeds", "molecular_formula", "molecular_weight", "rotatable_bonds",
    "net_charge",
    "seed_scores", "affinity_mean", "affinity_sd", "affinity_best",
    "affinity_spread", "converged", "status", "note",
]


def need(binary: str, hint: str) -> str:
    found = shutil.which(binary)
    if not found:
        print(f"{binary} not found on PATH. {hint}", file=sys.stderr)
        raise SystemExit(2)
    return found


def load_targets() -> list[dict]:
    """Targets that pass BOTH gates, with the disagreement case fatal."""
    rows = list(csv.DictReader(TARGETS.open(newline="", encoding="utf-8")))

    verdicts: dict[str, str] = {}
    if VALIDATION.exists():
        for r in csv.DictReader(VALIDATION.open(newline="", encoding="utf-8")):
            verdicts[r["target_key"]] = r.get("verdict", "")
    else:
        print("redock_validation.csv not found. Run script 08 first: docking "
              "before validation produces numbers nobody can interpret.",
              file=sys.stderr)
        raise SystemExit(2)

    selected, conflicts = [], []
    for r in rows:
        included = r.get("include_in_docking", "yes").strip().lower() == "yes"
        passed = verdicts.get(r["target_key"], "") == "pass"
        if included and passed:
            selected.append(r)
        elif included and not passed:
            conflicts.append(
                f"  {r['target_key']}: config says include, validation says "
                f"'{verdicts.get(r['target_key']) or 'not tested'}'")

    if conflicts:
        print("Configuration and validation disagree:", file=sys.stderr)
        print("\n".join(conflicts), file=sys.stderr)
        print("\nRefusing to dock. Either the target was validated and the "
              "record is stale, or it was not and the config is wrong. Fix "
              "whichever is untrue rather than letting this script choose.",
              file=sys.stderr)
        raise SystemExit(2)

    return selected


def load_ligands() -> list[dict]:
    """Prepared ligands joined to their physicochemical properties."""
    props = {r["inchikey_skeleton"]: r
             for r in csv.DictReader(RESOLVED.open(newline="", encoding="utf-8"))}

    ligands, rejected = [], []
    for r in csv.DictReader(PDBQT_MANIFEST.open(newline="", encoding="utf-8")):
        # Gate on script 06's own verification column, not on a status string.
        # checks_failed is empty only when heavy-atom parity, the single ROOT
        # record, TORSDOF and net charge all passed there, which is the real
        # criterion; `status` is free text and an earlier version of this
        # script compared it to a value script 06 never writes, silently
        # discarding all 96 ligands and reporting "nothing to do".
        if (r.get("checks_failed") or "").strip():
            rejected.append(f"{r['inchikey_skeleton']}: {r['checks_failed']}")
            continue
        if not r.get("pdbqt_path"):
            rejected.append(f"{r['inchikey_skeleton']}: no pdbqt_path")
            continue
        path = Path(r["pdbqt_path"])
        if not path.is_absolute():
            path = REPO / path
        if not path.exists():
            path = LIGANDS / f"{r['inchikey_skeleton']}.pdbqt"
        if not path.exists():
            rejected.append(f"{r['inchikey_skeleton']}: file missing")
            continue
        p = props.get(r["inchikey_skeleton"], {})
        names = (p.get("duke_names") or "").split(";")
        label = (names[0].strip().lower() if names and names[0].strip()
                 else r["inchikey_skeleton"])
        ligands.append({
            "inchikey_skeleton": r["inchikey_skeleton"],
            "path": path,
            "label": label,
            "molecular_formula": p.get("molecular_formula", ""),
            "molecular_weight": p.get("molecular_weight", ""),
            "rotatable_bonds": p.get("rotatable_bonds", ""),
            "net_charge": r.get("net_charge_pdbqt", ""),
            "torsdof": r.get("torsdof", ""),
            "heavy": r.get("sdf_heavy_atoms", ""),
        })
    ligands.sort(key=lambda x: x["inchikey_skeleton"])

    # Zero usable ligands is a broken pipeline, not an empty workload. Saying
    # "nothing to do" here would let a join bug look like a finished run.
    if not ligands:
        print("No usable ligands in pdbqt_manifest.csv.", file=sys.stderr)
        for line in rejected[:10]:
            print(f"  {line}", file=sys.stderr)
        print(f"  ({len(rejected)} rejected in total)", file=sys.stderr)
        print("Script 06 must have produced verified PDBQT files before this "
              "script can run.", file=sys.stderr)
        raise SystemExit(2)
    if rejected:
        print(f"note: {len(rejected)} ligand(s) skipped as unverified")
    return ligands


def run_vina(vina: str, target: dict, ligand: Path, out: Path, seed: int,
             exhaustiveness: int, cpu: int) -> tuple[list[float], str]:
    """Return every mode's affinity, best first. Empty list means failure."""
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
        "--seed", str(seed), "--cpu", str(cpu),
        "--out", str(out),
    ]
    try:
        proc = subprocess.run(cmd, capture_output=True, timeout=7200)
    except subprocess.TimeoutExpired:
        return [], "vina exceeded the two hour timeout"
    if proc.returncode == -9:
        # Killed by a signal, not a Vina error: on Linux this is the OOM
        # killer almost every time, and it is recoverable with fewer threads.
        return [], "KILLED"
    if proc.returncode != 0 or not out.exists():
        err = proc.stderr.decode(errors="replace").strip().splitlines()
        return [], (err[-1] if err else f"vina returned {proc.returncode}")[:160]

    scores = []
    for line in out.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("REMARK VINA RESULT"):
            try:
                scores.append(float(line.split()[3]))
            except (ValueError, IndexError):
                pass
    if not scores:
        return [], "vina wrote an output file with no VINA RESULT records"
    return scores, ""


def dock_seed(vina: str, target: dict, lig: dict, out: Path, seed: int,
              exhaustiveness: int, cpu: int) -> tuple[list[float], str]:
    """One seed, one attempt. A memory kill is reported as what it is."""
    modes, err = run_vina(vina, target, lig["path"], out, seed,
                          exhaustiveness, cpu)
    if err == "KILLED":
        return [], (f"out of memory ({lig.get('torsdof', '?')} torsions, "
                    f"{lig.get('heavy', '?')} heavy atoms)")
    return modes, err


def compact(path: Path) -> None:
    """Keep only the latest row per pair.

    A failed pair is retried on the next run, which appends a second row for
    it. Without this the results file would accumulate both the failure and
    the success, and every count taken from it would be wrong.
    """
    if not path.exists() or path.stat().st_size == 0:
        return
    with path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    latest: dict[tuple[str, str], dict] = {}
    for r in rows:
        latest[(r["target_key"], r["inchikey_skeleton"])] = r
    if len(latest) == len(rows):
        return
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        w.writeheader()
        w.writerows(latest.values())
    print(f"note: collapsed {len(rows)} rows to {len(latest)} (retried pairs)")


def already_done(path: Path) -> set[tuple[str, str]]:
    """Pairs the results file already holds, so a rerun resumes."""
    done = set()
    if path.exists():
        with path.open(newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if r.get("status") == "ok":
                    done.add((r["target_key"], r["inchikey_skeleton"]))
    return done


def append_row(path: Path, row: dict) -> None:
    """Append one result immediately. The header is written once."""
    new = not path.exists() or path.stat().st_size == 0
    with path.open("a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        if new:
            w.writeheader()
        w.writerow(row)
        fh.flush()


def report_fatty_acids(rows: list[dict], target_key: str) -> None:
    """Protocol 5.4: say where the fatty acids landed, every time."""
    scored = [r for r in rows
              if r["target_key"] == target_key and r["status"] == "ok"
              and r["affinity_mean"] not in ("", None)]
    if not scored:
        return
    scored.sort(key=lambda r: float(r["affinity_mean"]))
    total = len(scored)
    hits = [(i + 1, r) for i, r in enumerate(scored)
            if r["molecular_formula"] in FATTY_ACID_FORMULAE]
    if not hits:
        print("      negative control: no fatty acid in the scored set")
        return
    print(f"      negative control, rank of each fatty acid out of {total}:")
    for rank, r in hits:
        name = FATTY_ACID_FORMULAE[r["molecular_formula"]]
        pct = 100.0 * rank / total
        flag = "  <-- TOP DECILE, treat the ranking as suspect" if pct <= 10 else ""
        print(f"        {name:<16} rank {rank:>3} ({pct:4.1f}%)  "
              f"{float(r['affinity_mean']):6.2f} kcal/mol{flag}")


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--target")
    ap.add_argument("--seeds", type=int, default=SEEDS)
    ap.add_argument("--exhaustiveness", type=int, default=EXHAUSTIVENESS)
    ap.add_argument("--cpu", type=int, default=0, help="0 lets Vina decide")
    ap.add_argument("--workers", type=int, default=1, metavar="N",
                    help=("dock N ligands at once. Vina's speedup from extra "
                          "threads within one docking is sublinear, so N "
                          "workers on 8/N threads each usually finishes a "
                          "batch sooner than one docking using all 8."))
    ap.add_argument("--limit", type=int, help="dock only the first N ligands")
    ap.add_argument("--refine-top", type=int, metavar="N",
                    help=("re-dock the N best-scoring ligands per target at "
                          "the current settings, replacing their rows"))
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args(argv)

    targets = load_targets()
    if args.target:
        targets = [t for t in targets if t["target_key"] == args.target]
        if not targets:
            print(f"{args.target} is not a validated, included target.",
                  file=sys.stderr)
            return 2

    ligands = load_ligands()
    if args.limit:
        ligands = ligands[:args.limit]

    compact(OUT_CSV)
    # A run at the protocol's settings (section 4) is a result; anything
    # cheaper is a screen, and the distinction is recorded per row so that a
    # fast first pass can never be reported as though it were the real one.
    stage = ("protocol" if (args.exhaustiveness >= EXHAUSTIVENESS
                            and args.seeds >= SEEDS) else "screen")

    compact(OUT_CSV)
    done = already_done(OUT_CSV)

    if args.refine_top:
        # Re-dock the best of a screen at full settings. Only rows that are
        # not already at protocol stage are eligible, so refining twice is a
        # no-op rather than a repeat of hours of work.
        keep = set()
        with OUT_CSV.open(newline="", encoding="utf-8") as fh:
            prior = list(csv.DictReader(fh))
        for t in targets:
            scored = [r for r in prior
                      if r["target_key"] == t["target_key"]
                      and r["status"] == "ok"
                      and r.get("stage") != "protocol"
                      and r["affinity_mean"]]
            scored.sort(key=lambda r: float(r["affinity_mean"]))
            for r in scored[:args.refine_top]:
                keep.add((r["target_key"], r["inchikey_skeleton"]))
        if not keep:
            print("Nothing to refine: no screened rows below protocol stage.")
            return 0
        done = done - keep
        print(f"refining          : {len(keep)} pair(s) at exhaustiveness "
              f"{args.exhaustiveness}, {args.seeds} seeds")

    pairs = [(t, l) for t in targets for l in ligands
             if (t["target_key"], l["inchikey_skeleton"]) not in done]

    print(f"targets        : {', '.join(t['target_key'] for t in targets)}")
    print(f"ligands        : {len(ligands)} prepared")
    print(f"seeds          : {args.seeds} at exhaustiveness {args.exhaustiveness}")
    print(f"already done   : {len(done)} pairs")
    print(f"to run         : {len(pairs)} pairs, "
          f"{len(pairs) * args.seeds} docking calculations")
    print()

    if args.dry_run:
        print("Dry run. Nothing docked.")
        return 0
    if not pairs:
        print("Nothing left to do. Delete rows from docking_results.csv to redo.")
        return 0

    vina = need("vina", "Install AutoDock Vina (scripts/00_setup_wsl.sh).")
    started = time.time()
    completed = 0
    memory_limited: dict[str, str] = {}
    lock = threading.Lock()
    # Divide the cores among the workers rather than oversubscribing them:
    # more runnable threads than cores makes every docking slower without
    # finishing any of them sooner.
    cpu_each = args.cpu if args.cpu else max(1, 8 // max(args.workers, 1))

    for target in targets:
        key = target["target_key"]
        outdir = DOCKING / key
        outdir.mkdir(parents=True, exist_ok=True)
        todo = [l for l in ligands
                if (key, l["inchikey_skeleton"]) not in done]
        if not todo:
            continue
        print(f"{'#' * 16} {key} ({len(todo)} ligands, "
              f"{args.workers} worker(s) x {cpu_each} thread(s)) {'#' * 16}")

        def dock_one(lig: dict) -> dict:
            """All seeds for one ligand. Safe to run concurrently: every
            path it writes is keyed by ligand and seed, and the only shared
            state is guarded below."""
            base = {
                "target_key": key,
                "inchikey_skeleton": lig["inchikey_skeleton"],
                "label": lig["label"],
                "molecular_formula": lig["molecular_formula"],
                "molecular_weight": lig["molecular_weight"],
                "rotatable_bonds": lig["rotatable_bonds"],
                "net_charge": lig["net_charge"],
                "stage": stage,
                "exhaustiveness": args.exhaustiveness,
                "seeds": args.seeds,
            }
            with lock:
                known = memory_limited.get(lig["inchikey_skeleton"])
            if known:
                return {**base, "seed_scores": "", "affinity_mean": "",
                        "affinity_sd": "", "affinity_best": "",
                        "affinity_spread": "", "converged": "",
                        "status": "memory_limit", "note": known}

            scores, errors = [], []
            for n in range(args.seeds):
                seed = BASE_SEED + n
                out = outdir / f"{lig['inchikey_skeleton']}_seed{seed}.pdbqt"
                modes, err = dock_seed(vina, target, lig, out, seed,
                                       args.exhaustiveness, cpu_each)
                if err:
                    errors.append(f"seed {seed}: {err}")
                    if err.startswith("out of memory"):
                        with lock:
                            memory_limited[lig["inchikey_skeleton"]] = err
                        break
                else:
                    scores.append(modes[0])

            if scores:
                spread = max(scores) - min(scores)
                return {**base,
                        "seed_scores": "; ".join(f"{s:.2f}" for s in scores),
                        "affinity_mean": f"{statistics.fmean(scores):.3f}",
                        "affinity_sd": (f"{statistics.stdev(scores):.3f}"
                                        if len(scores) > 1 else ""),
                        "affinity_best": f"{min(scores):.2f}",
                        "affinity_spread": f"{spread:.2f}",
                        "converged": ("yes" if spread <= CONVERGENCE_TOLERANCE
                                      else "no"),
                        "status": "ok" if len(scores) == args.seeds else "partial",
                        "note": "; ".join(errors)[:300]}
            return {**base, "seed_scores": "", "affinity_mean": "",
                    "affinity_sd": "", "affinity_best": "",
                    "affinity_spread": "", "converged": "",
                    "status": ("memory_limit"
                               if lig["inchikey_skeleton"] in memory_limited
                               else "error"),
                    "note": "; ".join(errors)[:300]}

        with cf.ThreadPoolExecutor(max_workers=args.workers) as pool:
            for row in pool.map(dock_one, todo):
                # One writer at a time: concurrent appends to the same file
                # would interleave partial lines and corrupt the record.
                with lock:
                    append_row(OUT_CSV, row)
                    completed += 1
                    if row["status"] in ("ok", "partial"):
                        mark = ("" if row["converged"] != "no"
                                else "  UNCONVERGED")
                        done_n, total_n = completed, len(pairs)
                        rate = (time.time() - started) / max(done_n, 1)
                        eta = (total_n - done_n) * rate / 60
                        print(f"   [{done_n:>3}/{total_n}] "
                              f"{row['label'][:30]:<31} "
                              f"{float(row['affinity_mean']):7.2f} kcal/mol"
                              f"{mark}   eta {eta:.0f} min")
                    else:
                        print(f"   {row['label'][:30]:<31} NOT DOCKED: "
                              f"{row['note'][:52]}")

        print()

    elapsed = time.time() - started
    rows = list(csv.DictReader(OUT_CSV.open(newline="", encoding="utf-8")))
    ok = [r for r in rows if r["status"] == "ok"]
    unconverged = [r for r in ok if r["converged"] == "no"]

    print("-" * 62)
    print(f"docked this run   : {completed} pairs in {elapsed / 60:.1f} min")
    print(f"results file holds: {len(rows)} rows, {len(ok)} complete")
    print(f"unconverged       : {len(unconverged)} "
          f"(seed spread > {CONVERGENCE_TOLERANCE} kcal/mol)")
    mem = [r for r in rows if r["status"] == "memory_limit"]
    print(f"errors            : {sum(1 for r in rows if r['status'] == 'error')}")
    print(f"beyond this machine: {len(mem)} pair(s), "
          f"{len({r['inchikey_skeleton'] for r in mem})} distinct ligand(s)")
    print()
    for t in targets:
        print(f"  {t['target_key']}:")
        report_fatty_acids(rows, t["target_key"])
    print()
    screened = [r for r in rows if r.get("stage") == "screen"
                and r["status"] == "ok"]
    if screened:
        print(f"WARNING: {len(screened)} row(s) come from a SCREEN at reduced")
        print("settings, not from the protocol's exhaustiveness 32 and three")
        print("seeds. A screen ranks; it does not measure. Re-dock anything")
        print("you intend to report:  --refine-top N")
        print()
    print("No enrichment has been computed. Until known actives and")
    print("property-matched decoys are docked through this same pipeline,")
    print("there is no evidence that any of these targets can separate an")
    print("active from a decoy, and a rank here is a rank and nothing more.")

    with PROVENANCE.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps({
            "name": "docking_results",
            "kind": "derived",
            "written_utc": dt.datetime.now(dt.timezone.utc)
                             .strftime("%Y-%m-%dT%H:%M:%SZ"),
            "local_path": str(OUT_CSV),
            "rows": len(rows),
            "targets": [t["target_key"] for t in targets],
            "software": {"autodock_vina": "1.2.7"},
            "parameters": {
                "exhaustiveness": args.exhaustiveness,
                "num_modes": NUM_MODES,
                "seeds": args.seeds,
                "base_seed": BASE_SEED,
                "cpu": args.cpu,
                "convergence_tolerance_kcal": CONVERGENCE_TOLERANCE,
                "gates": ("include_in_docking=yes in config/targets.csv AND "
                          "verdict=pass in redock_validation.csv; a "
                          "disagreement between the two aborts the run"),
            },
            "not_computed": ("enrichment (ROC AUC, BEDROC alpha=20, EF1%); "
                             "requires actives and decoys that do not exist yet"),
        }) + "\n")

    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
