# ehirta-raas

Multi-target in silico interrogation of *Euphorbia hirta* constituents against
the renin-angiotensin-aldosterone system.

This is Project 2 of the research programme. It takes the question the
dissertation raised and could not answer. That experiment measured CK-MB
activity in heart, brain and serum of angiotensin II-induced hypertensive
Wistar rats, and found a dose-ordered reduction with an ethanol extract of
*E. hirta*. It could not say which constituent acted on which node of the
pathway, because an extract is a mixture and a whole-animal endpoint is a
sum. This repository asks the mechanistic question directly: of the compounds
reported from this plant, which ones plausibly engage which RAAS target.

Nothing here substitutes for the bench. Docking generates ranked hypotheses,
not binding affinities, and the output of this project is a hypothesis set
with its confidence honestly stated.

## Status

Inputs are prepared and checked. No docking has been run yet.

| Component | State |
|---|---|
| Target set, verified against RCSB | done, see `config/targets.csv` |
| Grid boxes, computed from co-crystal ligands | done, all 5 reproduce |
| Constituent set builder | done, see `scripts/02_build_constituent_set.py` |
| PubChem structure resolution | done, **96 distinct structures** |
| Ligand 3D preparation | done, **96/96 built**, 0 failures |
| Ligand PDBQT conversion | done, **96/96 pass all checks** |
| Receptor preparation | done, **5/5**, cofactors verified present |
| Redocking validation | done, **3 of 5 targets pass**, see below |
| Docking runs | not started |
| Decoy enrichment | not started |
| ADMET | not started |

### Redocking validation, 23 December 2026

Three seeds per target at exhaustiveness 32. RMSD computed in place, without
superposition, with symmetry taken into account.

| Target | Metal | Ligand to metal | Top pose | Verdict |
|---|---|---|---|---|
| at1r | none | n/a | **0.36 A** | pass |
| renin | none | n/a | **1.26 A** | pass |
| cyp11b2 | heme | C at 4.02 A from Fe | **0.43 A** | pass |
| ace | Zn | O at 2.14 A from Zn | 7.99 A | **fail** |
| ace2 | Zn | O at 2.04 A from Zn | 8.46 A | **fail** |

The discriminator is not whether a target has a metal, but whether its
control ligand coordinates one. ACE and ACE2 are excluded from docking
(`include_in_docking=no` in `config/targets.csv`) and kept in the record as a
reported negative result. CYP11B2 passes, but with a substrate as its
control, so it validates cavity binding and not iron coordination.

Nothing above is a result. Preparing inputs correctly is a precondition for
docking, not evidence of anything; section 7 of the protocol says what this
project will and will not be able to claim.

## Targets

Five nodes of the pathway. Every entry below was verified against the RCSB
Data API on 2026-12-22 (UTC; see `data/provenance.jsonl` for exact pull
times), not taken from a review article.

| Target | PDB | Resolution | Co-crystal ligand | Redock control |
|---|---|---|---|---|
| ACE (C-domain) | 1O86 | 2.00 Å | lisinopril (LPR) | yes |
| AT1 receptor | 4YAY | 2.90 Å | ZD7155 (ZD7) | yes |
| Renin | 2V0Z | 2.20 Å | aliskiren (C41) | yes |
| ACE2 | 1R4L | 3.00 Å | MLN-4760 (XX5) | yes |
| Aldosterone synthase (CYP11B2) | 4DVQ | 2.49 Å | deoxycorticosterone (1CA) | partial |

Three of these carry preparation traps that silently corrupt a docking run if
missed. They are recorded in the `notes` column of `config/targets.csv` and
explained in `docs/protocol.md`. In short: 4YAY contains a BRIL fusion that
must be deleted, 2V0Z has two ligand copies and 4DVQ has twelve, and CYP11B2
scoring is unreliable because Vina does not model heme iron coordination.

## Constituent set

Built from the WAPhytoChem interim tables rather than pulled again, so the
provenance chain runs back to the same Duke's and LOTUS releases Project 1
used.

- Dr. Duke's: 60 constituent assertions for *E. hirta*, 59 distinct names,
  53 after removing proximate-composition entries (FAT, GUM, PROTEIN, RESIN,
  WATER, CAOUTCHOUC).
- LOTUS frozen release 2026-04-13: 134 referenced structure-organism rows,
  87 distinct InChIKeys, drawn from 38 distinct reference DOIs.

Duke's supplies names and must be resolved to structures through PubChem.
LOTUS supplies InChIKeys directly and is reference-backed.

After resolution and deduplication on the InChIKey skeleton: **96 distinct
structures**, of which only **17 appear in both sources**. 21 are Duke's
only, 58 are LOTUS only, and 17 identifiers did not resolve at all. Neither
database holds more than a fraction of the published phytochemistry of this
species, which is itself a reportable result and a direct argument for the
Project 1 atlas.

Fourteen structures carry more than 10 rotatable bonds and are flagged, not
excluded: Vina's accuracy degrades in that range and their scores should not
be read beside rigid compounds as equals.

## Licences

| Source | Licence |
|---|---|
| RCSB PDB coordinates | CC0 1.0 |
| Dr. Duke's (via WAPhytoChem) | Public domain, US Government work |
| LOTUS frozen release | CC0 1.0 |
| PubChem | free to use and redistribute |
| ChEMBL (reference actives) | CC BY-SA 3.0, share-alike carries forward |

NPASS is deliberately not used here. It is CC BY-NC, and a noncommercial
restriction on this project would propagate into anything downstream of it.

## Reproducing

```
python scripts/01_fetch_receptors.py
python scripts/02_build_constituent_set.py
python scripts/03_verify_boxes.py
python scripts/04_resolve_structures.py
```

Each writes to `data/` and appends to `data/provenance.jsonl` at the time of
the pull. Script 03 is a check and writes nothing: it recomputes every
docking box from the deposited coordinates and fails if any disagrees with
`config/targets.csv`.

Script 04 caches every PubChem response under `data/raw/pubchem/`, so a
re-run costs no requests and the resolution reproduces offline. It sleeps
0.25 s between requests to stay inside PubChem's five-per-second limit; do
not lower that.

## Environment

Scripts 01 to 04 run on a bare Python 3.14 and need no third-party packages.
Script 05 needs RDKit and must be run with the project virtual environment:

```
..\.venv\Scripts\python.exe scripts\05_prepare_ligands.py
```

**Resolved on 2026-12-23: the project now runs under WSL2/Ubuntu.** RDKit,
Meeko, Open Babel and AutoDock Vina 1.2.7 are installed there by
`scripts/00_setup_wsl.sh`. Scripts 05 and 06 are run from WSL:

```
wsl
cd "/mnt/c/Users/preva/OneDrive/Documents/Prevail's Folder/research/ehirta-raas"
source ~/.venvs/ehirta/bin/activate
python scripts/05_prepare_ligands.py
```

Scripts 01, 02, 03, 04 and 07 need no third-party packages and still run on
Windows. The Windows blocker below is recorded because it is the reason the
Linux environment exists, and it has not gone away on the Windows side.

**Windows blocker.** On this machine RDKit imports fail:

```
ImportError: DLL load failed while importing rdBase:
An Application Control policy has blocked this file.
```

The virtual environment itself is fine. numpy, pandas, PIL, requests and
certifi all import; only RDKit's native DLLs are blocked. The cause is
confirmed, not guessed: `HKLM:\SYSTEM\CurrentControlSet\Control\CI\Policy`
reports `VerifiedAndReputablePolicyState = 1`, which is **Smart App Control
in enforcement mode**. RDKit ships unsigned binaries with hashed filenames
(`RDKitAlignment-daab898b….dll` and some seventy others), which Smart App
Control has no reputation record for and therefore refuses to load.

Script 05 is written and compiles, but has not been run, and no ligand files
exist yet.

Four ways round it, best first:

1. **Run the ligand and docking steps on any Linux environment that needs no
   admin rights.** The inputs are a 96-row CSV and five PDB files; the whole
   project fits in a free hosted notebook, and `pip install rdkit` plus
   `apt install openbabel autodock-vina` just works there. This unblocks the
   work today without touching the machine. Bring the SDF and manifest back
   and carry on locally.
2. **Install WSL2.** The better long-term answer, since every later script
   needs Open Babel and Vina too.

   **Status on this machine: installed, awaiting a reboot.** `wsl --install`
   was run elevated on 2026-12-23 and succeeded. `wsl --status` now reports
   `Default Version: 2`, and a Component Based Servicing reboot flag is set.

   Until the machine restarts, `wsl` reports *"WSL2 is unable to start since
   virtualization is not enabled on this machine"*. That message is
   misleading here: the VirtualMachinePlatform feature is enabled but not yet
   active. `HypervisorPresent` already reads `True`. The CPU is a 13th-gen
   Intel i3-1315U, which supports VT-x. `VirtualizationFirmwareEnabled`
   reading `False` is the usual reporting artefact of a hypervisor already
   being loaded, not evidence that VT-x is off in firmware.

   So: **reboot first.** Only if the same message survives a reboot is it
   worth entering UEFI to check that Intel VT-x is enabled.

   Afterwards, `scripts/00_setup_wsl.sh` does the rest in one command:
   Python, RDKit, Open Babel and AutoDock Vina, with a self-test that embeds
   and minimises a molecule before declaring success.

   ```
   cd "/mnt/c/Users/preva/OneDrive/Documents/Prevail's Folder/research/ehirta-raas"
   bash scripts/00_setup_wsl.sh
   ```
3. **conda-forge RDKit.** Worth a try but do not expect much: conda-forge
   binaries are also unsigned, and Smart App Control objects to unsigned
   binaries rather than to pip specifically.
4. **Turn Smart App Control off.** Windows Security › App & browser control ›
   Smart App Control settings. Understand the trade before doing it: it is a
   real security control, and once switched off it **cannot be switched back
   on without reinstalling Windows**. That is a one-way door, and it is your
   decision, not a step this project should assume. Treat it as the last
   option, not the first.

Nothing downstream of script 04 can run until one of these is in place.

If `.venv` ever fails with `failed to locate pyvenv.cfg`, that file has gone
missing from `research/.venv/` — a known OneDrive sync behaviour. It is three
lines and is reproduced in `docs/protocol.md`.

## Repository layout

```
config/targets.csv       verified target metadata and grid boxes
docs/protocol.md         preparation, docking and validation protocol
scripts/                 numbered, run in order
data/raw/                downloaded coordinates, not version controlled
data/interim/            derived tables, not version controlled
data/provenance.jsonl    append-only record of every pull and write
```
