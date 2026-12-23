# Protocol

Written before any docking is run, so that the analysis choices are fixed in
advance rather than selected after seeing which ones give a satisfying answer.

---

## 1. Constituent set

### 1.1 Sources

Both sources come from the WAPhytoChem interim tables. Pulling them again
would introduce a second access date for the same underlying release and
break the provenance chain.

| Source | Rows for *E. hirta* | What it gives |
|---|---|---|
| Dr. Duke's `duke_constituents.csv` | 60 assertions, 59 distinct names | compound names, plant part, occasional ppm range |
| LOTUS frozen 2026-04-13 | 134 rows, 87 distinct InChIKeys | reference-backed structure-organism pairs, 38 DOIs |

### 1.2 Exclusions, decided in advance

Duke's mixes discrete compounds with proximate-composition and bulk-material
entries. These are not dockable ligands and are removed before structure
resolution: FAT, GUM, PROTEIN, RESIN, WATER, CAOUTCHOUC. Six names, leaving
53 candidates.

Further exclusions applied after structure resolution, each recorded with the
reason:

- **No resolvable structure.** Names that PubChem cannot resolve to a single
  compound. Duke's contains truncated and non-standard names
  (`12-DEOXYPHORBOL-13-PHENYLACETATE-16-O-ALPHA-METHYLETC.` is literally
  truncated in the source) and `CHLOROPHENOLIC-ACID` is not a specific
  compound. These are reported as unresolved, not quietly dropped.
- **Polymeric or indefinite.** TANNIC-ACID is a mixture of variable
  composition, not a single structure.
- **Not plausibly orally absorbed, flagged not removed.** Very long-chain
  alkanes and alcohols (HENTRIACONTANE, TRIACONTANE, MYRICYL-ALCOHOL,
  L-HEXACOSANOL, MELISSIC-ACID) are kept in the docking set but carried with
  an ADMET flag, because excluding them before the ADMET step would prejudge
  the result.
- **Synonym collapse.** Collapse happens on InChIKey after resolution, never
  on name. QUERCETIN and QUERCETOL duly collapsed onto REFJWTPEDVJJIY.
  FRIEDELIN and FRIEDALIN did not: FRIEDELIN resolves, FRIEDALIN has no
  PubChem record under that spelling, so it stands in the unresolved list
  rather than being quietly folded into its neighbour. Resolving it needs a
  human decision, which is the right place for that call.

### 1.3 Resolution

Run by `scripts/04_resolve_structures.py`. Duke's names resolve by PubChem
name lookup; LOTUS InChIKeys resolve directly. The union is deduplicated on
the first 14 characters of the InChIKey, the connectivity skeleton, with
stereoisomers retained together and their full keys listed.

The SMILES field requested is `SMILES`, which carries stereochemistry.
PubChem still accepts the older `CanonicalSMILES` on input but returns it
under the name `ConnectivitySMILES`, which is flat. Requesting the old name
and not reading the returned key would discard stereochemistry silently,
before 3D generation, and nothing downstream would reveal it.

Name lookup tries three conservative variants in order and records which one
matched: exact, lowercase, then hyphens as word separators. Anything matched
by the third is flagged `needs_manual_check`, because a looser match can land
on a related compound rather than the reported one. Qualifier-stripping is
deliberately not attempted: `PELARGONIN-3,5-DIGLUCOSIDE` would resolve if the
glycoside suffix were dropped, but to a different compound than the source
reported.

### 1.4 Result, as run on 2026-12-22

| Figure | Value |
|---|---|
| Distinct structures | **96** |
| In both sources | 17 |
| Duke's only | 21 |
| LOTUS only | 58 |
| Skeletons with more than one stereoisomer | 10 |
| More than 10 rotatable bonds, flagged | 14 |
| Matched by normalised name, confirm by hand | 3 |
| Unresolved | 17 (14 Duke's, 3 LOTUS) |

The overlap is the finding worth reporting. Only 17 of 96 structures appear
in both databases. Neither source is close to a complete record of the
published phytochemistry of this species, and anyone who had used either one
alone would have missed most of it.

The Duke's failure rate is the second finding: 14 of 53 candidate names, 26%,
have no PubChem record. The causes are visible in `unresolved.csv` and are
mostly data quality rather than chemistry. One name is truncated in the
source itself. `L-HEXACOSANOL` is almost certainly `1-hexacosanol` with a
digit read as a letter. `FRIEDALIN` is a misspelling of `FRIEDELIN`. These
are the raw material of the stretch preprint on reconciliation errors in open
phytochemical databases, and they should be logged as they are found rather
than reconstructed later.

---

## 2. Receptor preparation

### 2.1 Common steps

1. Download coordinates from RCSB (`scripts/01_fetch_receptors.py`).
2. Keep the single chain named in `config/targets.csv`. Delete all others.
3. Delete crystallographic waters, cryoprotectants, buffer components and
   glycans (NAG), and the co-crystal ligand, which is saved separately for
   redocking.
4. Retain catalytic cofactors: Zn for ACE and ACE2, heme for CYP11B2.
5. Add hydrogens at pH 7.4. Assign Gasteiger charges. Set Zn to +2 explicitly;
   several tools default it to zero, which removes the interaction that holds
   the inhibitor.
6. Save as rigid receptor PDBQT.

### 2.2 Per-target traps

**4YAY, AT1 receptor.** The deposited chain A is a fusion: residues 1002 to
1106 are soluble cytochrome b562 (BRIL, *E. coli*, UniProt P0ABE7), inserted
to aid crystallisation. They are not part of the human receptor (P30556) and
must be deleted. The receptor itself spans residues 12 to 317 with disordered
gaps at 173 to 176, 186 to 189 and 225 to 234. The gaps sit in loops away
from the orthosteric pocket and do not need modelling; state that they were
left unmodelled rather than silently ignoring them.

**2V0Z, renin.** Two copies of aliskiren, in chains C and O. The grid centre
in `config/targets.csv` is computed from chain C alone. A centroid pooled
across both copies lands between them, in solvent, and would produce a run
that looks complete and means nothing.

**4DVQ, CYP11B2.** Twelve copies in the asymmetric unit, chains A to L. Same
problem, twelve times worse: the pooled centroid is 116 × 69 × 154 Å from
corner to corner. Use chain A.

**4DVQ again, scoring.** AutoDock Vina does not model coordinate bonds to
heme iron. Azole inhibitors of CYP11B2 bind by coordinating that iron, which
is precisely the interaction Vina cannot score. Treat CYP11B2 output as
exploratory ranking only, say so in the manuscript, and do not report a
CYP11B2 binding energy next to an ACE binding energy as though they were
commensurable.

**1R4L, ACE2.** At 3.0 Å this is the lowest-resolution entry in the set. The
higher-resolution 1R42 (2.2 Å) is apo and open, giving no redocking control
and an active site in the wrong conformation for inhibitor binding. The
trade is deliberate: a redocking control on the correct conformation is worth
more than 0.8 Å of resolution. Record the reasoning.

---

## 3. Ligand preparation

Run by `scripts/05_prepare_ligands.py`, which stops at SDF. PDBQT conversion
is script 06, kept separate so a missing Open Babel cannot invalidate this
step.

1. Protonate at pH 7.4 **before** embedding, so the geometry is minimised in
   the charge state that will be docked.
2. Generate 3D coordinates from SMILES with RDKit ETKDGv3, one conformer per
   compound as the Vina starting point. Random seed fixed at `0xF00D` and
   recorded, so coordinates reproduce exactly. On embedding failure, one
   retry with random starting coordinates; macrocycles and heavily
   substituted polyphenols need it often enough to be worth the retry.
3. Minimise with MMFF94, falling back to UFF where MMFF has no parameters.
   Which force field was used is recorded per ligand, never averaged over.
4. Convert to PDBQT with Open Babel, preserving rotatable bond assignment.
5. Record rotatable bonds per ligand. Vina's accuracy falls off above roughly
   10; 14 structures in this set exceed it. Flag, do not exclude.

### 3.1 Protonation rules, and what they are not

This is rule-based, not pKa prediction, and the script records every change
it makes so the assumption stays visible in the output rather than buried in
the method.

- Carboxylic acids are deprotonated to carboxylate.
- Basic aliphatic amines are protonated. Amides, anilines and sulfonamides
  are excluded by the SMARTS pattern, and already-charged nitrogens are left
  alone, so the quaternary nitrogen of choline is untouched.
- **Phenols are left neutral.** Phenol pKa sits near 10, and the flavonoids
  and phenolic acids that dominate this set are neutral on their hydroxyls at
  7.4. This matters: quercetin, kaempferol, gallic and ellagic acid are among
  the compounds most likely to score well, and wrongly deprotonating their
  phenolic hydroxyls would change both their charge and their pose.

Any compound whose ionisation is genuinely ambiguous should be checked by
hand against a pKa prediction before its score is interpreted. The rules are
right for the bulk of this set; they are not right for everything in it.

### 3.2 Environment

Scripts 01 to 04 need no third-party packages. Script 05 needs RDKit and must
run under `research/.venv`.

RDKit is currently blocked on this machine by a Windows Application Control
policy, which stops `rdBase.dll` from loading. The virtual environment itself
is healthy. See the Environment section of the README for the routes round
it; running the ligand and docking steps under WSL2 is the recommended one,
since Vina and Open Babel are needed later and install cleanly there.

If the virtual environment reports `failed to locate pyvenv.cfg`, OneDrive
has dropped that file. Recreate `research/.venv/pyvenv.cfg`:

```
home = C:\Users\preva\AppData\Local\Programs\Python\Python314
include-system-site-packages = false
version = 3.14.10
```

---

### 3.3 Format conversion, and two silent failures

Run on 2026-12-23. Both problems below were found by checks, not by reading
output, and neither announced itself.

**Ligands are prepared with Meeko 0.9.0, not Open Babel.** Open Babel 3.1.1
with `--partialcharge gasteiger` writes partial charges that sum to zero
whatever the molecule's formal charge. Measured on chlorogenic acid,
deprotonated to -1 by the rules in 3.1:

| tool | charge sum | atom records |
|---|---|---|
| Open Babel 3.1.1, gasteiger | +0.002 | 42 |
| Meeko 0.9.0 | -0.999 | 30 |

Every one of the 18 ionisable ligands was neutralised. How much that matters
depends on the scoring function and it is worth being exact: the default Vina
function has no electrostatic term and never reads these charges, so that
error alone would not move a default-Vina score. `--scoring ad4` does read
them, and there it is real. The defect that applies either way is the atom
count: Meeko merges non-polar hydrogens, the AutoDock united-atom convention
the engine's atom typing assumes, and Open Babel does not.

**Receptors are converted without any charge model.** `--partialcharge
gasteiger` fails on metal centres: Open Babel exits 0, prints only an
unrelated bond-perception warning, and writes a zero-byte file. It did this
for ACE, ACE2 and CYP11B2, which is every receptor carrying a cofactor, while
the two without cofactors converted normally. The first version of script 07
reported all five as successes, because it checked the exit status and that
the output path existed, and an empty file satisfies both.

Dropping the charge model converts all atoms with the cofactor retained,
verified per target:

| target | atoms | cofactor in PDBQT |
|---|---|---|
| ace | 4661 | Zn 1 |
| at1r | 2256 | none expected |
| renin | 2597 | none expected |
| ace2 | 4854 | Zn 1 |
| cyp11b2 | 3801 | Fe 1 |

**This constrains the scoring function.** The receptors carry no partial
charges, which is sound for default Vina scoring and not sufficient for
`--scoring ad4`. Anything in section 4 that switches to AD4 requires the
receptors to be re-prepared with a tool that can charge a metalloprotein.
Open Babel's Gasteiger cannot.

### 3.4 Desalting and macrocycles

One structure of the 96, the anthocyanin QDVZZZBBPRFPDG, arrived as a
chloride salt: two fragments, net formal charge zero. Script 05 had embedded
it as two disconnected fragments, whose relative placement in 3D is arbitrary,
and Open Babel had written it as two ROOT records, which Vina cannot dock.
Meeko refused the file outright rather than writing something broken.

Script 05 now desalts before protonation and embedding, keeping the largest
fragment by heavy-atom count and recording what it removed (`[Cl-]` here).
The retained flavylium cation carries +1, which is the real species, so the
charged count rose from 17 to 18.

Twelve ligands are macrocyclic. Meeko breaks a ring bond so Vina can sample
ring conformations, adding `G0`/`G1` pseudo-atoms to hold the break closed and
retyping the carbons at the break as `CG`. The pseudo-atoms are not real
atoms: counting them made these twelve look as though Meeko had invented
atoms (139 against 135, and so on). With them excluded, heavy-atom parity is
exact for all 96. The pseudo-atom count is recorded per ligand in
`pdbqt_manifest.csv` as `macrocycle_pseudo_atoms`.

Final state: **96/96 ligands and 5/5 receptors pass every check**, 18 with
formal charge preserved, 12 macrocyclic.

## 4. Docking

AutoDock Vina. Exhaustiveness 32, not the default 8: the default is for
speed, and the run sizes here do not require that compromise. Nine modes
retained per ligand. Three independent runs per ligand-target pair with
different random seeds; report the mean and the spread of the top score.
A pair whose top score varies by more than 1 kcal/mol across seeds is not
converged and is reported as such.

Grid boxes as given in `config/targets.csv`, each centred on the co-crystal
ligand of its own structure. Boxes are ligand extent plus 10 Å, floored at
22 Å. They are deliberately pocket-focused rather than blind: the question is
whether these compounds engage the known orthosteric site, which is a
different and more answerable question than whether they bind anywhere.

---

## 5. Validation

Validation comes before results. If the redocking fails, the pipeline is
wrong and no amount of interesting output from it counts.

### 5.1 Redocking

Re-dock each co-crystal ligand into its own prepared receptor and measure
heavy-atom RMSD to the crystallographic pose.

- Below 2.0 Å: accepted.
- 2.0 to 3.0 Å: pocket found, pose uncertain. Report the number.
- Above 3.0 Å: preparation is wrong. Fix it before proceeding.

Four of five targets have a genuine control. CYP11B2's control is a substrate
rather than an inhibitor, so it tests the pocket but not inhibitor-like
binding.

### 5.2 Reference actives

Known actives for each target, drawn from ChEMBL with activity type and value
recorded: lisinopril, captopril and enalaprilat for ACE; losartan,
olmesartan and candesartan for AT1R; aliskiren for renin; MLN-4760 for ACE2;
fadrozole and LCI699 for CYP11B2.

Losartan matters more than the rest. It was the positive control in the
animal experiment. If the pipeline cannot rank losartan sensibly against
AT1R, the in silico work has no claim to explain the in vivo result.

### 5.3 Decoys

Property-matched decoys, 50 per active, generated by matching molecular
weight, logP, rotatable bonds, hydrogen bond donors and acceptors and net
charge while differing in topology. Compute enrichment: ROC AUC and
BEDROC with alpha 20, plus enrichment factor at 1%.

A target whose AUC is near 0.5 cannot separate actives from decoys, and any
constituent ranking from it is noise. Report that target as uninformative
rather than reporting its hits.

### 5.4 The negative control that matters

Palmitic acid, oleic acid and linoleic acid are in this constituent set. They
are in almost every plant extract ever assayed. If they score among the top
hits on a target, that is evidence of a scoring artefact favouring greasy
flexible molecules, not evidence that fatty acids are antihypertensive
leads. Check this explicitly and report it.

---

## 6. ADMET

SwissADME and pkCSM, both free web services. At roughly 110 compounds this is
within reasonable manual or lightly scripted use; do not hammer them.

Record for each compound: Lipinski and Veber compliance, topological polar
surface area, consensus logP, predicted gastrointestinal absorption,
blood-brain barrier permeation, P-glycoprotein substrate status, CYP
inhibition flags for 1A2, 2C9, 2C19, 2D6 and 3A4, and predicted toxicity
endpoints.

Two threads run forward from here. The brain CK-MB result in the dissertation
makes blood-brain barrier prediction directly relevant rather than decorative.
The CYP inhibition flags are the seed of Project 6.

---

## 6.5 Target set as finally constituted

Redocking validation, run 2026-12-23 with three seeds per target at
exhaustiveness 32, passed three of the five targets and failed two. The study
was restricted to the three that passed.

| Target | Metal | Nearest ligand atom to metal | Top pose RMSD | Verdict |
|---|---|---|---|---|
| at1r | none | not applicable | 0.36 A | pass |
| renin | none | not applicable | 1.26 A | pass |
| cyp11b2 | heme | C at 4.02 A from Fe | 0.43 A | pass |
| ace | Zn | O at 2.14 A from Zn | 7.99 A | fail |
| ace2 | Zn | O at 2.04 A from Zn | 8.46 A | fail |

The pattern is not that metalloproteins fail. CYP11B2 carries a heme iron and
reproduces its pose to 0.43 A. What the two failures share is a control
ligand whose carboxylate oxygen sits at coordinate-bond distance from the
zinc, around 2.0 A, an interaction the default Vina scoring function has no
term to reward. The CYP11B2 control ligand is a substrate lying 4.02 A from
the iron, bound by shape complementarity instead.

ACE and ACE2 carry `include_in_docking=no` in `config/targets.csv`, with the
measured reason recorded alongside. Their data remain in the repository and
their failure is reported rather than hidden: it is a reproducible result
obtained with a pipeline that the three passing targets show to be correct.

Because CYP11B2 was validated with a substrate, its pass licenses pose
prediction for ligands occupying the cavity without engaging the iron. It
does not license any claim about compounds that coordinate the heme iron,
which would be expected to fail as the zinc enzymes did.

## 7. What this project cannot claim

Written down now so it does not get softened later when the results look
appealing.

- Docking scores are not binding affinities. They do not convert to IC50.
- A good score is a hypothesis for testing, not evidence of activity.
- The extract was ethanolic. Which of these reported constituents were
  actually present in that extract, and at what concentration, is unknown.
  The constituent set is "reported from the species", not "measured in the
  extract", and every statement in the manuscript must respect that gap.
- The *in vivo* effect may be caused by a compound absent from both Duke's
  and LOTUS, by a metabolite, or by several compounds acting together. A
  ranked list cannot exclude any of these.
- CYP11B2 results are exploratory for the reason given in 2.2.
