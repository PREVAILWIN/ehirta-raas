# Methods

**Draft status, 23 December 2026.** This file covers the methods and the
validation work, both of which are complete and verified against the data in
`data/`. No docking of the constituent set has been run, so there are no
results to report beyond the redocking controls in section 8, and nothing
here should be read as a finding about *Euphorbia hirta*. Three of the five
targets pass pose validation and two fail; section 8 reports this in full and
states what follows from it. Sections to be written once docking has run are
the results, the discussion, and an abstract.

## 1. Data sources and licensing

Every source used here permits redistribution of derived work. This was a
selection criterion rather than an afterthought, since the intention is to
deposit the full dataset alongside the manuscript.

Reported constituents of *Euphorbia hirta* were drawn from two independent
compilations. Dr. Duke's Phytochemical and Ethnobotanical Databases (United
States Department of Agriculture, Agricultural Research Service) is in the
public domain. The LOTUS initiative's frozen release is distributed under
CC0. Chemical structures were resolved through PubChem, whose data carry no
redistribution restriction. Protein coordinates came from the RCSB Protein
Data Bank under CC0.

Two widely used resources were excluded deliberately. NPASS is published
under CC BY-NC, and a non-commercial clause would propagate to everything
derived from it, which would prevent the dataset being reused freely. KEGG
requires a paid licence for bulk access. Neither exclusion reflects on the
quality of those resources, and both are noted so that the composition of the
constituent set can be interpreted correctly.

## 2. Assembly of the constituent set

Constituent assertions were extracted from both sources without manual
curation of the compound names, so that the resolution step in section 3 could
be assessed on unedited input.

Six entries were removed from the Dr. Duke's list before resolution was
attempted, on the grounds that they name material classes rather than
chemical individuals: fat, gum, protein, resin, water and caoutchouc. The
exclusion was decided in advance of seeing which names would resolve, and is
recorded in `docs/protocol.md` section 1.2 so that it cannot be mistaken for
a post hoc adjustment.

## 3. Structure resolution

Compound names were resolved to PubChem records by exact name, then by
lower-cased name, then by a variant in which hyphens were replaced with
spaces. No further normalisation was applied. In particular, qualifiers were
not stripped, because truncating a name such as pelargonin-3,5-diglucoside
yields a different compound rather than a looser match for the same one.
Records whose match depended on a name variant are flagged in the output.

Resolution yielded 96 distinct structures. Of these, 17 are reported by both
sources, 21 by Dr. Duke's alone and 58 by LOTUS alone. Three required manual
confirmation and are flagged accordingly. Fourteen structures carry more than
ten rotatable bonds and are flagged for the sampling difficulty discussed in
section 7, but were not excluded.

Structures were requested from PubChem using the `SMILES` property rather
than `CanonicalSMILES`. The latter is returned as `ConnectivitySMILES` and
carries no stereochemistry, which would have been discarded silently before
three-dimensional generation.

## 4. Ligand preparation

Three-dimensional coordinates were generated with RDKit using ETKDGv3 with a
fixed random seed, followed by MMFF94 minimisation to a maximum of 2000
steps. All 96 structures embedded and minimised successfully. None required
fallback to UFF, and none failed to converge within the step limit.

Ionisation was applied at pH 7.4 by rule: carboxylic acids were
deprotonated, and aliphatic amines were protonated unless adjacent to a
carbonyl, a sulfonyl or an aromatic ring. Phenols were left neutral, their
pKa being near 10. Eighteen structures carry a non-zero formal charge as a
result. The limitations of a fixed-rule approach are set out in section 7.

One structure, an anthocyanin, was supplied as a chloride salt. Salts are
removed before embedding, retaining the largest fragment by heavy atom count
and recording what was discarded, because the relative placement of two
unconnected fragments in a generated conformer is arbitrary.

Conversion to PDBQT used Meeko, which is the ligand preparation tool
distributed with AutoDock Vina 1.2. Open Babel was tested first and rejected
for this step. Its Gasteiger implementation returns partial charges that sum
to zero irrespective of formal charge, giving +0.002 for chlorogenic acid
against a formal charge of minus one, where Meeko returns minus 0.999. Under
the default Vina scoring function this particular discrepancy is inert, since
that function contains no electrostatic term, but it is not inert under AD4
scoring. The decisive difference is that Meeko merges non-polar hydrogens,
which is the united atom convention that AutoDock atom typing assumes, and
Open Babel does not.

Every converted ligand was parsed back and checked for heavy atom parity
against its source, for a single ROOT record, for the presence of a TORSDOF
record, and for a net charge consistent with the formal charge assigned
earlier. All 96 pass. Twelve are macrocyclic, for which Meeko opens a ring
bond and inserts pseudo-atoms so that ring conformations can be sampled;
these pseudo-atoms are excluded from atom counts and are recorded per ligand.

## 5. Receptor preparation

Five targets spanning the renin-angiotensin-aldosterone system were selected,
each chosen for an entry containing a bound ligand suitable as a redocking
control.

| Target | PDB | Resolution (A) | Chain | Co-crystal ligand | Cofactor retained |
|---|---|---|---|---|---|
| Angiotensin-converting enzyme | 1O86 | 2.00 | A | Lisinopril | Zn |
| Angiotensin II type 1 receptor | 4YAY | 2.90 | A | ZD7155 | none |
| Renin | 2V0Z | 2.20 | C | Aliskiren | none |
| Angiotensin-converting enzyme 2 | 1R4L | 3.00 | A | MLN-4760 | Zn |
| Aldosterone synthase (CYP11B2) | 4DVQ | 2.49 | A | Deoxycorticosterone | heme |

A single chain was taken from each entry. This matters for renin, which has
two copies in the asymmetric unit, and for CYP11B2, which has twelve: a
centroid pooled across copies describes no binding site at all. For 1R4L the
closed, inhibitor-bound form was preferred over the higher resolution 1R42,
because the latter is unliganded and would provide no redocking control.

For 4YAY, residues 1002 to 1106 were deleted. These are a BRIL fusion derived
from *Escherichia coli* cytochrome b562, introduced for crystallisation, and
are not part of the human receptor. Disordered regions at residues 173 to
176, 186 to 189 and 225 to 234 were left unmodelled.

Waters, glycans, buffer ions and free amino acids arising from
crystallisation were removed. Catalytic cofactors were retained, since the
zinc in ACE and ACE2 coordinates the bound inhibitor directly, and its
removal would discard the interaction that holds the ligand in place.
Co-crystal ligands were written to separate files rather than deleted, for
use in section 8.

Receptors were converted to PDBQT without a partial charge model. Open Babel
fails on metal centres when Gasteiger charges are requested: it exits
normally, emits only an unrelated warning about bond perception, and writes
an empty file. This occurred for all three receptors carrying a cofactor and
for neither of the two without one. Omitting the charge model converts the
full structure with the cofactor retained, which is adequate for the default
Vina scoring function but not for AD4 scoring. Any later use of AD4 scoring
requires these receptors to be prepared again with a tool capable of
assigning charges to a metalloprotein.

Atom counts were verified after conversion: 4661 for ACE including one zinc,
2256 for AT1R, 2597 for renin, 4854 for ACE2 including one zinc, and 3801 for
CYP11B2 including the heme iron.

## 6. Search space

Grid boxes were centred on the centroid of the co-crystal ligand in the
selected chain, computed per chain rather than pooled. Boxes are 22 A cubes,
except for renin, where the longer axis of aliskiren required 25.8 A in x.
Every box is recomputed from the deposited coordinates by an independent
script at each run, and the run aborts if any box fails to reproduce.

## 7. Known limitations of the preparation

Three limitations are stated here rather than in discussion, because they
constrain interpretation of anything computed later.

The ionisation rules of section 4 assign a single state per compound and take
no account of compound-specific pKa. Lisinopril illustrates the cost. The
rule protonates both of its amines, giving a net charge of zero, whereas the
secondary amine has a pKa near 6.7 and is largely neutral at pH 7.4, so the
physiological species is nearer minus one. The *Euphorbia hirta* constituents
are predominantly phenolics and flavonoids without aliphatic amines, so the
effect on the test set is small, but it applies directly to the drug
molecules used as controls.

Fourteen structures carry more than ten rotatable bonds. Docking accuracy
degrades with torsional count, and these are flagged in the output rather
than excluded, so that any result involving them can be weighted accordingly.

Vina does not model metal coordination geometry. Section 8 quantifies what
this costs, and shows that the cost falls specifically on ligands that
coordinate a metal directly rather than on metalloproteins as a class.

## 8. Redocking validation

No docking score is interpretable until the method can return a known ligand
to a known position. Each co-crystal ligand was therefore docked back into
its own receptor and its own box, and compared with the crystal pose.

Bond orders were assigned to the extracted crystal ligands from the RCSB
ideal SDF for each chemical component, since a PDB record carries coordinates
and elements but no bond orders, and perceiving them from geometry at these
resolutions is unreliable. Crystal coordinates were retained throughout; the
ideal geometry supplied connectivity only. Reference ligands were then
prepared with the same ionisation rules and the same conversion tool as the
test set, so that the control exercises the pipeline that will actually be
used.

Each target was docked with three random seeds at exhaustiveness 32.
Root-mean-square deviation was computed with RDKit in place, without
superposition, and with molecular symmetry taken into account. The choice of
function matters. Superimposing the two molecules before measurement answers
whether the docked conformer has the same shape, not whether it occupies the
same site, and a pose placed in the wrong subsite or reversed end for end can
superimpose closely while sitting well away from the crystal position. Two
deviations are reported for each target: that of the top ranked pose, which
is what a production run would use, and the smallest among all output poses,
which distinguishes a sampling failure from a ranking failure.

Results against the conventional 2.0 A criterion, with the distance from the
nearest ligand atom to the metal centre in the crystal structure given for the
three targets that carry one:

| Target | Cofactor | Ligand to metal (A) | Top pose (A) | Best pose (A) | Verdict |
|---|---|---|---|---|---|
| Angiotensin II type 1 receptor | none | not applicable | 0.36 | 0.36 | pass |
| Renin | none | not applicable | 1.26 | 1.26 | pass |
| Aldosterone synthase (CYP11B2) | heme | 4.02 (C to Fe) | 0.43 | 0.43 | pass |
| Angiotensin-converting enzyme | Zn | 2.14 (O to Zn) | 7.99 | 7.14 | fail |
| Angiotensin-converting enzyme 2 | Zn | 2.04 (O to Zn) | 8.46 | 5.82 | fail |

The AT1R result does more than pass. Recovering a crystal pose to 0.34 A
requires the grid box, the chain selection, the fusion deletion, the bond
order assignment, the ionisation state, the format conversion and the
deviation calculation all to be correct at once, so it establishes that the
pipeline itself is sound. The renin result is a pass on a harder case, since
aliskiren is large and highly flexible.

The ACE result is therefore informative rather than merely disappointing.
Three independent seeds at exhaustiveness 32 returned 7.99, 8.01 and 7.99 A,
a reproducibility that rules out inadequate sampling: the search converges
reliably on a pose that is not the crystallographic one. In the crystal
structure a carboxylate oxygen of lisinopril lies 2.14 A from the catalytic
zinc. The default Vina scoring function contains no term that rewards metal
coordination, so this interaction cannot contribute to the score, and the
search settles instead into a minimum dominated by other terms.

ACE2 behaves in the same way, converging across three seeds on 8.46, 8.49 and
8.48 A, with its inhibitor's carboxylate oxygen 2.04 A from the zinc in the
crystal. Aldosterone synthase does not. Despite carrying a heme iron it
reproduces its crystal pose to 0.43 A.

The discriminating factor is therefore not the presence of a metal but
whether the control ligand coordinates it. In ACE and ACE2 a carboxylate
oxygen sits 2.14 and 2.04 A from the zinc respectively, distances that
represent a coordinate bond and that carry much of the binding energy. In
aldosterone synthase the closest ligand atom is a carbon 4.02 A from the
iron, which is a van der Waals contact rather than a bond: deoxycorticosterone
is a substrate occupying the hydrophobic cavity above the heme, and its
binding is governed by shape complementarity, which Vina represents well.

This distinction limits what the aldosterone synthase result licenses. It
validates pose prediction for a ligand that binds the cavity without engaging
the iron, which is the relevant case for the phytochemicals examined here. It
says nothing about azole-type inhibitors that coordinate the heme iron
directly, and by the argument above such compounds would be expected to fail
in the same way as the zinc enzymes.

Three targets therefore pass pose validation and two fail. The study was
restricted to the three that pass: the angiotensin II type 1 receptor, renin
and aldosterone synthase. These represent three distinct points of
intervention in the system, and each conclusion drawn from them rests on a
control that was met.

ACE and ACE2 are excluded from the docking set and flagged as such in the
configuration, together with the measured reason. They are not removed from
the record. Their failure is reported here as a result in its own right,
since it is a reproducible, quantified demonstration of where the default
Vina scoring function breaks down, obtained with a pipeline shown by the
other three targets to be sound. Treating these two properly would mean
preparing the zinc centres with a force field developed for the purpose, such
as the tetrahedral pseudo-atom treatment of AutoDock4Zn, and validating that
preparation on its own terms before any score from it is interpreted. That is
separate work and is not attempted here.

Targets that fail this control will not be carried forward as though their
scores were comparable with those that pass.

## 9. Software and reproducibility

Analyses were run on Ubuntu under WSL2 with Python 3.14.4, RDKit 2026.09.3,
Meeko 0.9.0, Open Babel 3.1.1, SciPy 1.18.1 and AutoDock Vina 1.2.7.
Conformer generation used a fixed seed, and docking seeds are recorded per
run.

Every retrieval and every derived file is recorded in an append-only
provenance log holding the source URL, the access time, the licence and a
SHA-256 digest where applicable. Superseded runs are retained in that log
rather than overwritten, so the record includes the preparation errors
described in sections 4 and 5 and the corrections made to them.
