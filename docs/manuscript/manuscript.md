# What molecular docking can and cannot establish about a medicinal plant: *Euphorbia hirta* and the renin-angiotensin-aldosterone system

**Citations.** Numbered references in section 7 were retrieved and read
before being cited; none was generated from memory. One square-bracketed
`[REF: ...]` marker remains, for the authors' own dissertation, which cannot
be cited until it is deposited and carries an identifier. A marker is a task
rather than a gap to be filled by plausible-looking text.

## 1. Introduction

*Euphorbia hirta* L. is used across West Africa for conditions including
hypertension, and pharmacological work reports cardiovascular activity for
its extracts. An aqueous-methanol extract lowered the rise in systolic
pressure in arsenic-induced hypertensive rats and relaxed phenylephrine- and
potassium-contracted aortic rings, which its authors attribute to
endothelium-dependent vasorelaxation together with calcium-channel
antagonism [1]. Work in our own laboratory found that an aqueous
extract altered creatine kinase-MB in angiotensin II-treated rats, with
losartan as the positive control [REF: our dissertation, once deposited].
Findings of that kind raise an obvious question, and it is the question that
computational work is usually recruited to answer: which constituent is
responsible, and what does it bind?

Molecular docking is the standard tool for that purpose and an attractive one.
It is cheap, it needs no material, and the inputs for a plant like this one
are openly licensed. The literature on medicinal plants is correspondingly
full of docking studies that rank a species' reported constituents against a
disease-relevant protein and nominate the best-scoring compounds as leads.

The difficulty is that a docking score is only as meaningful as the pipeline
that produced it, and the steps that decide whether it means anything are
rarely reported. A score is produced whether or not the method can reproduce
a known pose, whether or not it can tell an active from a decoy, and whether
or not the compound set is real. Nothing in the output marks the difference.
A ranked table looks identical in all four cases.

This study was therefore designed around the checks rather than around the
hits. We assembled the reported constituents of *E. hirta* from two
independent open compilations, prepared five targets spanning the
renin-angiotensin-aldosterone system, and asked at each stage what the method
had actually earned the right to claim. The intended output was a ranked list
of candidate constituents. What the checks produced instead was a set of
quantified limits on when such a list can be believed, and we report those,
because they constrain every study of this design and not only this one.

Three questions organise what follows. Do two curated databases agree about
what is in this plant? Can the docking method return each target's own
crystallographic ligand to its own site? And when it ranks a constituent set,
does the ranking track binding or does it track molecular size and
greasiness? The answers are, in order: largely not, for three targets out of
five, and, on the evidence here, the latter.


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


## 3. Results

### 3.1 Two curated databases disagree about what is in this plant

Dr. Duke's yielded 60 constituent assertions covering 59 distinct names, of
which 53 name chemical individuals. LOTUS yielded 134 records resolving to 87
distinct structures. Taken together and resolved through PubChem, the two
sources give 96 distinct structures.

Only 17 of those 96 are reported by both. Twenty-one come from Dr. Duke's
alone and 58 from LOTUS alone. The compound set a study of this kind works
with is therefore largely an artefact of which database it opened, and a
study using either source by itself would have examined a set with little
overlap with the other.

Fourteen of the 53 Dr. Duke's names, 26%, could not be resolved to a
structure at all under the conservative matching described in section 3.
Inspection shows these are not exotic compounds but ordinary ones recorded
awkwardly: at least one name is truncated at its source, `L-HEXACOSANOL`
appears to be 1-hexacosanol with the digit transcribed as a letter, and
`FRIEDALIN` is a misspelling of friedelin, which resolves correctly when
spelled as deposited. A further three matches required a name variant and are
flagged for manual confirmation.

### 3.2 Pose validation separates the targets into two groups

Each target's co-crystal ligand was redocked into its own prepared receptor.
Three of the five returned to the crystallographic pose and two did not.

| Target | Cofactor | Nearest ligand atom to metal (A) | Top pose RMSD (A) | Verdict |
|---|---|---|---|---|
| Angiotensin II type 1 receptor | none | not applicable | 0.36 | pass |
| Renin | none | not applicable | 1.26 | pass |
| Aldosterone synthase | heme | 4.02 (C to Fe) | 0.43 | pass |
| Angiotensin-converting enzyme | Zn | 2.14 (O to Zn) | 7.99 | fail |
| Angiotensin-converting enzyme 2 | Zn | 2.04 (O to Zn) | 8.46 | fail |

The two failures are not failures of sampling. Three independent seeds at
exhaustiveness 32 returned 7.99, 8.01 and 7.99 A for ACE and 8.46, 8.49 and
8.48 A for ACE2. A search that converges reproducibly on the same incorrect
pose has found a minimum of the scoring function; it has not failed to look.

What the two failures share is not the presence of a metal, since aldosterone
synthase carries a heme iron and reproduces its pose to 0.43 A. It is the
nature of the contact. In ACE and ACE2 a carboxylate oxygen of the inhibitor
lies 2.14 and 2.04 A from the catalytic zinc, distances that represent a
coordinate bond carrying much of the binding energy, and the default Vina
scoring function has no term that rewards it. In aldosterone synthase the
closest ligand atom is a carbon 4.02 A from the iron, a van der Waals
contact: deoxycorticosterone is a substrate occupying the hydrophobic cavity
above the heme, and its binding is governed by shape complementarity, which
the scoring function represents well.

The practical consequence is that this method cannot be used on the two zinc
peptidases of this system without a treatment developed for metal
coordination, and that the aldosterone synthase result licenses claims about
cavity binders only, not about compounds that coordinate the heme iron.

### 3.3 The ranking tracks molecular size

The 96 prepared constituents were screened against the angiotensin II type 1
receptor, the best-validated target and the one whose antagonist served as
the positive control in our *in vivo* work. Nine could not be docked on the
available hardware; all nine are ellagitannins of 46 to 49 torsions and
molecular weight near 1890, for which the search exceeded available memory.
Eighty-seven returned scores, ranging from -11.70 to -1.24 kcal/mol with a
median of -7.72.

The fifteen best-scoring constituents are, without exception, pentacyclic
triterpenes and sterols: alpha-amyrin, taraxerone, taraxerol, cycloartenol,
friedelin, betulin and several structurally equivalent LOTUS entries. Their
molecular weights fall in a narrow band from 410 to 460 and most have no
rotatable bonds at all.

Cholesterol ranks twelfth of 87, at -10.07 kcal/mol.

That observation prompted a direct test of what the ranking is responding to.
Across the 85 constituents with complete descriptors, the docking score
correlates with molecular weight at Pearson r = -0.619 and Spearman
rho = -0.637. Since a more negative score denotes better predicted binding,
the sign means that heavier compounds score better, and molecular weight
alone accounts for roughly 40% of the variance in the ranking.

| Property | Pearson r | Spearman rho |
|---|---|---|
| Molecular weight | -0.619 | -0.637 |
| Lipophilicity (XLogP) | -0.380 | -0.407 |
| Polar surface area | -0.016 | 0.031 |
| Rotatable bonds | 0.264 | 0.192 |

The contrast between the extremes of the ranking makes the same point without
statistics. The fifteen best-scoring constituents average 437 Da and XLogP
8.82; the fifteen worst average 229 Da and XLogP 2.34.

### 3.4 The negative controls

Palmitic, oleic and linoleic acid were specified in advance as a negative
control, on the grounds that fatty acids occur in nearly every plant extract
and should not rank as leads. They rank 59th, 67th and 69th of 87, in the
bottom third, and that control is passed.

It was, however, the wrong control for the artefact actually present. Fatty
acids are flexible, and section 3.3 shows the ranking penalises flexibility
while rewarding mass. A control composed of flexible molecules cannot detect
a bias toward rigid heavy ones.

Cholesterol, which entered the set as a reported constituent rather than as a
control, serves as the control that was missing. It is a membrane sterol with
no reported affinity for the angiotensin II type 1 receptor, and it outscores
75 of the 87 constituents examined. Its rank is not evidence about
cholesterol. It is evidence about the ranking.

### 3.5 A reference antagonist does not reach the top of the ranking

The preceding sections show that the ranking responds to size. They do not
by themselves establish that it fails to respond to binding, because no
molecule known to bind the receptor had been run through it.

Three selective angiotensin II type 1 receptor antagonists were therefore
docked against the same receptor, in the same box, at the same settings as
the constituents, and prepared by the same script. Losartan matters most of
the three: it was the positive control in the *in vivo* experiment that this
computational work was undertaken to explain.

Ionisation was checked rather than assumed. Our protonation rule covers
carboxylic acids and aliphatic amines and does not cover tetrazoles, which
every sartan carries, so each was docked both as the rule prepares it and as
the tetrazolate that predominates at pH 7.4.

| Antagonist | Net charge | Score | Rank of 87 |
|---|---|---|---|
| Olmesartan | -1 | -9.52 | 17 |
| Candesartan | -1 | -9.20 | 19 |
| Olmesartan, tetrazolate | -2 | -8.99 | 22 |
| Candesartan, tetrazolate | -2 | -8.86 | 24 |
| Losartan | 0 | -8.84 | 24 |
| Losartan, tetrazolate | -1 | -8.67 | 24 |
| *Cholesterol, for comparison* | *0* | *-10.07* | *12* |

Every antagonist, in either ionisation state, is beaten by cholesterol and
by at least sixteen reported constituents of *Euphorbia hirta*. Correcting
the ionisation makes each one worse rather than better, moving the best from
-9.52 to -8.99, so the result is not an artefact of the protonation rule and
we report both states rather than the more convenient one.

At protocol settings the same six runs give seed spreads of 0.04 to 0.09
kcal/mol, so none of these figures reflects incomplete sampling.

Two features make this test more lenient than it could have been. The
antagonists carry seven to nine rotatable bonds against the rigid fused ring
systems at the head of the ranking, so part of the gap is the flexibility
penalty identified in section 3.3 rather than an independent failure. And
losartan was docked as the parent drug, where the active metabolite EXP3174
is the more potent species at this receptor.

What this establishes is specific. It is not evidence that the triterpenes
fail to bind, nor that the sartans fail to bind. It is evidence that this
scoring function, on this target, does not place a known antagonist above
bulk plant constituents, and that a ranking it produces therefore carries no
demonstrated information about affinity for this receptor.


## 4. Discussion

### 4.1 What the ranking can and cannot support

The fifteen best-scoring constituents in section 3.3 are exactly the
compounds a study of this design would ordinarily nominate as leads.
Pentacyclic triterpenes are plausible candidates on their face. They are
genuinely present in *Euphorbia hirta*, and the two at the head of our
ranking both have reported cardiovascular activity. Nanoencapsulated
alpha-amyrin normalised blood pressure and preserved endothelium-dependent
vasodilation in spontaneously hypertensive rats with metabolic syndrome [2],
and taraxerol reduced serum creatine kinase-MB in isoproterenol-induced
cardiotoxicity [3]. A table showing alpha-amyrin and taraxerol at the head of
a ranked list against the angiotensin II type 1 receptor would read as a
satisfying result, and the second of those two reports uses the same marker
as the animal work that prompted this study.

The correlation in section 3.3 is the reason we do not present it as one.
When molecular weight accounts for about 40% of the variance in a ranking,
the compounds at the top of that ranking are, to a substantial degree, the
heaviest compounds in the set. The triterpenes of *E. hirta* cluster between
410 and 460 Da, well above the median of the constituent set, and they are
rigid, which avoids the torsional penalty that the same scoring function
applies to flexible molecules. They are, in other words, the shape this
scoring function rewards.

That is not a claim that they do not bind. It is a claim that this experiment
cannot distinguish the hypothesis that they bind from the hypothesis that
they are large, rigid and greasy, because those two hypotheses predict the
same ranking. Cholesterol at rank twelve shows the second hypothesis has
genuine explanatory power here.

Section 3.5 closes the argument from the other side. Cholesterol establishes
that a molecule with no claim on this receptor can reach the top of the
ranking. Three marketed antagonists establish that molecules with every
claim on it do not: olmesartan, candesartan and losartan rank 17th, 19th and
24th of 87, all below that sterol, in either ionisation state. Losartan
carries the most weight of the three, being the positive control in the
animal experiment this study was built to explain. A ranking that admits the
sterol and excludes all three drugs is not ordering compounds by affinity
for this receptor.

The consequence for this study is that the ranking in section 3.3 should not
be read as a list of candidates at all. We report it because suppressing it
would hide the finding, not because its order carries information.

The size dependence of docking scores is not a new observation. A systematic
analysis of docking failures across DUD-E reports a Pearson correlation of
-0.31 between molecular weight and the AutoDock Vina score, and traces it to
the composition of the PDBbind refined set the function was trained on; the
same analysis finds no such correlation for DOCK 3.7 [4]. Our Spearman
correlation of -0.637 on a 85-compound natural product set is considerably
stronger than that benchmark figure, which is what a narrow, structurally
homogeneous compound set should be expected to produce. What we would
emphasise is how completely the effect is hidden by the usual presentation. A ranked table of plant constituents carries no
indication of the correlation, and the control most often reported, a fatty
acid or similar, does not detect it.

### 4.2 Metal coordination as a target selection criterion

Section 3.2 gives a practical rule that we have not seen stated in these
terms. The relevant question when selecting a target for this method is not
whether the protein contains a metal, but whether the ligands of interest
are expected to coordinate it.

Aldosterone synthase, a heme protein, reproduces its substrate's pose to
0.43 A, because that substrate occupies a hydrophobic cavity and makes no
bond to the iron. The two zinc peptidases fail at approximately 8 A, because
their inhibitors' carboxylates sit about 2 A from the zinc, and the scoring
function has no term for that interaction. A single criterion, the distance
from the ligand to the metal in the deposited structure, separates the two
cases cleanly in this set.

This bears directly on the published literature, since the
angiotensin-converting enzyme is among the most frequently docked targets in
phytochemical studies of antihypertensive plants, and its catalytic zinc is
the feature that inhibitors engage. Where such studies use default Vina
scoring and report no redocking control, the present results suggest the
scores should be treated with caution.

### 4.3 Database provenance

The 17 of 96 overlap in section 3.1 deserves emphasis because it is upstream
of everything else. The constituent set is the experiment's population, and
here two reputable compilations define populations that are largely
disjoint. A study drawing on one source would not merely have missed
compounds; it would have ranked a different set, and the compound it
nominated as its lead would in most cases have been invisible to the other.

The 26% of names that fail to resolve compounds the problem, and these are
ordinary transcription artefacts rather than difficult chemistry. Automated
pipelines that silently drop unresolvable names will drop real constituents
without reporting that they have done so.

### 4.4 What would be required for a claim about these compounds

Nothing here rules out activity for the triterpenes. The work needed to
test it properly is specific.

A reference active must be docked through the same pipeline. Losartan is the
obvious choice for the angiotensin II type 1 receptor, both because it is a
clinically used antagonist and because it was the positive control in our
animal work. If losartan does not clearly outrank cholesterol and
alpha-amyrin, the ranking cannot order compounds by affinity and no entry in
it should be interpreted.

Enrichment must be measured against property-matched decoys, reporting ROC
AUC, BEDROC and enrichment at 1%. Decoys matched on molecular weight and
lipophilicity are what distinguishes genuine recognition from the size
effect documented here, since they remove the differences the ranking was
shown to be responding to.

Any compound carried forward must be redocked at full settings. The ranking
reported here comes from a screening pass at exhaustiveness 8 with a single
seed, which is adequate for ordering candidates and not adequate for
reporting a score.

Finally, the compounds would need testing in a system where binding can be
observed rather than inferred. A docking score is a hypothesis.

## 5. Limitations

The screen covers one of five targets. Two are excluded on the validated
grounds given in section 3.2, and two remain undocked.

Scores come from a reduced-exhaustiveness, single-seed pass, so no
convergence estimate is available for them: with one seed there is no spread
to report, and we draw no conclusions from individual score differences.

Nine constituents, all high-molecular-weight ellagitannins, could not be
docked within available memory. Their absence is not neutral, since
ellagitannins are prominent constituents of this species, though we note
that compounds of 46 to 49 torsions lie far outside the range in which this
method is reliable in any case.

Ionisation was assigned by rule at pH 7.4 without compound-specific pKa
calculation. The *E. hirta* constituents are predominantly phenolics and
terpenes for which this is adequate, but it is a known approximation.

The constituent set rests on literature reports of occurrence, not on
analysis of the extract used in our *in vivo* work. Which of these compounds
that extract actually contained is unknown.

## 6. Conclusion

We set out to rank the reported constituents of *Euphorbia hirta* against
the renin-angiotensin-aldosterone system and we report instead the
conditions under which such a ranking can be believed.

Four findings are transferable beyond this plant. Two curated databases
agree on 17 of 96 structures, so the compound set is substantially a
consequence of the source chosen. Pose validation fails specifically where
the control ligand coordinates a catalytic metal, which identifies in
advance the targets on which default scoring should not be used. A
constituent ranking that looks chemically sensible is correlated with
molecular weight at rho = -0.637, with a membrane sterol outscoring 75 of 87
plant constituents. And three marketed antagonists of the one validated
target rank 17th, 19th and 24th of 87, all below that sterol, which is the
check that decides whether such a ranking means anything and the one most
easily omitted.

The triterpenes at the head of our ranking may well be worth studying. On
this evidence we cannot say that our ranking is why.

## 7. References

1. Ali MZ, Mehmood MH, Saleem M, Hamid Akash MS, Malik A. Pharmacological
   evaluation of *Euphorbia hirta*, *Fagonia indica* and *Capparis decidua* in
   hypertension through in-vivo and in vitro-assays. *Heliyon*. 2021;7(10):e08094.
   doi:10.1016/j.heliyon.2021.e08094

2. da Silva GP, Pael LAB, da Silva MLF, de Azevedo MM, de Carvalho TLGS,
   Moraes AV, Balouta HD, Aires LAM, de Souza TP, et al.; Gasparotto Junior A.
   Cardioprotective effect of nanoencapsulated alpha-amyrin in spontaneously
   hypertensive rats with metabolic syndrome. *Pharmaceuticals*.
   2026;19(10):1599. doi:10.3390/ph19101599
   [VERIFY: the author list on the publisher page is truncated; complete it
   from the PDF before submission.]

3. Aodah AH, Devi S, Alkholifi FK, Yusufoglu HS, Foudah AI, Alam A. Effects of
   taraxerol on oxidative and inflammatory mediators in isoproterenol-induced
   cardiotoxicity in an animal model. *Molecules*. 2023;28(10):4089.
   doi:10.3390/molecules28104089

4. Xu M, Shen C, Yang J, Wang Q, Huang N. Systematic investigation of docking
   failures in large-scale structure-based virtual screening. *ACS Omega*.
   2022;7(43):39417-39428. doi:10.1021/acsomega.2c05826
