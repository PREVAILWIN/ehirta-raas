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
