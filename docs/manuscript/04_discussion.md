## 4. Discussion

### 4.1 What the ranking can and cannot support

The fifteen best-scoring constituents in section 3.3 are exactly the
compounds a study of this design would ordinarily nominate as leads.
Pentacyclic triterpenes are plausible candidates on their face. They are
genuinely present in *Euphorbia hirta*, several have reported cardiovascular
activity [REF: triterpene cardiovascular pharmacology], and a table showing
alpha-amyrin and taraxerol at the head of a ranked list against the
angiotensin II type 1 receptor would read as a satisfying result.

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

The size dependence of docking scores is not a new observation [REF: scoring
function size bias]. What we would emphasise is how completely it is hidden
by the usual presentation. A ranked table of plant constituents carries no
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

Three findings are transferable beyond this plant. Two curated databases
agree on 17 of 96 structures, so the compound set is substantially a
consequence of the source chosen. Pose validation fails specifically where
the control ligand coordinates a catalytic metal, which identifies in
advance the targets on which default scoring should not be used. And a
constituent ranking that looks chemically sensible is correlated with
molecular weight at rho = -0.637, with a membrane sterol outscoring 75 of 87
plant constituents.

The triterpenes at the head of our ranking may well be worth studying. On
this evidence we cannot say that our ranking is why.
