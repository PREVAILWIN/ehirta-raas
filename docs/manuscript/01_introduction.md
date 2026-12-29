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
