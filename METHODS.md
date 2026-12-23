# Methods and provenance

Everything below is written so a reader can check it, and so nothing is
described as more than it is.

## 1. The sequence

Human brevican, UniProt **Q96GW7**, 911-residue precursor (signal peptide
1-22).

The UniProt entry page would not render through the tooling available
(JavaScript app, returned a fallback message). The sequence was taken
instead from the HMDB protein record **HMDBP02632**
(https://hmdb.ca/proteins/HMDBP02632), which prints it as plain text, and
pasted into `data/sequences/`. Length checked as 911, matching UniProt's
stated value.

**RESOLVED (2026-11-25).** Re-pulled from

    https://rest.uniprot.org/uniprotkb/Q96GW7.fasta

and diffed character-by-character against `data/sequences/`. **Identical,
all 911 residues.** The transcription risk is closed; the sequence is now
effectively UniProt canonical (SV=2). Positions 400/401 read E/S and 418
reads S in the authoritative record.

## 2. The cleavage site

Positions 400 and 401 read Glu and Ser, context `...QEATES|ESRGAIYSIPIM...`.
Direct lookup, verified in code by `check_cleavage_site()` -- the runner
refuses to proceed if the sequence does not hold the expected pair.

Literature: ADAMTS4 cleaves brevican at Glu395-Ser396 (rat), stated to
correspond to Glu400-Ser401 in human.
- https://www.jbc.org/article/S0021-9258(19)66117-X/fulltext
- https://onlinelibrary.wiley.com/doi/full/10.1002/pgr2.70011

## 3. The attachment-site rule

Serine with glycine immediately before or after; acidic residues counted
within +/- 6.

Both motifs count. Seidenbecher et al. scored "Ser-Gly or Gly-Ser
dipeptides" and found 13 in rat brevican:
https://www.jbc.org/article/S0021-9258(18)88130-3/fulltext

Acidic flanking as an additional requirement, and the bovine sites
Ser-418 / Ser-576 / Ser-588: Yamada et al. 1994, described in
https://patents.google.com/patent/WO1995026201A1/en

## 4. Validation -- and a correction

11 candidates in human (vs 13 reported in rat -- same order, as expected
for orthologues of different length).

An earlier write-up of this analysis claimed the three strongest hits
were Ser418, Ser575, Ser587, cleanly matching Yamada et al. **That was
wrong.** What the scan actually returns:

| Filter | Result | vs Yamada (418/575/587) |
| --- | --- | --- |
| whole protein, acidic >=3 | 132, 418, 587 | misses 575, adds 132 |
| central domain, acidic >=2 | 418, 575, 587, 615 | all three, plus 615 |
| central domain, acidic >=3 | 418, 587 | misses 575 |

Two things follow. First, the domain filter is part of the method, not
housekeeping: Ser132 sits inside the G1 Ig-like domain, inside the
disulfide-bonded globular region, where lecticans carry no chains
(essentially all GAG attachment sites are in the central domain --
https://www1.udel.edu/chem/polenova/Cartilage_hydrogels/Lecticans_brain_extracelMatrix_CMLS2000.pdf).
Second, no single acidic threshold reproduces the published set exactly.
The rule is a screen that recovers all three real sites at the looser
cut-off while over-calling by one. Say that, not "3 for 3".

**Domain boundaries read from the annotation (2026-11-25).** From the
UniProt Q96GW7 feature table:

| Feature | Range |
| --- | --- |
| Ig-like V-type | 36-155 |
| Link 1 | 157-252 |
| Link 2 | 257-354 |
| *(inter-domain central region)* | *355-645* |
| EGF-like | 646-682 |
| C-type lectin | 695-809 |
| Sushi | 813-873 |
| REGION "Disordered" | 391-641 |

`central_domain` is therefore set to **(355, 645)**, read off the
annotation rather than estimated.

**But "read off the annotation" is not "experimentally determined", and
an earlier version of this section called these bounds "exact", which
overstated them.** The evidence codes, checked 2026-12-12:

| Feature | Evidence code | What that means |
| --- | --- | --- |
| `DOMAIN` Link 1, Link 2, EGF-like, C-type lectin, Sushi | `ECO:0000255\|PROSITE-ProRule` | **sequence-analysis prediction** from a PROSITE rule |
| `REGION 391..641 "Disordered"` | `ECO:0000256\|SAM:MobiDB-lite` | **automatic annotation** by a disorder predictor |

So both candidate bounds for the flexible region are computational
predictions, not measurements. They are better than this project's
original guess because they come from a curated record and a documented
method rather than from inference by eye -- but they are not evidence of
where the domains end.

This does not move any result: the candidate set is identical under
(353, 645), (355, 645) and (391, 641), and `tests/test_verified_facts.py`
asserts that. What it changes is what may be claimed. The correct phrasing
is "the GAG-bearing region as annotated by UniProt", never "the exact
domain boundaries". The previous approximation (353, 645)
differed by two residues, both inside Link 2. Either bound -- and the
tighter "Disordered" 391-641 -- returns the same candidate set
[418, 575, 587, 615], so no result in this repo depends on the choice.

None of this moves the headline number: Ser418 is the nearest candidate
to Glu400 at every threshold tested, so d = 18 is insensitive to the
cut-off. `tests/test_known_sites.py` now asserts the real behaviour,
including the over-call, so the claim cannot quietly drift back.

### The threshold was fitted -- and now independently tested (2026-11-28)

`min_acidic=2` was adopted *because* it recovered Yamada's three sites.
That makes Yamada's set training data, and `test_known_sites.py` an
in-sample check, not evidence the rule works.

An independent test set existed and has now been used. Seidenbecher et
al. identified rat brevican sites using the **motif alone**, no acidic
criterion, different species, different group -- so their sites are
blind to the threshold. Running the fitted threshold on rat P55068
(central domain 354-621, from Link 2 ending at 353 and EGF-like starting
at 622):

| Scan | Result | vs Seidenbecher's [413, 546, 550, 561] |
| --- | --- | --- |
| motif only, whole sequence | **13 candidates** | they independently report **13** -- exact agreement |
| central domain, acidic >=2 | 413, 440, 529, 546, 550, 561, 591 | **4/4 recovered**, over-calls 3 |
| central domain, acidic >=3 | 413, 440, 561 | 2/4 -- loses Ser546 and Ser550 |

Three things follow.

**The threshold generalises.** `min_acidic=2` recovers every site in a
dataset it was not fitted to. It is not a brevican-human-specific fudge,
and it is defensible to carry to another protein.

**The choice of 2 over 3 is now independently supported.** Previously the
only argument for 2 was that it fitted Yamada's set. It now also beats 3
on data neither value was tuned on, where 3 loses two of four sites.

**Precision degrades out of sample.** 4 real of 7 called in rat (57%)
against 3 of 4 in human (75%). The rule is a screen, and on an untested
protein the over-call rate should be assumed worse than brevican's, not
equal to it. `tests/test_rule_generalisation.py` asserts all of the
above, including the over-call count, so an improvement or a regression
both show up as a failure demanding the docs be updated.

The motif-count agreement is the strongest single piece of validation in
the project: an independent group counting Ser-Gly/Gly-Ser dipeptides in
rat brevican got 13, and so does `find_sites.py`.

**Caveat added 2026-11-28, and it is a serious one.** The recall figures
above and in GAPS.md G2/G3 are measured against curated sites whose
residue positions were, in many cases, assigned using a Ser-Gly motif
preference in the first place. See **GAPS.md G10**. For versican, where
peptide-level data is in hand, only **3 of 10** assignments are genuine
independent observations. The rat test above is unaffected -- it tests
the acidic threshold, not the motif -- but any claim of the form "the
motif rule recovers N of M known sites" is inflated by an unknown
amount.

## 5. Polymer constants -- NOW SOURCED, two of them were wrong

| Constant | Was | Now | Source |
| --- | --- | --- | --- |
| IDP scaling prefactor | 0.19 nm | **0.1927 nm** | Kohn et al. 2004 |
| IDP scaling exponent | 0.57 | **0.598** | Kohn et al. 2004 |
| CS persistence length | 4.0 nm | **10.3 nm** (range 8-12.7) | see below |
| CS contour per disaccharide | 1.0 nm | **0.93 nm** (range 0.91-0.95) | X-ray diffraction |
| Extended peptide per residue | 0.35 nm | 0.35 nm | textbook beta rise |
| Brevican chain size | ~44 disaccharides | unchanged, still secondary | see caveat |

**IDP scaling.** Kohn et al. 2004 PNAS, "Random-coil behavior and the
dimensions of chemically unfolded proteins": SAXS on 28 polypeptides,
best-fit exponent **0.598 +/- 0.028** (r^2 = 0.988), 26 of 28 on the
power law. https://pmc.ncbi.nlm.nih.gov/articles/PMC515087
The old 0.57 was not a published value. Note a later refit of the same
28 proteins gives nu = 0.62 +/- 0.01, R0 = 2.08 A, and argues denatured
proteins are *not* well described as Flory random coils
(https://pmc.ncbi.nlm.nih.gov/articles/PMC1544316). This only affects
the coil estimate, which is not what the conclusion rests on.

**CS persistence length -- the old value was badly wrong.** 4.0 nm is
roughly the hyaluronan figure, not chondroitin sulfate. Published CS
values cluster **8-13 nm**:
- 10.3 +/- 3.2 nm, coarse-grained Martini 3 model of CS-A, from
  orientation autocorrelation decay; earlier computational estimates
  11.2-12.0 nm; SANS estimate 12.7 nm at 0.01 w/w.
  https://pubs.acs.org/jctcce/article/22/5/2622/5071723/Coarse-Grained-Martini-3-Model-of-Chondroitin
- ~80 A (8 nm), described as "a naturally stiff polymer", in a
  mono/divalent salt-dependence study.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC3694629/
- Ionic-strength- and length-dependent expressions, coarse-grained GAG
  model covering chondroitin, CS and HA. https://pubmed.ncbi.nlm.nih.gov/15805173/

No direct single-molecule measurement of CS persistence length was
found; all of the above are simulation or scattering. Persistence length
is strongly ionic-strength dependent, so these are not strictly
comparable. **Note the direction of the error: a stiffer chain reaches
further, so the old 4.0 nm was the conservative mistake.** It is retained
as the floor of the sweep range rather than discarded.

**Contour length per disaccharide.** Helical axial rise from X-ray
fibre/crystal diffraction, not 1.0 nm:
- 0.913 nm per disaccharide, chondroitin 4-sulfate calcium salt,
  three-fold symmetry. https://pubmed.ncbi.nlm.nih.gov/624710/
- 0.95 nm, three-fold helix of chondroitin 6-sulfate and dermatan
  sulfate (two-fold: 0.93 and 0.96 nm).
  https://www.sciencedirect.com/science/article/abs/pii/0006291X7391139X
- 0.93 nm, eight-fold dermatan sulfate helix.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC1177740/

0.93 nm is used. This is a *crystallographic* rise; a solvated chain in
a WLC model is the same contour by convention, but the two are not
identical concepts and the ~7% shortening versus the old value is well
inside the persistence-length uncertainty anyway.

**Chain size remains the weakest input.** ~44 disaccharides (~22 kDa)
still traces only to a secondary review. This is why `reach.py` sweeps
20-60 disaccharides rather than quoting one figure.

### What changed in the answer

Nothing qualitative, and the margin got larger:

| | Old (unsourced) | Best-sourced | Worst case over full range |
| --- | --- | --- | --- |
| Chain reach, 44 disacch. | 17.9 nm | **25.2 nm** | -- |
| Worst corner (lp 4.0, rise 0.91, n=20) | -- | -- | **10.7 nm** |
| vs extended linker (d=18, 6.3 nm) | 2.8x | **4.0x** | **1.7x** |
| Covers the site? | yes | yes | **yes** |

`reach.sensitivity_sweep()` evaluates the corners of the sourced ranges.
The chain clears a fully extended 18-residue linker at **every** corner,
including the deliberately pessimistic one. The conclusion therefore does
not depend on the constants -- which is the only reason it is safe to
state it while the constants still carry this much uncertainty.

## 5a. The linker coil formula -- FIXED (2026-11-28)

`peptide_coil_reach` used to evaluate Kohn et al.'s radius-of-gyration
scaling law as `sqrt(6) * 0.1927 * N^0.598`. Two defects:

1. `sqrt(6) * Rg` is the **ideal-chain** conversion. With an
   excluded-volume exponent (nu = 0.598) the ratio is ~6.3, not 6.
   Worth a couple of percent.
2. The real problem: **Kohn's law describes the radius of gyration of an
   entire denatured protein of N residues.** Applying it to an
   18-residue *internal* segment of a folded protein extrapolates far
   below the fitted range and asks for a different quantity -- an
   internal segment has both ends tethered to the surrounding structure,
   which constrains it differently from a free chain.

**The fix** removes the Kohn dependence entirely and models the linker as
a **worm-like chain**, the same model already used for the CS chain, with
a polypeptide persistence length. One physical model for both polymers,
no extrapolation.

| Constant | Value | Source |
| --- | --- | --- |
| Peptide persistence length | **0.4 nm** (range 0.3-1.0) | see below |

Single-molecule force spectroscopy on cNup153 gives **0.39 +/- 0.14 nm**;
simulation from backbone dihedral preferences gives ~0.4 nm, with a
ubiquitin value of 0.39 nm matching AFM measurements
(https://eprints.whiterose.ac.uk/id/eprint/152139/1/gdpRevised.pdf,
https://pmc.ncbi.nlm.nih.gov/articles/PMC3000487/). Reported values run
to ~1.0 nm depending on method and solvent, and titin's PEVK segment
spans 0.3-2.3 nm, so the range is swept rather than trusted.

Effect at d = 18:

| Estimate | Value |
| --- | --- |
| Kohn (deprecated) | 2.66 nm |
| WLC, lp = 0.4 nm | **2.17 nm** |
| WLC across lp 0.3-1.0 | 1.90 - 3.26 nm |
| fully extended | 6.30 nm |

**No published conclusion changes**, because the shielding argument rests
on the extended case and never used this function. `peptide_coil_reach_kohn`
is retained, unused, so the comparison above stays reproducible.

### Why it was fixed now rather than later

The extended-linker bound is only a valid worst case while the extended
linker is *shorter* than the chain's reach. Past that crossover it
exceeds the chain and `covers_site` reports False -- not because the
chain cannot reach, but because a long linker is never straight. Beyond
the crossover the coil estimate is the physically relevant number.

| Chain size | Reach | Crossover |
| --- | --- | --- |
| 20 disaccharides | 14.3 nm | d ~ 41 residues |
| 44 disaccharides | 25.2 nm | d ~ 72 residues |
| pessimistic corner | 10.7 nm | **d ~ 30 residues** |

Brevican's d = 18 sits below even the pessimistic 30, which is exactly
why the broken formula never mattered there. Versican's GAG domains span
2742 residues against brevican's 291, so candidate separations beyond 30
are likely and the coil path becomes load-bearing. `reach.extended_bound_is_informative()`
reports whether the extended bound can still be quoted for a given
separation.

## 5b. The ChABC residual stub -- composition corrected (2026-12-01)

The stub reach is this project's main false-negative risk: if the glycan
ChABC leaves behind can still span the linker to the cleavage bond, a
null result in the ChABC-first arm is uninformative rather than evidence
against H1. It had been quoted as **2.67 nm** in HYPOTHESES.md as prose,
computed by hand as `cs_chain_reach(3)` -- three CS disaccharides -- and
it was not in the code and not tested. It is now
`reach.chabc_stub_reach()` with cases in `tests/test_verified_facts.py`.

**The composition was wrong.** Chondroitinase ABC leaves a
**hexasaccharide**, and only a third of it is chondroitin:

| Part | Sugars | Why it survives |
| --- | --- | --- |
| Linkage region, GlcA-Gal-Gal-Xyl-O-Ser | **4** | not chondroitin, not a chondroitinase substrate, so no amount of exolyase processivity removes it |
| One unsaturated CS disaccharide, dehydrated at the terminal GlcA | **2** | left by the beta-elimination mechanism |

The hexasaccharide is the predominant species, ~90% of linkage-region
variants after ChABC depolymerisation, with longer variants also
present. Chondroitinase **AC** instead leaves the bare linkage
tetrasaccharide; a bikunin-type linkage missing one Gal leaves a
pentasaccharide. Sources:
https://pmc.ncbi.nlm.nih.gov/articles/PMC4288262/,
https://pmc.ncbi.nlm.nih.gov/articles/PMC10424144/,
https://www.mcponline.org/article/S1535-9476(21)00047-5/fulltext

**The number survived the correction exactly, and that is a
coincidence.** Six monosaccharides and three CS disaccharides have the
same sugar count, so with a per-sugar rise of 0.93/2 = 0.465 nm the
contour is identical and the reach is 2.670 nm either way. The old model
was right by arithmetic accident, not by physics. A test now asserts the
equality so that if any constant change breaks the coincidence, it is
reported rather than allowed to drift.

**Rise is now quoted per monosaccharide**, since two thirds of the stub
is not a CS helix. Applying the CS helical rise to the linkage region is
an **assumption**, flagged in the function's return value. It is the
weakest part of this estimate and no measured rise for the linkage
region was found.

### What the correction bought: the number is robust where the chain's is not

| Species | Sugars | Contour | Reach | Reach/contour |
| --- | --- | --- | --- | --- |
| Tetrasaccharide (chondroitinase AC) | 4 | 1.86 nm | **1.81 nm** | 0.97 |
| Pentasaccharide (bikunin-type) | 5 | 2.33 nm | **2.24 nm** | 0.96 |
| **Hexasaccharide (ChABC)** | 6 | 2.79 nm | **2.67 nm** | 0.96 |
| Octasaccharide (longer variant) | 8 | 3.72 nm | **3.51 nm** | 0.94 |

Every stub is **effectively a rigid rod** -- contour far below any
persistence length in the module -- so the worm-like chain correction
costs 3-6% and the stub reach barely depends on persistence length. This
is the opposite of the full-chain case, where the WLC model does the
work. **So the stub number does not rest on the most uncertain constant
in this repository**, which is worth knowing given that CS persistence
length spans 8-13 nm across methods and was wrong by a factor of 2.5
until section 5 was written.

### The experimental finding: chondroitinase AC is the cleaner control

Against brevican's d = 18 linker (extended 6.30 nm, coil 2.17 nm):

| Species | Stub reach | vs coil | Verdict |
| --- | --- | --- | --- |
| Tetrasaccharide (**AC**) | 1.81 nm | **0.83x** | **cannot reach the bond** |
| Pentasaccharide | 2.24 nm | 1.03x | ambiguous, marginal |
| Hexasaccharide (**ABC**) | 2.67 nm | 1.23x | **ambiguous** |
| Octasaccharide | 3.51 nm | 1.62x | ambiguous, worse |

No stub reaches a fully **extended** linker, so none of this is fatal.
But the ChABC stub clears the **coil** estimate, which is the physically
relevant one at this separation -- hence the standing warning that the
ChABC-first arm tests "chain truncated", not "chain absent".

**And chondroitinase AC leaves a stub that clears neither.** It is
therefore the better chain-removal control for this specific question,
which was not previously noticed anywhere in the project.

**The caveat, and it is real.** AC and ABC are not interchangeable: ABC
accepts both uronic acid epimers and so handles dermatan-sulfate-like
IdoA-containing regions that AC cannot cleave. Substituting AC would
leave any such regions intact, which is a different incompleteness
rather than a cleaner experiment. The honest statement is that **AC is
the better control for stub length and a worse one for chain coverage**,
and the two enzymes should be run as separate arms rather than one
replacing the other. Neither substitutes for a genuinely chain-free
background -- a xylosyltransferase-null line or a Ser-to-Ala mutant.

---

## 6. Numbering conflict -- RESOLVED (2026-11-25)

**It was a precursor-versus-mature numbering artifact. There is no
biological conflict, and d = 18 in both species.**

First, a bookkeeping correction: the rat accession cited in earlier
drafts of this file, **Q63351, does not exist** -- the REST endpoint
returns an empty record. Rat brevican is **P55068** (883 aa). Bovine is
**Q28062** (912 aa).

Seidenbecher et al. number from the **mature** protein, i.e. after the
22-residue signal peptide. The cleavage-site papers number from the
**precursor**. Adding 22 to every site Seidenbecher reports maps all four
onto serines in the rat precursor, with contexts homologous to the human
hits:

| Seidenbecher (mature) | + 22 = rat precursor | Residue | Context | Human equivalent |
| --- | --- | --- | --- | --- |
| Ser-391 | 413 | **S** | `EDGGGGSSTPEDP` | **Ser418** (identical context) |
| Ser-524 | 546 | **S** | `VGGETGSPELSGV` | -- |
| Ser-528 | 550 | **S** | `TGSPELSGVPRER` | Ser575 (`TGGPELSGVPRGE`) |
| Ser-539 | 561 | **S** | `EREEAGSSSLEDG` | Ser587 (`ESEETGSSEGAPS`) |

Four for four. For comparison, rat precursor residue 391 -- the position
the old reading assumed -- is **alanine**, not serine, which is what made
the original interpretation impossible.

UniProt independently confirms the mapping. All three species carry a
curated CS attachment site at the homologous position:

| Species | Accession | Length | CS site (`O-linked (Xyl...)`) | Cleavage | **d** |
| --- | --- | --- | --- | --- | --- |
| Human | Q96GW7 | 911 | **Ser418** | Glu400-Ser401 | **+18** |
| Bovine | Q28062 | 912 | **Ser418** | -- | -- |
| Rat | P55068 | 883 | **Ser413** | Glu395-Ser396 | **+18** |

The offset between rat and human is a constant **5** across this whole
region -- it holds for the cleavage bond (395 to 400), for the CS site
(413 to 418), and for the annotated phosphoserine (413 to 418) alike.
The attachment-site context `EDGGGGSSTPEDP` is **identical in all three
species**, which is why the alignment needs no gap handling here.

Yamada's bovine sites 418/576/588 likewise map to human 418/575/587;
the one-residue drift in the latter two is the 912-versus-911 length
difference.

**So d = 18, not "4 or 18".** The earlier range was an artifact of the
mixed conventions and should no longer be reported. The prediction was
robust either way, but it is now a single number.

## 7. Is Ser418 really a CS site? -- RESOLVED, yes

**UniProt Q96GW7 annotates Ser418 directly as:**

    FT   CARBOHYD        418
    FT                   /note="O-linked (Xyl...) (chondroitin sulfate) serine"
    FT                   /evidence="ECO:0000269|PubMed:25326458,
    FT                   ECO:0000269|PubMed:37453717"

Three things to read off that record. It specifies **Xyl**, the xylose
that initiates a GAG chain -- not the GalNAc-type O-glycosylation that
the earlier objection in this section correctly warned about. It names
**chondroitin sulfate** explicitly. And `ECO:0000269` is the experimental
evidence code, cited to **two independent papers** (PubMed 25326458 and
37453717), not a sequence-similarity prediction.

The earlier concern in this section was methodologically right -- an
unqualified "O-glycosylation" annotation really is not evidence of GAG
attachment -- but it was reading a weaker annotation than the one that
now exists.

### Which species the evidence is actually in

An earlier version of this section implied rat Ser413 carried independent
experimental evidence for CS attachment. **It does not.** The evidence
codes, read from the flat files:

| Annotation | Human Q96GW7 | Rat P55068 | Bovine Q28062 |
| --- | --- | --- | --- |
| CS attachment (`CARBOHYD`) | **ECO:0000269** -- experimental, 2 papers | ECO:0000250 -- by similarity to human | ECO:0000250 -- by similarity to human |
| Phosphoserine (`MOD_RES`) | ECO:0000250 -- by similarity to rat | **ECO:0007744** -- high-throughput MS, PubMed 22673903 | by similarity |

So the CS attachment site is experimentally supported **in human only**,
and propagated to rat and bovine by homology. The phosphorylation is
experimentally supported **in rat only** (and by a large-scale
phosphoproteomics screen, a class of data with known per-site
false-positive rates), propagated to human by homology.

**Consequence for the "competing modification" idea.** Ser418 has one
hydroxyl, so a phosphate and a xylose cannot occupy it simultaneously on
the same molecule -- that part is simple chemistry. But the two
modifications have **never been experimentally observed in the same
species**, let alone the same sample. Any claim that phosphorylation
regulates CS occupancy at this residue is therefore a cross-species
inference stacked on a high-throughput screen, and should be labelled
speculation, not a finding. It remains a reason to doubt that occupancy
is 100%, which is all section 8 needs from it.

**What was actually verified, and what was not.** The annotation and its
evidence code were read directly from the UniProt flat file
(https://rest.uniprot.org/uniprotkb/Q96GW7.txt) -- that part is
first-hand. **PubMed 37453717 itself has not been retrieved or read.**
So the current standing of the claim is: UniProt's curators assert
experimental evidence for CS attachment at Ser418, and we have confirmed
that they assert it. We have not independently confirmed what the
underlying experiment was, how many peptides supported the site, or
whether it was a site-specific assignment or a chain-level one. Read that
paper before the claim goes into a submission.

**Remaining gap, narrower than before:** still no site-directed
mutagenesis of brevican's attachment sites, unlike biglycan or
neuroglycan C. The claim now rests on a curated experimental annotation
plus cross-species conservation rather than on sequence prediction
alone, which is a real strengthening, but mutagenesis would be the
definitive test. The pattern-matching code in `find_sites.py` is now best
understood as *reproducing* a known site, not predicting one -- which is
what makes it usable as a screen for versican.

## 8. Occupancy caps the effect size

Brevican is a "part-time" proteoglycan: much of it in brain carries no
GAG chains at all, and the glycanated form carries only 1-3.
https://www.researchgate.net/publication/15053768_Molecular_cloning_of_Brevican_a_novel_brain_proteoglycan_of_the_aggrecanversican_family

Shielding can only act on molecules actually bearing a chain at Ser418.
The ceiling on any ChABC-first effect is that occupancy fraction, which
no source opened so far reports. Give the magnitude as a range.

## 9. Versican cleavage sites, for when those targets are enabled

- Glu441-Ala442, GAG-beta domain, V1 enumeration; equals Glu1428-Ala1429
  in V0. Generates the DPEAAE neoepitope. Cleaved by ADAMTS-1 and
  ADAMTS-4: https://www.jbc.org/article/S0021-9258(19)34463-1/fulltext
- GAG-alpha domain site at residue 405, V2/V0 enumeration. Sources
  disagreed on the P1' residue: "Glu405-Gln406" in one review,
  "E405-A406" in another (https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8233476/).
  **RESOLVED (2026-11-28) by reading the sequence.** Positions 405/406
  are **Glu-Gln** in both P13611-1 (V0) and P13611-3 (V2):

        V2 405,406 = E Q
        V0 405,406 = E Q

  So "Glu405-Gln406" is correct and "E405-A406" is inconsistent with the
  sequence -- there is no alanine at 406 in either enumeration. Note the
  two enumerations coincide here because V2's only deletion starts at
  1336, well downstream. `cleavage_expect` can now be set to "EQ".

  This did not need an alignment or a literature search. Two reviews
  disagreed, and the protein sequence settled it in one lookup -- which
  is the general lesson of section 6 restated.
- Isoform composition -- V0: GAG-alpha + GAG-beta; V1: GAG-beta; V2:
  GAG-alpha; V3: neither:
  https://journals.sagepub.com/doi/10.1369/00221554251331271

## 10. The finding that may invert the hypothesis for versican

"Docking of ADAMTS5 with two N-terminal GAG chains of versican-V1 via its
ancillary domain is required for versican processing at Glu441-Ala442."
https://pmc.ncbi.nlm.nih.gov/articles/PMC4183820/

If chains are required for cleavage rather than obstructing it, removing
them should reduce cleavage. Shown for ADAMTS5, not ADAMTS-4 -- that gap
matters and should not be glossed.

### The gap is closed: it was shown for ADAMTS-4 in 2006 (added 2026-12-13)

Miwa HE, Gerken TA, Hering TM, "Effects of covalently attached
chondroitin sulfate on aggrecan cleavage by ADAMTS-4 and MMP-13",
*Matrix Biology* 2006;25(8):534-545.
https://doi.org/10.1016/j.matbio.2006.07.004
DOI resolved 2026-12-13; Crossref lists no retraction or notice.

**The finding.** Chondroitinase ABC-treated cartilage aggrecan was
cleaved by ADAMTS-4 (p68) **less efficiently than CS-substituted
aggrecan within the CS-2 domain.** So CS is not merely tolerated at
that site -- removing it reduces cleavage.

**Two independent routes to CS-deficient substrate**, which is what
makes it more than a chondroitinase artefact: CS-deficient full-length
recombinant aggrecan was produced *either* by chondroitinase ABC
treatment *or* by expression in the xylosyltransferase-deficient
CHO-pgsA745 cell line. A cell line that cannot start a GAG chain is not
an enzyme treatment, and the two agree.

**And a specificity control.** MMP-13 also cleaves preferentially within
the CS region, but by an apparently CS-independent mechanism. So the
effect is a property of ADAMTS-4, not a general consequence of
stripping CS.

**Why this matters here.** H2's basis was the ADAMTS5/versican docking
result, with the caveat above that it was shown for the wrong enzyme.
**Miwa is ADAMTS-4 itself.** The enzyme gap is closed. H2 no longer
depends on a cross-enzyme extrapolation, and it was published in 2006 --
twenty years before this repository was written.

**It was missed once.** That is the reason it is recorded at this
length.

### What Miwa does NOT show, and an error this corrects

An argument circulated in planning that Miwa shows the *opposite* sign
at the interglobular domain -- that removing CS there *increases* IGD
cleavage, making the direction site-specific and leaving room for H1 at
a bond in the interglobular position, such as brevican's.

**That is not what the paper reports.** Its IGD result is about keratan
sulfate, not chondroitin sulfate: keratanase-treated aggrecan showed
**reduced** IGD cleavage, and when both CS and KS were removed, IGD
cleavage was **restored**. The authors read this as KS in the IGD
competing with CS for ADAMTS-4 (p68) binding.

So there is no clean "CS obstructs the IGD" finding in Miwa. Both of its
CS results point the same way -- toward chains assisting ADAMTS-4 -- and
the IGD result is a competition effect between two different glycans.

**Consequence: the site-specificity escape for H1 is weaker than it was
stated to be, and the argument in PICTURE.md 6 is correspondingly
stronger.** If a genuine CS-blocks-at-the-IGD result exists, it is in
some other paper and has not been found.


## 11. ADAMTS-4 degrades phosphacan and neurocan -- C1 was wrong (2026-12-13)

**This repository asserted that ADAMTS-4 cannot cleave phosphacan
because phosphacan is not a lectican. That inference is invalid, and the
specific claim is false.**

The correction is not in a paper this project had missed. It is in
**Tauchi et al. 2012** -- the paper the brevican cleavage result, and
much of the project's rationale, already rests on.

"The endogenous proteoglycan-degrading enzyme ADAMTS-4 promotes
functional recovery after spinal cord injury." Tauchi R, Imagama S,
Natori T, Ohgomori T, Muramoto A, Shinjo R, Matsuyama Y, Ishiguro N,
Kadomatsu K. *Journal of Neuroinflammation* 2012;9:53.
https://doi.org/10.1186/1742-2094-9-53
DOI resolved 2026-12-13; Crossref lists no retraction or notice.

### What the paper shows

Figure 2 reports cleavage of brevican (A), neurocan (B) and phosphacan
(C) by human recombinant ADAMTS-4. **ADAMTS-4 degraded all three.**
Heat-denatured ADAMTS-4 and ADAMTS-13 did not.

Method, as read from the paper: proteoglycans grossly purified from
adult rat whole-brain homogenate on DEAE Sepharose; 1 uM recombinant
human enzyme in 10 mM Tris-HCl, 0.15 M NaCl, 10 mM CaCl2; 3 h at 37 C;
SDS-PAGE and Western blot probed with anti-brevican, anti-neurocan and
anti-phosphacan antibodies.

Controls: heat-inactivated ADAMTS-4 (95 C, 30 min), ADAMTS-13 both
active and heat-inactivated as a non-aggrecanase negative, and an
untreated lane.

### Why the general inference fails too

ADAMTS-4's substrate range is not confined to lecticans. Reported
substrates include COMP, decorin, fibromodulin, biglycan, fibronectin
and matrilin-3 alongside aggrecan, brevican and versican. So "is it a
lectican" is a pattern in ADAMTS-4's preferences, **not a test of
whether it is a substrate**, and must not be used as one again.

Matrilin-3 and the cleavage motif: Hills R, Mazzarella R, Fok K, Liu M,
Nemirovskiy O, Leone J, et al., "Identification of an ADAMTS-4 Cleavage
Motif Using Phage Display Leads to the Development of Fluorogenic
Peptide Substrates and Reveals Matrilin-3 as a Novel Substrate."
*J Biol Chem* 2007;282(15):11101-9.
https://doi.org/10.1074/jbc.M611588200
DOI resolved 2026-12-13; no retraction or notice.

### What this does NOT establish, stated before anyone uses it

1. **No cleavage site was mapped** for brevican, neurocan or phosphacan
   in Tauchi 2012. "Degrades" and "has a mapped scissile bond" are
   different claims. **G1 stands**: neurocan still has no residue-level
   ADAMTS-4 site, so it still cannot enter the geometry analysis. What
   changes is that G1's premise is now stronger -- neurocan is a
   demonstrated substrate whose bond is unplaced, not a presumed one.
2. **The preparation was "grossly purified" whole-brain extract**, not
   purified single proteoglycans. The ADAMTS-13 control argues against
   generic proteolysis, but an indirect route in a crude extract is not
   excluded.
3. **1 uM enzyme for 3 h is a high dose.** In vitro degradation at that
   concentration does not establish physiological relevance.
4. **An internal inconsistency in the paper**, noted so it is not
   inherited silently: the DEAE elution is given as 2 M NaCl in Methods
   and 1 M NaCl in Results.

### The in vivo half of the same paper, recorded 2026-12-23

This repository has used Tauchi 2012 only for its Figure 2 cleavage
result. **The paper's other half is a therapeutic delivery experiment,
and the project has been reasoning without it.**

Tauchi infused ADAMTS-4 intrathecally into contused rat spinal cord and
reported a BBB locomotor improvement with enhanced axonal sprouting.
Secondary sources describe the improvement as comparable to ChABC
infusion; that comparison has not been read in the primary and is
flagged as unverified.

**Why it matters here.** ADAMTS-4 is not only an endogenous enzyme whose
absence changes outcomes. It has been delivered as an agent and reported
to work. That is the premise the whole ordering question depends on, and
until today it was assumed rather than cited.

**The delivery path continued after 2012**, found 2026-12-23, none of it
read in the primary:

- **Lemarchant et al. 2014** -- tPA stimulates proteoglycan clearance via
  ADAMTS-4 activation, with reported regeneration and functional
  recovery. A second route: activate the endogenous enzyme rather than
  infuse it.
- **Lemarchant et al. 2016** -- anti-inflammatory effects of ADAMTS-4 in
  mouse ischemic stroke.
- **Griffin et al. 2020**, *Exp Neurol* -- astrocyte-selective
  **AAV-ADAMTS4** gene therapy combined with hindlimb rehabilitation,
  reported better than either alone.
  https://www.biorxiv.org/content/10.1101/797696v1.full

**No independent replication of Tauchi's in vivo result was found.** The
field built on it rather than re-testing it. That is worth stating
plainly, because the project's rationale rests on an unreplicated
functional result.

**A consequence for the ordering question, not yet resolved.** Griffin's
delivery route is AAV, which gives sustained expression rather than a
bolus. If that is the realistic delivery path, "which enzyme first"
becomes "co-expression timing", which is a different question from the
one `PREREGISTRATION.md` registers. Logged as an open framing issue.

### Consequences inside this repository

- The **Phosphacan** row of the substrate table in `HYPOTHESES.md` was
  wrong and is corrected.
- **C1** overstates the ceiling. Two of the molecules it counted as
  unreachable are ADAMTS-4 substrates. Rewritten.
- **NG2/CSPG4 rests on the same invalid inference** and has not been
  checked either way. It is now **G14**, a gap, not a claim. C1's
  ceiling currently has no verified member.
- **HT-a (disjoint substrate coverage) is weaker than written.** On a
  lectican, both enzymes act on the *same molecule* -- ChABC on the
  chains, ADAMTS-4 on the core -- so the targets are disjoint only by
  site, not by molecule, and interaction between the two sites is
  precisely what H1 and H2 are about. HT-a's "no interaction term"
  therefore does not hold on the shared substrates. It applies only
  where the molecules genuinely differ, and phosphacan has now left
  that set.


## 12. ADAMTS-4 cleaves NG2. C1 is dead. (2026-12-13)

**The last member of C1's ceiling is gone, and C1 with it.**

Jiang C, Qiu W, Yang Y, Huang H, Dai Z-M, Yang A, Tang T, Zhao X, Qiu M,
"ADAMTS4 Enhances Oligodendrocyte Differentiation and Remyelination by
Cleaving NG2 Proteoglycan and Attenuating PDGFR-alpha Signaling",
*Journal of Neuroscience* 2023;43(24):4405-4417.
https://doi.org/10.1523/JNEUROSCI.2146-22.2023
PMID 37188512, PMCID PMC10278682. DOI resolved 2026-12-13; Crossref
lists no retraction or notice.

**What it reports.** During OPC differentiation, NG2 is cleaved by
ADAMTS-4, which is strongly upregulated in differentiating OPCs and
downregulated in mature myelinating oligodendrocytes. **Genetic ablation
of *Adamts4* impedes NG2 proteolysis**, raising PDGFR-alpha signalling
and impairing oligodendrocyte differentiation and axonal myelination in
mice of both sexes.

Independently summarised in a spinal-cord-injury review: during NG2 glia
differentiation, ADAMTS-4 expression increases, leading to shedding of
NG2/CSPG4 (Kabdesh I, Bilalova A, Mukhamedshina Y, Chelyshev Y,
"NG2 Glia and Cellular Crosstalk in Health and Disease: Focus on Spinal
Cord Injury", *Pathophysiology* 2026;33(2):38,
https://doi.org/10.3390/pathophysiology33020038; DOI resolved
2026-12-13).

### Every molecule in the substrate table is an ADAMTS-4 substrate

| Molecule | Status |
| --- | --- |
| NG2 / CSPG4 | **cleaved** -- Jiang 2023, knockout impedes proteolysis |
| Neurocan | **degraded** -- Tauchi 2012 (METHODS.md 11); site unmapped (G1) |
| Phosphacan | **degraded** -- Tauchi 2012 (METHODS.md 11); site unmapped |
| Versican | cleaved, site mapped |
| Brevican | cleaved, site mapped |

**C1 claimed the therapy reaches a minority of scar CSPG. The opposite
is true: ADAMTS-4 reaches all of it.** C1 is not weakened, unsupported
or untested. It is false, and it was false when written.

### How this was missed, recorded so the lesson survives

The claim was never tested, only inferred -- first from "not a lectican"
(refuted by phosphacan), then from "transmembrane, no G1/G3" (refuted by
syndecan-4, ADAMTS1 and ADAMTS4 cleave it:
https://doi.org/10.1016/j.biocel.2008.08.014). **Three separate
architectural arguments, all wrong.**

It also survived a literature search on 2026-12-13 that used
matrix-biology terms -- substrate, cleavage, digestion, proteoglycanase.
The answer is in the **developmental neuroscience** literature, framed
as myelination and OPC differentiation, where NG2 proteolysis is a
signalling step rather than matrix turnover. A substrate question can
live in a field that never uses the word substrate.

### What this does to the project, in both directions

**Against the current framing.** HT-a (disjoint substrate coverage) is
dead. There is no scar CSPG that only ChABC can touch, so "complementary
targets, no interaction term" has no molecules left to stand on.

**For the therapy.** The rationale shifts from complementary *molecules*
to complementary *parts of the same molecule*: ADAMTS-4 cuts cores and
leaves the CS chains attached to released fragments, which are still
inhibitory through PTP-sigma; ChABC removes those chains and leaves the
cores. Each enzyme leaves behind exactly what the other removes. That is
a cleaner rationale than the one it replaces, and it was available all
along.

**And a second, unconsidered route to benefit.** Jiang reports ADAMTS-4
cleavage of NG2 *promoting* oligodendrocyte differentiation and
remyelination. That is a benefit in CNS tissue arising from NG2
cleavage, independent of lectican core cleavage and of inhibition
removal. Nothing in this repository anticipated it. It also means
ADAMTS-4's effects are not confined to clearing inhibition -- it
modulates PDGFR-alpha signalling -- which belongs in any discussion of
off-target consequences.

**Found by the user, not by the searches run here.**
