# Open gaps

Questions that block work, with what has already been checked so nobody
repeats it. One entry per gap.

`METHODS.md` records provenance of what *is* known. `HYPOTHESES.md`
records competing mechanistic claims and the experiments that would
settle them. **This file records what is missing.**

Each entry states the blocker, what was searched, and what would close
it. A gap with a confirmed negative search result is more useful than an
unexamined one -- it becomes a finding rather than an absence.

---

## G1 -- No mapped ADAMTS-4 cleavage site on neurocan

**Status: certified gap. Three independent searches, 2026-11-28.**

Neurocan (human **O14594**, gene CSPG3) is a lectican and a major
astrocyte-derived component of the glial scar, with onset 3-4 days post
injury and a peak at 8-14 days. For a scar-directed therapy it is
arguably a higher-priority substrate than brevican. It cannot be
analysed here.

**The blocker.** Every number this project produces derives from `d`,
the residue separation between a cleavage bond and the nearest CS
attachment site. Without a mapped cleavage site there is no `d`, and no
analysis is possible -- not a weaker analysis, none.

**What the searches found.**

- Multiple reviews state neurocan **is** cleaved by ADAMTS-4 (and
  ADAMTS-5, ADAMTS-12). The proteolysis is not in doubt.
- **No review or primary source gives a residue-level position** for an
  ADAMTS-4 cut on neurocan.
- The well-characterised neurocan cleavage is **MMP-2's, at
  Met638-Leu639**, generating the neurocan-130 and neurocan-C fragments.
  Different enzyme; cannot substitute.
- One source refers to "a neurocan site cleaved by recombinant ADAMTS-1
  and ADAMTS-4" without giving its position.

**Not yet exhausted.** The review most likely to contain it is
"Hyalectanase Activities by the ADAMTS Metalloproteases"
(https://pmc.ncbi.nlm.nih.gov/articles/PMC8000579/), which has a
dedicated neurocan section whose figures were not retrieved. Primary
literature from the Fosang or Tully groups is the next place to look.

**What closes it.** One residue pair. Then neurocan becomes a
`targets.py` entry and runs with no code changes.

**Do not** add neurocan to `targets.py` with an inferred or
homology-guessed site. METHODS.md 6 documents what a plausible-looking
wrong residue number costs this project.

---

## G2 -- The motif rule misses a real attachment site

**Status: discovered 2026-11-28 by the versican scan. This one is a
correction, not an absence.**

The site rule's motif component -- serine adjacent to glycine, either
order -- was treated as settled, inherited from Seidenbecher et al. and
not in question. The versican scan shows it is **not sufficient as a
necessary condition**.

UniProt curates **seven** CS attachment sites on versican P13611. One of
them, **Ser2247**, has no adjacent glycine at all:

    2247 context:  RPTIQE S DTELLF
                       ^^^ ^ ^^^
                   Glu2246  Asp2248

The motif scan therefore cannot find it, at any acidic threshold. A real,
curated, CS-bearing serine sits outside the rule's reach entirely.

**Consequence.** `find_sites.py` has a **false-negative mode that no
threshold adjustment can fix**, because the miss happens before the
acidic filter is reached. Any statement of the form "the nearest
attachment site is N residues away" is really "the nearest site *that
matches this motif*", and the true nearest site may be closer and
unmatched. That direction of error is **not** conservative for the
shielding hypothesis in general, and must be stated whenever `d` is
quoted.

**RESOLVED IN PART by a systematic survey (2026-11-28).** The paper
behind Ser2247 was read: Toledo et al. 2020, Glycobiology 30:989-1002
(PMID 32337544, PMC7724742). It is a glycoproteomics study -- rVAR2
affinity purification, trypsin, strong anion exchange enrichment,
chondroitinase ABC to leave the linkage stub, then Orbitrap LC-MS/MS.
Sites are assigned to individual serines: 36 across 25 core proteins at
1% FDR, 8 of them on versican.

**The paper explicitly does not require Ser-Gly.** It states that CS
chains attach to serines adjacent to small residues -- "typically
glycine but occasionally alanine and serine" -- with nearby acidic
residues "rather common". Preferences, not requirements.

Note in passing that its workflow uses chondroitinase ABC precisely
because that enzyme leaves a linkage-region stub behind, which
independently confirms the caveat in HYPOTHESES.md that ChABC truncates
rather than removes chains.

So the motif rule was tested against every curated CS site in all four
lecticans:

| Protein | Curated sites | Satisfy Ser-Gly/Gly-Ser | Satisfy Ser + small (G/A/S) |
| --- | --- | --- | --- |
| Brevican Q96GW7 | 1 | 1 | 1 |
| Versican P13611 | 7 | 6 | 6 |
| Aggrecan P16112 | 7 | 7 | 7 |
| Neurocan O14594 | 2 | **1** | 2 |
| **Total** | **17** | **15/17 = 88%** | **16/17 = 94%** |

Two sites break the Ser-Gly rule, in **different proteins, annotated
from different papers**, so this is not one annotation's problem:

- **Neurocan Ser381**, context `DEGEIL`**S**`AEGPPV` -- Ser-**Ala**. No
  glycine, but it satisfies the paper's broader criterion exactly as
  that criterion predicts.
- **Versican Ser2247**, context `RPTIQE`**S**`DTELLF` -- flanked by Glu
  and Asp. Fails **both** rules, and is the only one of 17 to do so.

**Conclusions.** The motif is **not necessary**, confirmed independently
by neurocan Ser381 -- so this gap no longer depends on Ser2247 at all.
**Extending the rule to Ser + {Gly, Ala, Ser} would raise recall from
88% to 94%**, and is justified by the source paper's own stated
criterion rather than by fitting to a validation set. That is the
cheapest available improvement to `find_sites.py` and should be the next
change made to it.

Ser2247 remains the sole outlier and its status is still open. The paper
gives **no versican residue numbers in its text** -- they are in
Supplemental File 1, which was not retrieved -- and it reports no
per-site localisation score and no mutagenesis validation, while
explicitly noting site-assignment ambiguity for another protein (LAMC2
S803 vs S805). So Ser2247 may be genuinely exotic or may be a
localisation artifact.

### Supplemental File 1 retrieved and decoded (2026-11-28)

Supplemental File 1 was obtained and parsed directly (xlsx is a zip of
XML; no dependencies needed). Sheet 1 holds 546 rows of glycopeptide
identifications, 108 of them versican, with columns for accession,
`start res`, `end res`, `peptide`, and a Mascot-style `mod positions`
string carrying one character per residue.

Decoding that string gives the modified residue per peptide. **The
decoding independently reproduces 5 of UniProt's 7 versican sites exactly
-- 659, 1548, 1935, 1959, 2254 -- so it is sound.** The two it does not
reproduce are the two this entry was about.

**Ser2247 is very probably a UniProt annotation error.**

The relevant peptide is `GMRPTIQESDTELLFSGL`, residues 2239-2256. Its
modification string places the glycan at peptide position **16**, which
is protein residue **2254** -- and peptide position 9, which is Ser2247,
is explicitly **unmodified**:

    peptide   G  M  R  P  T  I  Q  E  S  D  T  E  L  L  F  S  G  L
    position  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18
    protein                        2247                    2254
    modified  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  3  0  0
                                    ^^^^                    ^^^^
                                 UniProt says             paper says

Ser2254 is `F`-**S**-`G` -- fully motif-compliant. UniProt cites **only
this paper** as evidence for Ser2247, and this paper's own data does not
support it. Ser1631 is a smaller discrepancy (the paper's data gives
1633) but UniProt also cites PubMed 36213313 for it, so that one may come
from the other source.

**So the specific example this entry was built on was wrong.** Ser2247,
the site presented as a curated CS attachment point lacking an adjacent
glycine, appears not to be a site at all.

### But the conclusion survives, on better evidence

The paper's data contains **other** sites that are genuinely
non-canonical and that UniProt did not curate:

| Site | Context | Ser-Gly? | Ser + small? |
| --- | --- | --- | --- |
| 1557 | `E`-S-`Q` | no | **no** |
| 2723 | `S`-S-`T` | no | yes |
| 2726 | `L`-S-`D` | no | **no** |
| 2767 | `S`-S-`G` | yes | yes |

Together with **neurocan Ser381** (`L`-S-`A`, a different protein from a
different paper), the motif is **not necessary** -- and now on three
independent examples rather than one mistaken one.

Caveat in the other direction: UniProt's curators chose not to annotate
1557, 2723 and 2726, possibly for good reason. This decoding is primary
data read by a third party, not curation, and should not be treated as
outranking UniProt's judgement. What it does establish firmly is the
narrow claim about Ser2247, where UniProt's sole cited source
disagrees with the annotation.

**Also resolved: the Ser659 question.** The paper's data *does* contain
Ser659 -- peptide `TEIELFPYSGDK`, residues 651-662 -- and 659 lies in
GAG-alpha (348-1335). So UniProt transcribed it correctly, and the
**paper's own prose is wrong** where it says its versican sites were "all
of them exclusively derived from the GAG-beta domain". Annotation right,
text loose.

**Action taken.** `targets.py` is NOT being changed to drop Ser2247. The
curated lists in this repository mirror UniProt, and silently diverging
from the source of record would be worse than carrying a flagged
discrepancy. The flag lives here.

**Evidence per site**, read from the flat file:

| Site | Papers |
| --- | --- |
| 659 | 32337544 |
| 1548 | 25326458, 32337544, 36213313 |
| 1631 | 32337544, 36213313 |
| 1935 | 36213313 |
| 1959 | 32337544, 36213313 |
| **2247** | **32337544 only** |
| 2254 | 36213313 |

So this gap rests on **one experimental paper**, PubMed 32337544, which
has not been read -- same class of caveat as G5. Two readings are open:
the motif really is not necessary, or that single annotation is wrong.
Both are worth knowing, and only reading the paper distinguishes them.
Note the motif rule is independently known to be **insufficient** (31
candidates called for 7 curated sites on V0), which does not depend on
Ser2247 at all.

**What closes it.** Read PubMed 32337544 to confirm Ser2247. Then either
a motif-independent scoring approach (see G3), or an explicit statement
of the recall limit measured against curated sites, every time `d` is
reported. The last is cheap and is now done -- `run_all.py` prints
recovered and missed curated sites per target.

---

## G3 -- Over-calling: the earlier framing here was wrong

**CORRECTION (2026-11-28).** Earlier versions of this entry reported
"precision" against the curated site lists -- e.g. "aggrecan calls 125
for 7 known, the worst precision yet". **That calculation is not
meaningful, and the conclusion drawn from it was wrong.**

Curated site lists are **incomplete lower bounds, not ground truth**.
Aggrecan carries roughly **100** CS chains; UniProt curates **7**. So
the 118 "extra" calls are not 118 false positives -- most of them are
probably real sites that nobody has annotated. Precision cannot be
computed without knowing the true site count, and for aggrecan the
curated set is off by more than an order of magnitude.

**What the counts actually look like against known chain numbers:**

| Protein | Called (acidic >=2) | Curated | Chains reported in the literature |
| --- | --- | --- | --- |
| Brevican | 4 | 1 | **1-3** |
| Versican V0 | 31 | 7 | **~15-23** (V1) |
| Aggrecan | 123 | 7 | **~100** |

Candidate counts track reported chain counts within a factor of about
1.3-2 across two orders of magnitude of glycanation. That is reasonable
calibration for a screen, **not** the heavy over-calling previously
claimed here. The apparent catastrophe was an artifact of comparing
against annotation coverage instead of biology.

**What survives, and it is the part that matters.** Recall against
curated sites IS measurable, because curated sites are real:

| Protein | Called (acidic >=2) | Recall vs curated | Note |
| --- | --- | --- | --- |
| Brevican, human | 4 | 1/1 | threshold fitted on Yamada's set |
| Brevican, rat | 7 | 4/4 Seidenbecher | independent test set |
| **Versican V0** | **31** | **5/7** | independent; misses 1631 (acidic=1) and 2247 (no motif) |
| Aggrecan | 123 | 7/7 | independent |
| Neurocan | 2 | **1/2** | independent; misses 381 (Ser-Ala, see G2) |

Full-pipeline recall across all four: **14/17**.

**The dangerous direction.** `d` is set by the *nearest* candidate, so a
false positive nearer the cut than the true nearest site makes `d`
smaller, which makes shielding look **more** likely. Over-calling biases
this project toward confirming its own hypothesis.

**It already happened.** On versican V0, cleavage at 1428:

| | Position | d |
| --- | --- | --- |
| Nearest **predicted** candidate | 1494 | **66** |
| Nearest **UniProt-curated** site | 1548 | **120** |

Ser1494 is **not** among UniProt's curated sites. Trusting the
prediction nearly halves `d`. Both values still clear the chain's reach
once the linker is modelled properly, so no conclusion flips here -- but
the bias is real and was caught only because versican has curated sites
to check against. Brevican's d = 18 rests on Ser418, which *is* curated,
so brevican is not affected.

**And raising recall made this worse, not better.** Adopting the
higher-recall Ser + {Gly, Ala, Ser} rule from G2 admits **Ser1446** on
versican V0 -- also uncurated -- which collapses `d` from 66 to **18**:

| Rule | brevican d | versican V0 d | pipeline recall |
| --- | --- | --- | --- |
| Glycine-only (**default**) | 18 | 66 | 14/17 |
| Ser + small (G/A/S) | 18 | **18** | 15/17 |
| Curated sites only | 18 | **120** | -- |

So the two goals pull in opposite directions: the better-recall rule
produces the worse `d`. `find_sites.py` therefore keeps **glycine-only
as the default** -- which is simultaneously the conservative choice,
since larger `d` makes shielding harder to claim -- while
`SMALL_RESIDUES` stays callable for discovery work where recall matters
more than `d`.

**Crucially, none of the three `d` values is known to be correct.**
Because curated lists are incomplete (see the correction above), Ser1446
and Ser1494 may be genuine unannotated sites. `run_all.py` now prints all
three so the spread is visible, and versican's `d` should be quoted as a
**range of roughly 18-120**, not a point.

**Candidate filters, cheapest first.**

1. **Curated annotation as a filter.** Report `d` twice: to the nearest
   predicted site and to the nearest curated site. Costs nothing and
   bounds the answer. **Do this now.**
2. **Cross-species conservation.** A real site should be conserved;
   brevican's Ser418 context is byte-identical across human, rat and
   bovine. A false positive probably is not. The sequences and the
   machinery are already here.
3. **Disorder requirement.** Already partly in place via the domain
   filter. UniProt's per-residue `REGION Disordered` annotations are
   finer-grained than the domain bounds currently used.
4. **Rank instead of threshold.** Score candidates (acidic count,
   conservation, disorder, local charge) and report ranked rather than
   binary. Removes the threshold-fitting problem of METHODS.md 4
   entirely.
5. **Glycoproteomics datasets** as experimental site lists, which would
   also help G2 and the occupancy question.

**What the V3 negative control showed.** Versican V3 carries neither GAG
domain, so any candidate in it is definitionally false. The motif scan
finds 4, and 2 survive acidic >= 2 (V3 379 and 502). Both map to V0 3120
and 3243 -- **outside** the 348-3089 GAG span, so the *domain filter*
rejects them. That is a clean demonstration that the domain filter, not
the acidic filter, is what prevents this class of false positive, and it
confirms the domain filter is part of the method rather than
housekeeping.

---

## G4 -- Occupancy, for every substrate

Fully stated in HYPOTHESES.md. Recorded here because it is the single
most valuable unknown and cannot be computed.

Brevican is a "part-time" proteoglycan carrying 1-3 chains when
glycanated across 4 candidate sites. Versican V1 reportedly carries far
more. **Neither per-site occupancy is published.** It is the ceiling on
any shielding effect, and a null experimental result is ambiguous
between "no shielding" and "nothing was glycanated" without it.

**What closes it.** ChABC-release plus quantitative MS of the
site-containing peptide, in the same material as the cleavage assay.

---

## G5 -- PubMed 37453717 has not been read

The Ser418 CS annotation cites two experimental papers, PubMed 25326458
and 37453717. **Neither has been retrieved.** What is verified is that
UniProt's curators assert experimental evidence; what the experiments
were, how many peptides supported the site, and whether the assignment
was site-specific or chain-level are all unknown.

Brevican's entire attachment-site claim rests on these two papers. Read
them before any submission. ~30 minutes.

---

## G6 -- Which `d` is right for versican, and the model's distance regime

The versican scan produced separations far larger than brevican's:

| Target | d | Extended linker | Extended bound usable? |
| --- | --- | --- | --- |
| Brevican | 18 | 6.3 nm | yes, at every chain size |
| Versican V1 / V0 | 66 | 23.1 nm | **no at n=20**, marginal at n=44 |
| Versican V2 | 161 | 56.3 nm | **no at any chain size** |

At brevican's d = 18 the fully extended linker is a valid worst case and
carries the argument. **At versican's distances it is not** -- it exceeds
the chain's reach, so `covers_site` reports False for reasons of
arithmetic rather than biology. A 66-residue linker is never straight.

The coil estimate is the physically relevant figure there, and it still
clears comfortably:

| d | Coil (lp 0.4 nm) | vs chain n=20 | vs chain n=44 |
| --- | --- | --- | --- |
| 66 | 4.26 nm | 3.4x | 5.9x |
| 120 | 5.77 nm | 2.5x | 4.4x |
| 161 | 6.69 nm | 2.1x | 3.8x |

**This is why METHODS.md 5a was fixed before the versican scan rather
than after.** Had the Kohn-based formula still been in place, the one
number versican actually depends on would have been the broken one.

**FIXED 2026-11-28.** `shielding_verdict()` now reports a `regime`
("extended" or "coil"), picks the appropriate comparison for
`covers_site`, and carries `verdict_strength` plus both raw comparisons
(`covers_site_vs_extended`, `covers_site_vs_coil`) so nothing is hidden
by the choice. `run_all.py` prints the regime per row and states what
the verdict rests on.

**The part that remains open is interpretive, not computational.** A
coil-regime verdict is weaker IN KIND than an extended-regime one:

| Target | d | Regime | What the verdict depends on |
| --- | --- | --- | --- |
| Brevican | 18 | extended | almost nothing -- clears a straight linker, so clears every conformation |
| Versican V1 / V0 | 66 | **mixed** | conservative at n=44/60, model-dependent at n=20 |
| Versican V2 | 161 | **coil** | the WLC model and the 0.4 nm peptide persistence length |

So brevican and versican results must not be quoted as carrying equal
evidential weight. Versican's "yes" is a statement about a model;
brevican's is close to a statement about arithmetic. Any write-up
comparing the two substrates has to say so -- that asymmetry is
currently recorded only here and in the runner's output, not in the
README's result table.

---

## G7 -- The polymer model breaks when the path crosses a folded domain

**Status: discovered 2026-11-28 by adding aggrecan. Guard implemented.**

ADAMTS-4 is named aggrecanase-1 and aggrecan is its canonical substrate,
so aggrecan looked like the strongest possible test case. It is instead
the target that exposed a limit of the method.

Aggrecan's annotated aggrecanase site is **Glu392-Ala393** (UniProt
`SITE 392..393`, verified as Glu-Ala in the sequence; the widely quoted
"Glu373-Ala374" is the same bond in bovine/rat numbering). It sits in the
**interglobular domain**, between Link 2 (ends 350) and Link 3 (starts
478).

Every curated CS site on aggrecan -- 1530, 1567, 1581, 1587, 1591, 1601,
1703 -- sits in the CS-bearing region, **after Link 4 (ends 675)**.

Between them lie **Link 3 (478-573) and Link 4 (579-675)**: the folded,
disulfide-bonded G2 domain.

**The failure mode.** d = 1138 residues. Run the coil formula on it:

| | |
| --- | --- |
| Extended linker | 398 nm |
| **Coil estimate** | **17.8 nm** |
| Chain reach, n=44 | 25.2 nm |
| Naive verdict | **"covers = True"** |

That answer is meaningless. A worm-like chain describes a *flexible*
polymer; it cannot describe a path through a folded globular domain. And
note the direction of the error: because the coil estimate grows only as
the square root of length, it **saturates**, so an arbitrarily distant
site can still appear to be within reach. The model fails **falsely
positive**, which is the worst available direction.

**Why brevican and versican did not expose this.** In both, the cleavage
bond and the attachment site lie in the *same* continuously disordered
span -- brevican's 355-645 contains both 400 and 418, and versican's
GAG-beta contains both 1428 and 1548. The assumption held silently, so
it was never visible as an assumption.

**The guard.** `targets.py` now carries `flexible_regions`, a list of
continuously disordered spans per target. `run_all.py` refuses to emit
any reach verdict when the cleavage bond and the curated CS sites fall
in different spans, and prints which span each landed in. Aggrecan hits
this guard and produces a sites CSV but **no reach CSV and no verdict**.

**What remains open.** The literature reports further aggrecanase sites
*within* aggrecan's CS domain. Those would lie in the same flexible span
as the attachment sites and so would be analysable. They are not UniProt
`SITE` features and are not entered in `targets.py`. Finding and
verifying one would make aggrecan the maximally-glycanated test case
(~100 chains, against brevican's 1-3) that it was added to be.

**One more precision data point.** Aggrecan recovers **7/7** of its
curated sites, but calls **125** at acidic >= 2 -- the worst precision of
any target so far, consistent with G3's pattern of precision degrading
as protein size grows.

---

## G8 -- Curated site lists are incomplete, so "precision" is unmeasurable

Split out of G3, because it affects more than one entry.

| Protein | CS chains reported in the literature | UniProt curated sites |
| --- | --- | --- |
| Brevican | 1-3 | 1 |
| Versican V1 | ~15-23 | 7 |
| **Aggrecan** | **~100** | **7** |

Aggrecan's curated list is short by more than an order of magnitude.
Decoding one paper's supplemental data (see G2) immediately turned up
four versican sites UniProt has not annotated, which is direct evidence
that the gap is annotation coverage rather than biology.

**Consequences.**

- **Precision cannot be computed** against curated lists, and any
  "over-calling rate" measured that way is an artifact. G3 previously
  made exactly that error.
- **"Nearest curated site" is an upper bound on d**, not the true
  nearest. An unannotated site could be closer. So `d` is bounded from
  both sides -- the predicted nearest is optimistic, the curated nearest
  is pessimistic -- and the honest form is a range.
- **Recall is still measurable**, because curated sites are real.

**How chain counts were known without site maps.** Worth stating because
it explains the asymmetry. Total chain number comes from **bulk
stoichiometry**: measure the proteoglycan's mass against its core
protein's mass, or quantify uronic acid colorimetrically, or digest
exhaustively with chondroitinase and count released disaccharides per
mole of protein, or read the SDS-PAGE mobility shift before and after
digestion. All of those give *how much sugar per molecule* without
identifying a single serine. Site mapping needs glycopeptide
MS/MS, which is far harder -- hence decades of reliable chain counts
alongside sparse site lists.

Note this also bears on G4: bulk methods give average chains per
molecule, which is related to but not the same as per-site occupancy.

**What would close it.** Mining the published glycoproteomics datasets
systematically rather than one paper at a time. The G2 exercise shows
the data exists and is machine-readable; nobody has aggregated it into a
per-lectican site list.

---

## G9 -- No full-length ADAMTS-4 structure, so the H2 window model cannot be parameterised

**Status: blocked on missing data, not rejected. Checked 2026-11-28.**

HYPOTHESES.md H2 records a way to make chain-assisted cleavage
computationally distinguishable from steric shielding: H1 (blocking)
predicts a **monotonic** relationship with separation `d`, while H2
(docking) predicts a **window** -- an optimum at intermediate `d`,
because the protease must place its catalytic site on the scissile bond
*while* its ancillary domain grips a chain. Too near and the chain
cannot span to the ancillary domain; too far and it cannot reach at all.

That model needs exactly **one number: the distance between ADAMTS-4's
catalytic site and its ancillary (cysteine-rich/spacer) domain.** With
it, the window's bounds follow from the worm-like chain machinery already
in `reach.py`.

**The number does not exist in the literature.**

| | |
| --- | --- |
| Best available structure | **PDB 3b2z**, Mosyak et al. 2008, Protein Science |
| What it covers | **catalytic + disintegrin-like domains only** (catalytic domain residues 214-428) |
| What is missing | the cysteine-rich and spacer domains -- the ancillary region the model needs |
| Also unresolved | a thrombospondin-like segment (residues 557-628) had **no supporting electron density**, presumably disordered |
| Inter-domain distance reported? | **No.** One source states explicitly that having only catalytic+disintegrin makes it hard to infer how the remaining domains are arranged relative to the catalytic domain |

https://onlinelibrary.wiley.com/doi/10.1110/ps.073287008
https://www.ebi.ac.uk/pdbe/entry/pdb/3b2z/index

**Why this gap is worth keeping open rather than dropping.** There is
independent functional evidence that the ancillary region really does
participate in substrate engagement, which is what H2 requires: removing
the cysteine-rich/spacer domain reduces ADAMTS-4's activity against
aggrecan **while leaving its proteolytic activity intact**
(https://pmc.ncbi.nlm.nih.gov/articles/PMC2517500/). So the mechanism H2
proposes is plausible on biochemical grounds; only its geometry is
unmeasurable at present.

**What would close it.**

- A full-length ADAMTS-4 structure (cryo-EM, or a crystal form including
  the ancillary domains).
- A predicted full-length model, with the usual caveat that a predicted
  inter-domain distance in a flexible multidomain protein is weak
  evidence -- the domains may not have one fixed arrangement at all,
  which would itself be an answer.
- Crosslinking mass spectrometry distance constraints between the
  catalytic and spacer domains.
- Small-angle scattering on full-length enzyme, giving an overall
  dimension even without atomic detail.

**The scope decision this implies, recorded so it is made deliberately.**
Using enzyme dimensions would make this repository's README false where
it says the work contains no three-dimensional coordinates and does no
structural modelling. That rewrite was considered and **deferred**, on
the grounds that changing the project's self-description to enable a
model that cannot currently be parameterised buys nothing. Revisit if
any of the four items above appears.

**Restated structurally (2026-12-01, AIMS.md A3). The blocker is worse
than "no structure exists", and a structure would not by itself fix
it.** See STRUCTURE.md 1 for the domain map. The relevant spans:

| | |
| --- | --- |
| Catalytic domain ends | ~**428** |
| Spacer exosites (hypervariable loops) | **717-724** and **788-795** |
| Span the model must traverse | roughly **290-370 residues** |
| State of that span in PDB 3b2z | the TSR segment **557-628 had no electron density** |

So the one region the window model needs to measure across is precisely
the region that was unresolved in the only structure available. **If
that linker is genuinely flexible, the catalytic-to-spacer separation is
a distribution, not a distance**, and H2's window would have to be
modelled as a range of enzyme conformations rather than a fixed
geometry -- a harder problem than parameterising one number, and one
that the worm-like chain machinery in `reach.py` is not set up for.

**Consequence: "wait for a full-length structure" is not the fix.** A
cryo-EM structure would give one conformation, or a resolved average,
and neither licenses a single catalytic-to-spacer distance if the linker
samples many. The items in the list above should be read accordingly --
crosslinking MS (which reports a distance *distribution* over an
ensemble) and SAXS (which reports an overall dimension) are arguably
*more* informative here than a crystal structure, which is the opposite
of the usual ordering.

**What makes this more than pedantry.** There is now an independent
structural argument that ADAMTS-4 engages substrate through that distant
spacer region, and it is quantitative: deleting the spacer costs
ADAMTS-5 19-fold in versicanase activity and **ADAMTS-4 167-fold**
(Santamaria et al. 2019,
https://pmc.ncbi.nlm.nih.gov/articles/PMC6662762/). That strengthens the
case that H2's mechanism operates for ADAMTS-4 -- see PREREGISTRATION.md
3, which registers H2 for the versican V1 arm on exactly this basis --
while leaving its geometry as unmeasurable as before. **The mechanism
became better supported and the model did not become more
computable.** Those are separate things and this entry should not be
read as progress toward the latter.

Note that the same structural data would also help **G7**: aggrecan's
folded G2 domain could be modelled as a rigid spacer of known length
between two flexible segments, instead of forcing a refusal to produce
any verdict. So one input unblocks two entries.

---

## G10 -- The curated site assignments were themselves made using a motif rule

**Status: discovered 2026-11-28 by reading the source papers' methods.
This is the deepest circularity found in the project so far.**

Both papers UniProt cites for brevican Ser418 are from the same group:

- **PubMed 25326458** -- Noborn F, Gomez Toledo A, Sihlbom C, Lengqvist
  J, Fries E, Kjellen L, Nilsson J, Larson G. "Identification of
  chondroitin sulfate linkage region glycopeptides reveals prohormones
  as a novel class of proteoglycans." Mol Cell Proteomics 2015;14:41-49.
  PMC4288262.
- **PubMed 37453717** -- Noborn F, Nilsson J, Sihlbom C, Nikpour M,
  Kjellen L, Larson G. "Mapping the Human Chondroitin Sulfate
  Glycoproteome Reveals an Unexpected Correlation Between Glycan
  Sulfation and Attachment Site Characteristics." Mol Cell Proteomics
  2023;22:100617. PMC10424144.

### The problem, in the 2023 paper's own words

From its Methods:

> "For sequences containing more than one serine residue, which implies
> some ambiguity of the exact attachment site, the most probable serine
> residue was assigned based on the general notion of GAG attachment
> motifs."

The stated preference order was **GSG > SG > GS/SA/AS > other variants**.

So whenever a glycopeptide contained more than one serine, **the site was
assigned by preferring the Ser-Gly motif.** Those assignments therefore
cannot test a Ser-Gly rule. Our rule "recovers" them because the motif
chose them.

This is worse than the Yamada circularity in METHODS.md 4. There, a
*threshold* was tuned on a validation set. Here the validation set's own
residue positions were partly determined by the thing being validated.

### How much of the evidence is affected

Quantified from the Toledo et al. supplemental data decoded in G2, by
counting serines per identified peptide. A single-serine peptide needs no
assignment rule, so it is a genuine independent observation; a
multi-serine peptide had its site picked by motif preference.

| Site | Serines in peptide | Independent? |
| --- | --- | --- |
| 659 | 1 | **yes** |
| 1935 | 1 | **yes** |
| 1959 | 1 | **yes** |
| 1548 | 3 | no -- motif chose |
| 1557 | 3 | no -- motif chose |
| 1633 | 2 | no -- motif chose |
| 2254 | 2 | no -- motif chose |
| 2723 | 2 | no -- motif chose |
| 2726 | 3 | no -- motif chose |
| 2767 | 3 | no -- motif chose |

**3 of 10 are independent. 7 of 10 are circular.**

### What this does to the recall numbers

The headline figures in METHODS.md 4 and G2/G3 -- 14/17 and 15/17 across
the four lecticans -- are inflated by an unknown amount, because an
unknown fraction of those 17 sites came from multi-serine peptides.
Peptide-level data is only in hand for versican, so the fraction cannot
be computed for the rest.

What survives for versican: **3 genuinely independent assignments, all
three Ser-Gly compliant** (659 `Y-S-G`, 1935 `F-S-G`, 1959 `G-S-G`).
That is consistent with the motif being real and common. It is also only
three observations -- by the binomial reasoning in METHODS.md 4, 3/3
establishes a true recall above roughly **37%** at 95% confidence, which
is close to no constraint at all.

### Three things that are NOT undermined

- **The rat test.** Seidenbecher et al. scored Ser-Gly/Gly-Ser dipeptides
  directly rather than disambiguating MS hits, so their sites are
  motif-derived by construction and were never independent evidence
  *about the motif*. They remain a valid test of the **acidic threshold**,
  which is what that test was for.
- **G2's conclusion that the motif is not necessary.** Sites like 1557
  (`E-S-Q`) and 2726 (`L-S-D`) were assigned *despite* lacking the motif,
  i.e. against the preference order. An assignment rule biased toward
  Ser-Gly producing non-Ser-Gly sites anyway is evidence those sites are
  real.
- **Ser2247 being a UniProt error.** That finding is about one
  annotation disagreeing with its own cited source, independent of all
  of this. If anything the preference order strengthens it: the paper's
  own rule would never have chosen `E-S-D` over `F-S-G` in the same
  peptide.

### What would close it

Per-site localisation evidence rather than rule-based assignment:
site-directed mutagenesis, or MS/MS with fragment ions that place the
glycan unambiguously. Failing that, restricting all recall claims to
single-serine peptides -- which means obtaining peptide-level data for
brevican, aggrecan and neurocan, currently unavailable (see G5).

### Status of G5 after this

**G5 is not closed, and is now better specified.** Both papers were read
in full text. **Neither reports brevican or versican in its text at
all** -- the site assignments are in supplementary tables. For the 2023
paper those are Supplemental Table S1 (`mmc2.xlsx`) and Table S3
(`mmc4.xlsx`) at
https://pmc.ncbi.nlm.nih.gov/articles/PMC10424144/, and PMC serves a
download interstitial rather than the file to non-browser clients, so
they could not be retrieved here. The raw data is deposited at PRIDE as
**PXD037990**.

So brevican Ser418's experimental support remains **unverified at the
primary level**.

### Ser418's assignment is motif-derived -- answered 2026-11-28

The question of whether Ser418 came from a single-serine peptide can be
settled without the supplementary tables, by computing the tryptic
peptide that contains it. Both papers use trypsin.

    Ser418 tryptic peptide, residues 403-429 (27 aa):

        GAIYSIPIMEDGGGGSSTPEDPAEAPR

    serines in it: 407, 418, 419   -- THREE

So the peptide is **ambiguous**, and by the 2023 paper's stated rule
(GSG > SG > GS/SA/AS > other) the site would have been chosen by motif
preference:

| Serine | Context | Tier in the preference order |
| --- | --- | --- |
| 407 | `Y`-S-`I` | other -- last |
| **418** | `G`-S-`S` | GS -- 3rd |
| 419 | `S`-S-`T` | SA/AS -- 3rd |

**Ser418 and Ser419 are in the same tier**, so the paper's own rule does
not even break the tie between them. Ser407 would be deprioritised.

**Conclusion: the keystone site of this project is a motif-derived
assignment.** G10 applies to it directly, and the project's recall
validation cannot use Ser418 as independent evidence about the motif
rule.

### But the geometry survives, and that is the point

The ambiguity spans only three candidate serines, so `d` is bounded:

| If the glycan is on | d | Regime | Covers? |
| --- | --- | --- | --- |
| Ser407 | **7** | extended | yes, 10.3x |
| Ser418 | **18** | extended | yes, 4.0x |
| Ser419 | **19** | extended | yes, 3.8x |

All three sit in the **conservative** regime -- below the crossover at
every sourced constant -- and the worst sourced corner at the largest of
them (d = 19) still gives 10.7 nm of reach against a 6.6 nm extended
linker. Ser407 would make shielding *easier*, not harder.

So the correct statement is: **the site assignment is circular, the
geometric conclusion is not.** Those are different claims and the
write-up must keep them apart. What cannot be claimed is that Ser418
validates the motif rule -- the motif chose Ser418.

---

## G11 -- Only one curated site in the project has a conservative verdict

`src/d_profile.py` evaluates every attachment site against its cleavage
bond rather than only the nearest. Across **193 site/bond pairs** on five
targets:

| Regime | Pairs |
| --- | --- |
| `NO_VERDICT` (folded domain between -- all aggrecan) | **123** |
| `coil` (model-dependent) | **67** |
| `extended` (conservative) | **3** |

Every one of the 70 pairs that got a verdict says `covers_site = True`.
So geometrically the chains can reach, everywhere the question is well
posed. But the *strength* of that answer collapses under inspection:

Of the three conservative-regime rows, two are **uncurated predictions**
on versican at d = 66, with a ratio of only 1.09 -- barely over the line,
and resting on sites UniProt does not annotate (G3).

**That leaves exactly one: brevican Ser418, d = 18, ratio 4.0x.**

So the single result in this project that rests on the conservative bound
AND on an experimentally annotated site is brevican Ser418 -- and per the
G5 section above, even that site's assignment was chosen by motif
preference rather than localised experimentally.

Every other curated site is model-dependent or refused:

| Target | Curated sites and their d | Regime |
| --- | --- | --- |
| Brevican | 418 (18) | **extended** |
| Versican V0 | 1548 (120), 1631 (203), 1935 (507), 1959 (531), 659 (769), 2247 (819), 2254 (826) | all coil |
| Versican V2 | 659 (254) | coil |
| Aggrecan | 1530 (1138) ... 1703 (1311) | all refused |

**Why this entry exists.** Reporting only the nearest site per substrate
made the evidential base look broader than it is. The honest version is
that this project has one conservative data point and a larger set of
model-dependent ones, and a write-up should say so in those terms.

Note also what the profile *does* supply: versican V0's curated sites
span d = 120 to 826, which is a genuine separation series within a single
protein. That is the x-axis the H1-vs-H2 shape question needs
(HYPOTHESES.md H2). The y-axis -- cleavage efficiency at each `d` -- is
not computable and does not exist in this repository.


---

## G12 -- Every `d` in this project is measured to a single cleavage bond per substrate, and that was never declared an assumption

**Status: open, found 2026-11-30 while checking prior art for
PREREGISTRATION.md.**

`src/d_profile.py` takes one cleavage P1 per target -- brevican 400,
versican V1 441, V0 1428, V2 405 -- and computes every separation to
that one bond. The whole `d` axis, and therefore every geometric verdict
in this repository, is conditioned on that choice.

**What makes it a gap.** ADAMTS-4 cleaves versican in more than one
place. Martin et al., J Proteomics 2021;249:104358
(https://pmc.ncbi.nlm.nih.gov/articles/PMC8713443/) report 21 novel
ADAMTS cleavage sites by label-free proteomics, predominantly in
GAG-beta, and for **ADAMTS-4 specifically** they report
Phe253-His254 and a preferred region at residues 1122-1151 alongside
the canonical Glu441-Ala442.

If ADAMTS-4 also cuts at 1122-1151, then every attachment site has a
*different* `d` to that bond, "the nearest site" stops being well
defined, and a shielding verdict computed against bond 441 says nothing
about cleavage at 1122.

**What was and was not already known.** METHODS.md 9 does record two
versican bonds -- Glu441-Ala442 in GAG-beta and the GAG-alpha site at
405 -- so multiplicity *across* isoform and domain contexts was logged.
What was missed is multiplicity *within* one isoform for one protease.
The 2021 sites are z-score-ranked MS candidates benchmarked against the
known site, not independently validated bonds, which is why they have
not propagated into reviews.

**Why it stayed invisible.** Same failure mode as G7's `flexible_regions`
problem: the assumption held silently because the canonical bond was the
only one anyone asked about. A single-bond model is a defensible scope
decision; it was simply never written down as one, so it was never
available to be doubted.

**DECIDED 2026-12-01 (AIMS.md A2): this project models the canonical
neoepitope-generating bond only, and now says so.**

Option 1 of the three below was taken. `README.md` carries the scope
sentence; this entry records why.

**Why not the schema change.** The additional ADAMTS-4 sites are
z-score-ranked MS candidates benchmarked against the known site, from a
single study, not independently validated bonds. Populating a per-bond
model with them would propagate unvalidated positions into every
geometric verdict the repository produces, which is the failure mode G3
and G10 exist to prevent. A wider model built on weaker inputs is not
an improvement.

**Why the decision is cheap for the headline result.** Checked
2026-12-01: brevican has a **single known** ADAMTS-4 cleavage site in
the literature -- rat Glu395-Ser396, equal to human Glu400-Ser401
(https://www.jbc.org/article/S0021-9258(19)66117-X/fulltext). The one
conservative-regime result in this project (brevican, d = 18, G11) is
therefore not exposed to bond multiplicity at all. No count of
ADAMTS-4 brevican sites was found, so this is "one known", not "only
one".

**What it does cost: the versican verdicts are now explicitly
bond-conditional.** Versican *is* multi-site for ADAMTS-4. Every
versican `d` in `results/d_profile.csv` is a separation from
Glu441-Ala442 (or its V0/V2 equivalents) and says nothing about
cleavage at Phe253-His254 or in the 1122-1151 region. That is a stated
limitation now rather than an unstated one.

**What would reopen it.**

1. Independent validation of the 2021 ADAMTS-4 sites -- orthogonal
   method, or a neoepitope antibody against one of them. Then the
   schema change is worth doing.
2. A second mapped bond on **brevican**, which would expose the one
   result the project currently leans on.
3. If reopened: `targets.py` gains a list of bonds per target,
   `d_profile` emits one row per (bond, site) pair, and the verdict
   becomes per-bond. A schema change, not a parameter change.

**Consequence for the pre-registration.** The readout must be specific
to the registered bond. A fragment-size or total-degradation readout
could mistake cleavage at 1122-1151 for cleavage at 441, which is a
second, independent reason for the bond-specific readout in
PREREGISTRATION.md 5.

---

## G13 -- The observed separation is not closer than chance, on any substrate

**Status: TESTED and CLOSED as a finding, 2026-12-06.** `src/null_model.py`,
`tests/test_null_model.py`, `results/null_model.csv`.

Every verdict in this project starts from `d`, and until today `d` had no
baseline. "18 residues is close" was an assertion about a number with
nothing to compare it to. Two Monte Carlo nulls now supply the
comparison, both resampling **inside the bond's own flexible region** so
that domain architecture is held fixed.

| target | sites | observed `d` | null median | p (bond) | p (sites) |
| --- | --- | --- | --- | --- | --- |
| brevican | 4 | 18 | 27 | 0.380 | 0.402 |
| versican V1 | 23 | 66 | 26 | 0.842 | 0.786 |
| versican V0 | 33 | 66 | 28 | 0.787 | 0.768 |
| versican V2 | 10 | 161 | 36 | 0.941 | 0.916 |

**Nothing reaches p <= 0.05.** Brevican's d = 18 is closer than its null
median but nowhere near exceptional: a randomly placed bond in the same
region lands within 18 residues of an attachment site about 38% of the
time, because three of brevican's four sites are clustered 157-215
residues away and the region is only 291 wide. The two nulls are
independent in construction and agree to within 0.03.

**Versican runs the other way.** Its nearest site is *farther* from the
bond than random placement gives, because its GAG domain is densely
packed with sites. That is not a weak positive; it is the opposite sign.

**What this does and does not touch.** It does not touch the reach
calculation. Reach is a claim about physical distance in nanometres and
it stands either way -- a chain at d = 18 still clears a fully extended
linker 4.0x over, and the sensitivity sweep still cannot reverse it.
What the null removes is one specific reading: that the spacing is
*positioned*. It is not. The proximity is **structural** -- a
consequence of attachment-site density in the GAG-bearing domain.

**Why that widens the claim rather than narrowing it.** If proximity
follows from domain architecture rather than from a selected
arrangement, then chain proximity to a cleavage bond is the **expected**
condition for lecticans generally, not a quirk of brevican. The
mechanism's scope goes up. What is no longer available is any
evolutionary or selection argument, and none should be made.

**The null that was rejected, and why it matters.** Shuffling the whole
sequence was considered and rejected: permuting residues destroys domain
architecture, so Ser-Gly motifs that really do concentrate in the GAG
domain get scattered uniformly, and the test returns a tiny p-value that
establishes only that the protein has domains. `test_null_model.py`
asserts that both nulls sample within the recorded flexible region, so
widening the sampling range later fails the suite rather than quietly
reintroducing the confound.

**Pre-committed before the first run.** Both readings -- significant and
not -- were written into `null_model.py`'s docstring before it was
executed, so neither could be narrated after the fact. The outcome that
arrived is the second one.

**What would change it.** A substrate with few, non-clustered attachment
sites and a bond demonstrably near one. Neurocan may qualify if its
cleavage site is ever mapped (G1). Nothing in the current panel can.


## G14 -- CLOSED 2026-12-13: ADAMTS-4 does cleave NG2/CSPG4

**Answered.** Jiang et al., *J Neurosci* 2023;43(24):4405-4417
(https://doi.org/10.1523/JNEUROSCI.2146-22.2023): NG2 is cleaved by
ADAMTS-4 during OPC differentiation, and *Adamts4* knockout impedes NG2
proteolysis. Full record and consequences in **METHODS.md 12**. **C1 is
false and withdrawn.**

Everything below is the entry as it stood while the question was open,
kept because the reasoning failures it records are the point.

---

## G14 (original) -- Whether ADAMTS-4 cleaves NG2/CSPG4 has never been checked

**Opened 2026-12-13, when C1's reasoning failed. See METHODS.md 11.**

C1 claimed ADAMTS-4 cannot cleave NG2 "because ADAMTS-4 recognises
lectican architecture and NG2 is a transmembrane proteoglycan with no
G1/G3 domains". That is an inference from domain architecture, not a
result, and the same inference was applied to phosphacan, where it is
demonstrably wrong -- Tauchi 2012 shows ADAMTS-4 degrading phosphacan
and neurocan. ADAMTS-4 also cleaves COMP, decorin, fibromodulin,
biglycan, fibronectin and matrilin-3, none of them lecticans.

So the NG2 claim has no support beyond an inference now known to be
unreliable, and **no search for a direct test has been run.**

**Why it matters more than the phosphacan correction.** NG2 is reported
as the most abundant CSPG in the scar. If ADAMTS-4 cannot cleave it, C1
is real and large and the therapy's ceiling stands roughly where this
repository has been claiming. If it can, the ceiling largely
disappears. The project's single biggest bound on achievable effect
currently rests on nothing.

**Done when** one of these is true:

- a primary source is found that tests NG2 against ADAMTS-4 in either
  direction, recorded in METHODS.md with the same detail as section 11;
  or
- a documented search finds none, and C1 is restated as an untested
  expectation with that search recorded -- which is a legitimate
  outcome and should not be dressed up as a finding either way.

**Not done by** reasoning from NG2's domain structure again. That is
what produced the error.

**Cheap partial route -- TRIED AND DEAD (2026-12-13).** The ADAMTS-4
cleavage motif from phage display (Hills 2007, METHODS.md 11) was
implemented in `src/cleavage_motif.py` and scanned. It matches both
peptides that paper validated, and **misses all five cleavage bonds this
repository has mapped, brevican's included** -- zero for five
(`tests/test_cleavage_motif.py`). A motif miss in NG2 would therefore
mean nothing. The scanner is kept, flagged, and must not be used as
evidence of non-cleavage.

---

### Searched 2026-12-13: still open, and now harder to dismiss

**What was checked, so it is not repeated.** Literature on NG2/CSPG4
proteolysis and on ADAMTS substrate range. No direct test of ADAMTS-4
against NG2 was found in either direction.

**A near miss worth recording.** A chondrosarcoma knock-down study
reports that removing CSPG4/NG2 changes *the expression of* MMP3, MMP13
and ADAMTS4. **That is not this question.** It measures how much enzyme
the cells make in NG2's absence -- NG2 acting upstream of enzyme levels.
G14 asks whether NG2 is a *substrate*: whether ADAMTS-4 cuts it. Opposite
direction, different experiment. Anyone searching this gap will meet that
paper and should not mistake it for an answer.

**What IS established about NG2 proteolysis.** NG2 is cleaved, and the
proteases are named: ADAM10 is identified as the major protease cleaving
NG2 under physiological conditions, by inhibitor studies in acute brain
slices and isolated OPCs (Sakry et al., *PLoS Biology* 2014;12:e1001993,
https://doi.org/10.1371/journal.pbio.1001993; DOI resolved 2026-12-13,
no notices). MMP-13, MMP-14/MT1-MMP and MMP-9 are also reported to shed
the ectodomain. **No ADAMTS appears in that list** -- but equally, no
source was found that *tested* an ADAMTS against NG2 and reported a
negative. Absence from a list of known cleavers is not a negative result.

**And the architectural exclusion is now refuted outright.** C1's
original reasoning was that NG2 is a transmembrane proteoglycan without
G1/G3 domains, so ADAMTS-4 cannot recognise it. But **ADAMTS-4 cleaves
syndecan-4, which is itself a transmembrane proteoglycan**: among a set
of recognised shedding proteases, ADAMTS1 and ADAMTS4 were uniquely able
to cleave it (Rodriguez-Manzaneque et al., *Int J Biochem Cell Biol*
2009;41:800-810, https://doi.org/10.1016/j.biocel.2008.08.014; DOI
resolved 2026-12-13, no notices).

So the exclusion has now failed twice. Phosphacan showed "not a lectican"
is not a test (METHODS.md 11); syndecan-4 shows "transmembrane, no
G1/G3" is not a test either. **Nothing about NG2's architecture predicts
that ADAMTS-4 cannot cleave it.**

**This raises the gap's priority rather than closing it.** C1 bounds the
achievable effect of the entire therapy, every member of it has now
either been refuted or never tested, and the one remaining member is the
most abundant CSPG in the scar.

**The experiment is small and the reagents exist.** Purified NG2
ectodomain fragments have been produced and characterised for other
work, so the test is the same one Tauchi 2012 ran for brevican, neurocan
and phosphacan: purified substrate, recombinant ADAMTS-4, heat-denatured
enzyme as control, Western blot. One figure. Until someone runs it, C1
should be stated as an untested expectation and never as a constraint.

## G15 -- NG2 is now the highest-value substrate and cannot be modelled

**Opened 2026-12-13, immediately on closing G14. See METHODS.md 12.**

G14 closed with ADAMTS-4 cleaving NG2. That makes NG2 the most valuable
substrate in the project -- the most abundant CSPG in the scar, present
six months post-lesion, and now a demonstrated target. **And nothing in
this repository can touch it.**

### What Jiang 2023 did and did not establish

Read for this entry, not taken from the abstract:

| | |
| --- | --- |
| Cleavage shown | HEK293T co-transfection (Adamts4-Flag + NG2-Myc) produced a new ~150 kDa NG2 species with the ~280 kDa band diminished; recombinant human ADAMTS4 on primary OPC cultures gave ~150 and ~280 kDa bands where untreated showed only 280; *Adamts4*-null OPCs lacked the 150 kDa fragment; P21 *Adamts4*-KO corpus callosum had a lower cleaved-to-full-length ratio |
| **Cleavage site** | **NOT MAPPED.** The Discussion states the authors do not know the exact cleavage site and sequence. No residue numbers, no neoepitope |
| Cell-free digest | **Not done.** Cleavage was shown in transfected cells, conditioned medium and OPC culture -- never purified NG2 with purified enzyme |
| CS chains as a variable | **Not tested.** The paper notes NG2 carries GAG attachment sites but never varies them |
| Fragment identity | Only ~150 kDa reported; the paper does not say which terminus it carries |

### Three consequences, in order

**1. NG2 cannot enter the geometry analysis.** No mapped bond means no
`d`, exactly as for neurocan (G1). But NG2 outranks neurocan: it is more
abundant, it persists longer, and its cleavage is now demonstrated
rather than inferred. **G15 should be read as a higher-priority G1.**

**2. The experiment this repository registered has never been run on
NG2, by anyone, with any protease.** Nobody has put purified NG2 and
purified ADAMTS-4 in a tube, and nobody has asked whether removing its
CS chains changes cleavage. That is the exact design in section 5 --
same readout logic, same +/- ChABC comparison -- applied to a substrate
where the question is completely open. It is the single most valuable
arm this project could add, and it is blocked only on obtaining NG2
ectodomain, which exists as a characterised reagent (G14's record).

**3. ~~A factual discrepancy about NG2's chain count.~~ RESOLVED the
same day: this repository was right, and the "discrepancy" was an
error introduced here.**

UniProt **Q6UVK1**, checked 2026-12-13: of 16 CARBOHYD features, **one**
is a glycosaminoglycan attachment -- `O-linked (Xyl...) (chondroitin
sulfate) serine` at **Ser995**, ECO:0000269 with two PubMed references.
The other fifteen are N-linked glycosylation, which is not GAG
attachment. NG2 is 2322 residues and carries **one CS chain**.

The claim that Jiang describes "many" attachment sites came from an
automatic summary of that paper, not from its own words, and was
recorded here before being checked. It should not have been. Noted so
the failure mode is on the record: **a paraphrase of a paper is not the
paper**, and this file's standard is the primary record.

### What one chain does to the NG2 question

It removes one question and sharpens another.

**The geometry question becomes unanswerable, not merely unanswered.**
With a single site at Ser995 and no mapped cleavage bond, the separation
`d` cannot be computed even in principle here -- the ~150 kDa fragment
from a ~280 kDa protein places the cut nowhere in particular. No `d`
means no reach calculation, no occupancy estimate, no null model. NG2
cannot enter this repository's geometry pipeline, and would not even if
someone handed over the chain's position tomorrow.

**The kinetic question gets sharper, because one chain is the
minimum.** H2's strongest form comes from the ADAMTS5 result, where
docking required **two** N-terminal GAG chains on versican. NG2 has one
and is cleaved anyway. So either ADAMTS-4's docking does not need two
chains, or it does not need chains at all on this substrate. **NG2 is
the natural test of whether the two-chain requirement generalises**, and
that test needs no geometry: incubate glycanated and chain-free NG2 with
ADAMTS-4 and compare. Nobody has done it.

**And a consequence for the therapy that nothing here anticipated.** If
NG2 dominates the scar by protein mass but carries one CS chain, while
lecticans carry three to over a hundred, then **the scar's CS-chain
burden may still be dominated by lecticans even though its protein
burden is not.** NG2's contribution to inhibition would then run mostly
through its core and its signalling rather than through CS. That would
mean ChABC does comparatively little to NG2 while ADAMTS-4 does a great
deal -- the opposite of the division of labour assumed throughout this
project. It is a counting exercise on chains per molecule times
molecules per scar, and nothing here has attempted it.

### Done when

- the NG2 ADAMTS-4 cleavage site is mapped, by anyone, so `d` can be
  computed; **or**
- a documented search establishes it is unmapped, recorded here with the
  terms used -- noting that G14's search failed because it used
  matrix-biology vocabulary and the answer was in the developmental
  neuroscience literature (METHODS.md 12)

**Not done by** inferring a site from the ~150 kDa fragment size. That
fragment's terminus is not even reported.
