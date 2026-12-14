# Pre-registration -- ADAMTS-4 cleavage of lecticans under chain removal

**Status: DRAFT, not signed. The panel is settled; the signature is
not available yet.**

As of 2026-12-01 the substrate panel is final -- three arms, brevican,
versican V1 and versican V3 -- and section 7 is struck. That was the
last *design* decision. It is recorded here because "the panel is
signed off" and "the registration is signed" are different claims and
should not be allowed to blur: **five items in section 10 remain open,
and four of them have to close before a signature means anything.**

The one that actually blocks it is section 6: the registration states
predicted directions with no effect-size threshold, no replicate number
and no statistical test. A registered direction without a threshold is
still movable after the fact, which is the thing pre-registration
exists to prevent. Signing now would produce a document that looks
binding and is not.

Nothing here is committed until the open items in section 10 are
closed. Once signed, sections 2-7 are
frozen: the hypotheses, the substrate panel, the endpoint and the
decision rules cannot be changed after any data is seen. Sections 8-9
exist so that the known weaknesses cannot be re-deployed afterwards as
explanations for an unwelcome result.

This document is also the artefact used to approach a wet lab. It is
written to be readable by someone who has not read the rest of this
repository.

---

## 1. What is being tested, in one paragraph

ADAMTS-4 cleaves lecticans at a known bond. Those same proteins carry
chondroitin sulfate (CS) chains attached nearby. Two mechanisms are in
play and they predict **opposite signs**: the chains either obstruct the
protease (H1, steric shielding) or are required by it (H2,
chain-assisted docking, reported for ADAMTS5 at
https://pmc.ncbi.nlm.nih.gov/articles/PMC4183820/). Removing the chains
with chondroitinase ABC (ChABC) therefore either raises cleavage or
lowers it. That sign is the experiment.

See `HYPOTHESES.md` for the full statement of H0/H1/H2 and the geometry
behind them. This file does not re-derive them; it fixes what will be
measured.

---

## 2. The substrate panel -- three arms (FROZEN ON SIGNING)

| Substrate | GAG domains | Cleavage bond (P1-P1') | Role |
| --- | --- | --- | --- |
| **Brevican** (human) | -- | Glu400-Ser401 | **Primary, and the only novel arm.** H1's strongest case: nearest attachment site at `d` = 18 residues, the tightest separation in the scan. No chain-removal experiment has ever been run on brevican with any protease |
| **Versican V1** (human) | GAG-beta | Glu441-Ala442 | **Positive control for chain-dependence**, and a near-replication. The substrate and bond on which ADAMTS5 chain-dependent docking was shown; predicted to reproduce it with ADAMTS-4 |
| ~~Versican V2~~ (human) | GAG-alpha | Glu405 | **DROPPED 2026-12-01** -- no commercial source and no funded construct. Was the third chain-bearing separation |
| **Versican V3** (human) | neither | (V0-equivalent bond absent) | Control. Carries no GAG domains, so H1 and H2 predict the *same* thing: no ChABC effect |

**Why these three and not others.** Brevican and V1 are chosen because
each is the substrate most favourable to a *different* hypothesis, and
because that asymmetry gives the design its control structure: **V1's
expected answer is already known for a related protease, so it tests the
assay; brevican's is not known for any protease, so it tests the
biology.** V3 is an assay control, **not** a
hypothesis arm -- registered as a control in advance precisely so that a
null there cannot later be reported as a failed test of anything.

**The control logic, stated plainly.** If ADAMTS-4 on V1 fails to
reproduce the ADAMTS5-like decrease, then either the substrate is not
adequately glycanated or the assay is not sensitive to chain effects --
and in that case the **brevican arm cannot be interpreted either**,
whatever it shows. V1 is therefore a gate on the primary result, not a
second opinion about it. This ordering is registered: brevican is read
only if V1 passes.

**Sourcing, checked 2026-11-30.** Brevican and V3 are off-the-shelf; V2
is not, and V1 must be expressed in-house:

| Substrate | Source | Note |
| --- | --- | --- |
| Brevican | R&D Systems 4009-BC, NS0-derived, Asp23-Pro911, ~$ per 50 ug | Range contains both Glu400 and Ser418. Validated for hyaluronan binding, **not** for CS substitution |
| Versican V1 | **no off-the-shelf full-length product found** | Literature route is transient transfection (HEK293F, HEK293T, COS-7; pSecTagA), as in Foulcer 2014 and Santamaria 2019 |
| Versican V2 | **no commercial source found** | Only route in the literature is purification from bovine brain (JBC 1990s); recombinant GAG-alpha exists as antibody immunogen fragments only |
| Versican V3 | R&D Systems 3054-VN, CHO-derived, ~EUR 743 per 50 ug | Available. Glycanation is irrelevant here by construction |

**RESOLVED 2026-12-01: V2 is dropped and the panel is three arms --
brevican, V1, V3.** Neither brain purification nor a custom construct
was funded, so the `d` series falls to two chain-bearing points and
**section 7 is struck** rather than kept with a caveat. The three
remaining arms are each obtainable: two off the shelf, one by
transient transfection.

**Aggrecan is excluded.** A folded domain lies between the cut and every
candidate site, so the geometry yields `NO_VERDICT` for all of them
(`results/d_profile.csv`). It is outside the model's scope, not merely
untested.

---

## 3. Pre-registered hypotheses and the primary prediction

For each **chain-bearing** substrate (brevican, V1), ChABC
pre-treatment changes ADAMTS-4 cleavage as follows:

| | Mechanism | Predicted sign of ChABC pre-treatment |
| --- | --- | --- |
| **H0** | No shielding, order irrelevant | **no change** |
| **H1** | Chains obstruct | **increase** |
| **H2** | Chains are required | **decrease** |

For V3: all three predict **no change**.

### The registered per-substrate predictions

The project does **not** predict the same mechanism on every substrate,
and registering a single global sign would be the weaker claim. What is
registered is a split:

| Substrate | Registered prediction | Basis |
| --- | --- | --- |
| **Brevican** | **H2 -- decrease** (amended 2026-12-13; was H1 -- increase) | Miwa 2006 shows ADAMTS-4 itself requires CS at aggrecan's CS-2 site, with two independent routes to CS-deficient substrate and MMP-13 as a CS-independent control. The original H1 basis -- `d` = 18, one disordered span -- is unchanged but was never evidence of *sign*, and `null_model.py` since showed d = 18 is not closer than chance (G13) |
| **Versican V1** | **H2 -- decrease** | Foulcer 2014 for ADAMTS5 at this bond; and ADAMTS-4 is *more* ancillary-domain-dependent than ADAMTS5, not less (section 3a) |
| **Versican V3** | **no change** | no GAG domains |

**This registration got easier to satisfy on 2026-12-13, and that is
recorded rather than hidden.** It previously registered opposite signs
on the two chain-bearing substrates -- a harder commitment, because no
single outcome could satisfy both. Both now predict a decrease, so one
outcome satisfies the whole panel.

That weakening was accepted because the alternative was worse:
registering a direction nobody in this project still believes, purely
because disagreement makes the commitment look stronger, would be
gaming the form of pre-registration against its purpose.

**What would restore the strength**, and is not registered here because
it has not been costed: the stripping-series shape. Varying how much
chain is removed before ADAMTS-4 is added gives three distinguishable
curves -- flat, rising, falling -- so a shape prediction has three
outcomes rather than two, and only one satisfies it. See
`figures/interval_shapes.png` and `src/kinetics.py`. It needs dishes at
several stripping levels and a calibration run first, so it is a costing
decision, not a free upgrade.

**H1 and H2 are not mutually exclusive within one substrate.** H2's
geometry is a window -- an annulus the ancillary domain must fall inside
-- while H1's has no upper bound. Brevican has four candidate attachment
sites and V1 has many, so one molecule can carry a near chain that
obstructs and a chain at window distance that assists. **The measured
sign is therefore a sum of two mechanisms, not a verdict on one**, and
this registration will report it as such. A clean per-mechanism
attribution needs the chain-count series in section 3a, not this panel.

**The primary endpoint is the sign, per substrate, and it has no free
parameters.** It is a within-substrate comparison -- same protein, same
bond, same preparation, +/- ChABC -- so sequence, chain length, chain
number, occupancy and isoform context are identical across the compared
arms and cancel. This is what makes it confirmatory. Any
*cross*-substrate comparison is confounded, which is why the shape
question is not registered at all (section 7).

### 3a. What is already published, and why the prediction is still open

A pre-registration is worthless if the answer is already in print.
Checked 2026-11-30:

| Paper | Proteases | Was CS removal a variable? | Direction |
| --- | --- | --- | --- |
| Foulcer 2014, JBC 289:27859 (https://pmc.ncbi.nlm.nih.gov/articles/PMC4183820/) | ADAMTS5, ADAMTS1 | **Yes** -- ChABC and CS-deficient pgsA-745 cells | **Decrease** at Glu441-Ala442 (H2) for ADAMTS5; decrease for ADAMTS1 with CS-deficient cells only |
| Santamaria 2019, Sci Rep (https://pmc.ncbi.nlm.nih.gov/articles/PMC6662762/) | ADAMTS1, **ADAMTS4**, ADAMTS5 | **No** -- ChABC used only to deglycosylate before SDS-PAGE | n/a. Its V1 vs V1-5GAG comparison truncates the GAG-beta region; it does not remove CS |

**So the sign has been measured for ADAMTS5 and not for ADAMTS-4.**
Foulcer 2014 supports H2 for ADAMTS5 at the V1 bond; Santamaria 2019
measures ADAMTS-4 kinetics on V1 but never varies CS content. The
ADAMTS5-to-ADAMTS-4 gap is exactly the gap flagged in `METHODS.md` 10,
and it is what this registration tests.

**Useful numbers from Santamaria 2019** for powering the V1 arm,
kcat/Km in 10^5 M^-1 s^-1: ADAMTS-4 on V1 1.86 +/- 0.37, on V1-5GAG
2.10 +/- 0.28; ADAMTS5 on V1 34.6 +/- 5.19. ADAMTS-4 is roughly
18-fold the weaker versicanase, so the V1 arm needs more enzyme or
longer incubation than the ADAMTS5 literature implies.

**Third paper checked and cleared, 2026-11-30.** Martin DR, Santamaria
S, Koch CD, Ahnstrom J, Apte SS, J Proteomics 2021;249:104358, read in
full as the NIH author manuscript
(https://pmc.ncbi.nlm.nih.gov/articles/PMC8713443/; PMID 34450332).
**It does not test CS removal, for ADAMTS-4 or for any protease.**
Chondroitinase appears nowhere in its Methods, Results or Discussion;
sample prep was reduction, alkylation and trypsin only. Its V1 vs
V1-5GAG contrast is a **core truncation, not a chain removal** --
V1-5GAG is residues 21-694, lacking G3 and the rest of GAG-beta while
retaining the five most N-terminal CS chains -- and the two constructs
were digested and analysed separately rather than compared. Substrate
was CS-bearing throughout (HEK293T), though CS substitution was not
confirmed in that paper either.

**So the ADAMTS-4 sign is unpublished across all three papers.** The
primary endpoint in section 3 is open.

**Two incidental findings from that paper that bear on this design.**

*It reports additional ADAMTS-4 cleavage sites in versican* --
Phe253-His254, and a preferred region at residues 1122-1151 in
GAG-beta, alongside Glu441-Ala442 (detected for ADAMTS-4 in both
constructs, z = 7.45 in V1). **Consequence for section 5:** the readout
must be specific to the registered bond, since cleavage elsewhere would
contaminate any non-site-specific measure, and a fragment-size readout
could mistake one cut for another.

*A chain-count series within one scaffold already exists in the
literature*, which is a better instrument than the cross-substrate `d`
comparison that section 7 used to attempt. Foulcer 2014's V-2GAG
retains only Ser507 and
Ser525 and was cleaved efficiently; its V-5GAG mutates four N-terminal
sites (Ser507, Ser525, Gly645, Ser655). That varies chain number with
the bond, the site spacing and the scaffold held fixed -- which is the
second H2 discriminator in `HYPOTHESES.md` (ADAMTS5 required two
N-terminal chains). **Not added to this registration**, because it needs
constructs from those authors rather than purchased protein, but it is
the obvious follow-on, and it is the reason section 7 could be struck
without losing anything that was actually answerable.

**Naming hazard:** Foulcer's "V-5GAG" (four sites mutated) and Martin's
"V1-5GAG" (residues 21-694, five chains retained) are different
constructs with near-identical names. Any request to either group must
state residue ranges, not construct names.

**No shielding experiment has been run, on any lectican, by anyone.**
This needs stating carefully, because Foulcer 2014 is easy to
over-read. That paper removed CS chains and measured cleavage, but it
was designed and reported as a test of whether CS is **required** for
ADAMTS5 docking -- not as a test of whether chains **obstruct**. Its
verbatim abstract claim is: "CS modification of versican is a
prerequisite for cleavage at the Glu441-Ala442 site, as demonstrated by
reduced processing of CS-deficient or chondroitinase ABC-treated
versican-V1."

So the relevant literature is one experiment whose *direction* bears on
H1 while its *framing* was H2, on a different protease, on a different
lectican. Specifically, nobody has:

- run it with **ADAMTS-4**, on any substrate;
- run it on **brevican**, with any protease;
- framed it as a shielding test, so no one has reported the controls
  that H1 needs -- occupancy in the assayed material, or a
  genuinely chain-free (not stub-bearing) arm.

**What this registration therefore claims.** Not that the question is
untouched, but that the H1-framed version of it has never been asked,
and that the one adjacent measurement went against H1. Recorded now so
that an H2-consistent result cannot later be presented as having been
expected, and an H1-consistent result cannot be presented as
unsurprising.

**Confidence note.** The Foulcer abstract sentence above was read
verbatim; its ADAMTS1 CS-deficient result came from a summarised
portion of the page and is weaker. Foulcer's ChABC arm carries the same
hexasaccharide-stub limitation as section 9 -- their chain-free evidence
rests on the CS-deficient pgsA-745 cells, not on the ChABC arm.

---

## 4. Conditions

Six arms per chain-bearing substrate, after `HYPOTHESES.md`:

1. Vehicle
2. ChABC alone
3. ADAMTS-4 alone
4. **ChABC -> wash -> ADAMTS-4**
5. **ADAMTS-4 -> wash -> ChABC**
6. ChABC + ADAMTS-4 simultaneously
7. **Chondroitinase AC -> wash -> ADAMTS-4** (stub-length control; see
   section 9)

Arms 4 and 5 carry the result; 2, 3 and 6 make them interpretable. The
washes are load-bearing: without enzyme removal between steps, arm 5
collapses into arm 6.

V3 may run a reduced set (arms 1, 3, 4) since it tests assay behaviour,
not mechanism.

---

## 5. Readout (FROZEN ON SIGNING)

Quantify the **ADAMTS-4 cleavage product**, not total degradation:

- neoepitope-specific immunoblot against the terminus generated at the
  registered bond, or
- LC-MS/MS quantification of the peptide spanning the cut.

Total-degradation readouts cannot separate "ADAMTS-4 cut more" from
"ChABC removed more mass", which is exactly the confound the hypotheses
differ on. Registering the readout closes that door in advance.

**Bond specificity is not optional, and there is now a second reason for
it.** ADAMTS-4 cleaves versican at additional sites -- Phe253-His254 and
a preferred region at residues 1122-1151 -- besides the registered bond
(see `GAPS.md` G12). A fragment-size or total-degradation readout could
therefore mistake cleavage at one site for cleavage at another, which
would corrupt the sign measurement rather than merely blur it.

**Occupancy is measured in the same material**, by ChABC-release
followed by quantitative MS of the attachment-site peptide. This is
registered as a co-primary measurement, not an optional extra, for the
reason in section 9.

### 5a. Glycanation gate (registered as a precondition, not a result)

**The experiment is void on any substrate not confirmed to carry CS
chains before the protease acts.** Commercial recombinant lecticans are
validated for core-protein identity, not for CS substitution: the
brevican product above is validated by hyaluronan binding, which reports
on the G1 domain and says nothing about the chains this design depends
on. An unglycanated substrate makes the ChABC arm meaningless -- there
is nothing to remove -- and would read as H0.

Confirmation is by the band-sharpening test used in the literature: a
high-molecular-weight smear that resolves to a sharper core-protein band
after ChABC digestion, on each lot, before use.

**Each substrate's glycanation status is recorded before data
collection and reported whatever it shows.** A substrate that fails the
gate is excluded at that point, not after the result is known.

**Substrate integrity is checked in the same step.** Santamaria 2019
reports a ~150 kDa anti-versican band in purified V1, attributed to
proteolysis at alternative sites in the GAG-beta region during
expression and purification
(https://pmc.ncbi.nlm.nih.gov/articles/PMC6662762/). A preparation
already cut near the registered bond cannot report on cleavage at it.

---

## 6. Decision rules (FROZEN ON SIGNING)

Per substrate:

| Observation | Supports |
| --- | --- |
| arm 4 = arm 5 = additive | **H0** -- no shielding |
| arm 4 > arm 3, and arm 5 = arm 3 | **H1** -- shielding |
| arm 4 < arm 3 | **H2** -- chains assist |
| V3 shows any ChABC effect | **assay failure** -- the run is void, not evidence |
| V1 shows no change, or an increase | **gate failed** -- brevican is not interpretable this run (section 2) |

Effect size thresholds, replicate number and the statistical test are
**open items** (section 10) and must be fixed before signing. Stating
the direction without stating the threshold leaves the hypothesis
movable.

---

## 7. STRUCK 2026-12-01 -- the shape in `d` is not registered

**This section is deliberately left numbered and empty.** A
pre-registration that renumbers its own sections destroys the ability to
check what was registered when, so the heading stays and records the
removal instead.

**What it used to contain.** An exploratory, non-confirmatory prediction
about the *shape* of cleavage efficiency against separation `d` --
monotonic under H1, a non-monotonic window under H2 -- across three
chain-bearing substrates at `d` = 18 (brevican), 66/120 (versican V1)
and 161/254 (versican V2).

**Why it was struck.** Versican V2 is not obtainable (section 2), so the
panel signs with **two** chain-bearing separations rather than three.
Two points cannot distinguish a monotonic fall from a window: any two
points are consistent with both. Keeping the section with two points
would have registered a prediction that no outcome could bear on, which
is worse than registering nothing -- it would create the appearance of a
shape test and invite a post-hoc reading of whatever the two points did.

**Struck, not weakened.** The option of keeping it with a caveat was
considered and rejected for that reason.

**What takes its place.** Nothing in this registration. The shape
question needs either the linker-length series within one scaffold -- one
substrate, one bond, one attachment site, linker lengthened by
engineering -- or the existing chain-count constructs described in
section 3a. Both are construct-design projects requiring material from
other groups, and neither is registered here.

**Items fixed in advance that section 7 used to own, retained because
they still bind sections 3 to 6:**

- **Site-source filter:** `curated+predicted`. Named now rather than
  chosen later, since the alternative filter gives different `d` values
  (V1: 66 vs 120).
- **Enumeration:** versican sites are registered in isoform-local
  numbering. Glu441-Ala442 in V1 equals Glu1428-Ala1429 in V0; a CI test
  in this repository guards that off-by-one.

---

## 8. Declared out of scope

- **The H2 docking-window model.** It needs the distance between
  ADAMTS-4's catalytic site and its ancillary domain. Checked
  2026-11-28: no full-length ADAMTS-4 structure exists; PDB 3b2z covers
  the catalytic and disintegrin domains only. Blocked on missing data.
  See `GAPS.md` G9.
- **H3, regulated occupancy via phosphorylation.** The competing
  modifications have never been observed in the same species. See
  `HYPOTHESES.md` H3 and `METHODS.md` 7.
- **Timing and in vivo effect size.** Substrate composition in scar is
  time-dependent and this model is static (constraint C2). Nothing here
  licenses a prediction about when to dose.
- **NG2/CSPG4.** Not a lectican, not an ADAMTS-4 substrate, and the
  dominant scar CSPG. It sets a ceiling on any therapeutic claim
  (constraint C1) but is not tested by this design.

---

## 9. Known limitations, pre-committed so they cannot be invoked later

These are registered now because each one is a ready-made excuse for a
null result. Writing them down in advance is the point of the exercise.

- **ChABC truncates; it does not shave clean.** It leaves a residual
  **hexasaccharide** -- four sugars of chondroitinase-resistant linkage
  region plus one CS disaccharide -- with a reach of **2.67 nm**
  (`reach.chabc_stub_reach()`, METHODS.md 5b). Against brevican's fully
  extended linker (6.30 nm) the stub cannot reach the bond; against the
  worm-like coil estimate (2.17 nm) it can, at 1.23x. **Therefore: a
  null in arm 4 will be reported as ambiguous, not as evidence against
  H1.** This design tests "chain truncated to six sugars", not "chain
  absent". A genuinely chain-free test needs a xylosyltransferase-null
  background or a Ser-to-Ala mutant at the attachment site.
- **Longer stub variants make this worse, and are registered now.** The
  hexasaccharide is ~90% of species but octasaccharide variants occur,
  reaching 3.51 nm (1.62x the coil linker). **Therefore: the stub
  limitation will not be re-scoped after the fact by appealing to stub
  heterogeneity.**
- **A chondroitinase AC arm is added, and is not a substitute for ABC.**
  AC leaves the bare linkage tetrasaccharide, 1.81 nm, which clears
  neither linker bound -- so it is the cleaner test of stub length. But
  AC cannot cleave IdoA-containing regions that ABC handles, so it
  removes less chain overall. **Registered as an additional arm, with
  both results reported**; a disagreement between the AC and ABC arms is
  itself the informative outcome and will not be reported as one
  superseding the other.
- **Occupancy caps the H1 effect.** If only a fraction of molecules
  carry a chain, that fraction is the ceiling. **Therefore: a null in
  arm 4 with low measured occupancy will be reported as uninformative,
  not as support for H0.** This is why occupancy is co-primary
  (section 5).
- **Fixed-dose comparison cannot establish synergy.** Any claim of
  more-than-additive effect needs a dose-response surface for both
  enzymes (Loewe or Bliss). Not attempted here; no synergy claim will be
  made.

---

## 10. Open items -- must be closed before signing

1. ~~Read J Proteomics 2021;249:104358.~~ **Closed 2026-11-30**: read in
   full via PMC8713443; it does not test CS removal. The V1 arm stands
   as a novel prediction, not a replication. See section 3a.
2. ~~V2 sourcing.~~ **Closed 2026-12-01**: V2 dropped, section 7
   struck, panel is three arms. See section 2.
3. **V1 expression** -- confirm a lab able to express and purify
   glycanated V1, since no off-the-shelf product was found.
4. **Replicate number and power**, and the effect size counted as a
   change. Not yet fixed. Section 6 is incomplete without it. The
   ADAMTS-4 kinetics in section 3a are the starting point.
5. **Statistical test and correction** for testing across substrates.
6. **Material source** -- native brain tissue versus recombinant
   protein -- which determines whether occupancy is a measured variable
   or a controlled one, and which interacts with the glycanation gate
   in 5a.
7. **Lab and authorship**, and where this is deposited (OSF, AsPredicted
   or journal registered report).

---

## Amendment log

| Date | Change | Reason |
| --- | --- | --- |
| 2026-11-30 | Initial draft | -- |
| 2026-11-30 | Added section 3a (prior art), 5a (glycanation gate), sourcing table in section 2 | Commercial-source search: V2 unobtainable, V1 not off-the-shelf, brevican not validated for CS substitution. Prior-art check found the sign already measured for ADAMTS5 |
| 2026-11-30 | Section 3a: cleared J Proteomics 2021; narrowed the prior-art claim | That paper tests no CS removal, so the ADAMTS-4 sign is unpublished. Also corrected an over-reading: Foulcer 2014 was a CS-requirement test, not a shielding test |
| 2026-12-01 | Restructured section 3: registered per-substrate predictions (H1 brevican, H2 V1); V1 became a gating positive control rather than a second primary arm | H2 is already shown for ADAMTS5 at the V1 bond, so V1's value is as an assay gate; brevican is the only substrate where no chain-removal experiment has been run with any protease. Also recorded that H1 and H2 are not mutually exclusive within one substrate |
| 2026-12-01 | Section 5 readout tightened to bond-specific | ADAMTS-4 cuts versican at additional sites (GAPS.md G12), so a fragment-size readout could mistake one cut for another |
| 2026-12-01 | Section 9: stub composition corrected; chondroitinase AC added as an arm; longer stub variants pre-committed | The ChABC stub is 4 linkage sugars + 1 CS disaccharide, not 3 CS disaccharides. AC leaves a stub that reaches neither linker bound, so it is the cleaner stub-length control -- but it cleaves less chain, so it is an extra arm, not a replacement. See METHODS.md 5b |
| 2026-12-13 | **Brevican's registered prediction amended from H1 (increase) to H2 (decrease).** Section 3 table and the commitment paragraph updated; the panel, readout and arms are unchanged | **No data have been collected, so this is a revision in light of reading, not of results.** Miwa, Gerken & Hering 2006 (https://doi.org/10.1016/j.matbio.2006.07.004) shows ADAMTS-4 itself requires CS at aggrecan's CS-2 site -- closing the ADAMTS5-to-ADAMTS-4 gap that METHODS.md 10 and section 3a both flagged as the thing this registration tests. The paper is from 2006 and was missed until 2026-12-13. H1's basis was proximity, which `null_model.py` has since shown is not closer than chance (G13), and `coverage.py` provisionally puts steric occlusion at brevican's bond at a few percent. The reasoning is set out in HYPOTHESES.md, "Weighing H1 against H2: the argument from aggrecan", with four conditions that would overturn it. **The first of those conditions is this very arm returning an increase, which would falsify the amended prediction and vindicate the original one -- that outcome stays on the record either way.** |
| 2026-12-01 | **Versican V2 dropped; section 7 struck.** Panel is three arms: brevican, V1, V3 | V2 has no commercial source and no construct was funded. Two chain-bearing `d` points cannot distinguish a monotonic fall from a window, so the shape prediction was struck rather than weakened -- keeping it would have registered a claim no outcome could bear on. All three remaining substrates are obtainable |

Amendments after signing are permitted but are logged here with the
date and the reason, and any amendment made after data collection has
begun is marked as such.
