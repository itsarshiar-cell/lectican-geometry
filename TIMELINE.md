# What has to happen, and in what order

Written 2026-12-13. Ordered by what blocks what, not by dates, because
the largest unknown is when a bench becomes available.

Each item is marked by what it needs:

| Mark | Meaning |
| --- | --- |
| **[code]** | doable now, alone, with what is already here |
| **[read]** | a literature or database question; needs no lab |
| **[lab]** | needs a bench, reagents, or someone who has them |
| **[people]** | needs a decision or commitment from someone else |

---

## Phase 0 -- close the pre-registration

Section 10 lists seven items that block signing. Two are closed. The
five open ones:

| | Item | Needs |
| --- | --- | --- |
| 3 | **V1 expression** -- find a lab able to express and purify glycanated versican V1; no off-the-shelf product exists | **[people]** |
| 4 | **Replicate number, power, and the effect size that counts as a change.** Section 6 is incomplete without it | **[code]** |
| 5 | **Statistical test and correction** across substrates | **[code]** |
| 6 | **Material source** -- native brain tissue or recombinant protein. Decides whether occupancy is measured or controlled, and interacts with the glycanation gate (5a) | **[people]** |
| 7 | **Lab, authorship, and where this is deposited** -- OSF, AsPredicted, or a registered report | **[people]** |

**Items 4 and 5 are the only ones that can be done alone, and together
they are one afternoon's work.** Doing them does not unblock signing by
itself, but it removes the only blockers that are nobody else's to
clear.

**Signing matters.** An unsigned, undeposited pre-registration is a
document, not a pre-registration. Everything it protects against
depends on it being timestamped somewhere outside this repository
before data exist.

---

## Phase 1 -- before anything is pipetted

| | Item | Needs |
| --- | --- | --- |
| 1.1 | **Source the three substrates.** Brevican and V3 off the shelf; V1 by transient transfection (section 2) | **[people]** |
| 1.2 | **Glycanation gate (5a).** Confirm each lot actually carries CS, by the band-sharpening test. **The experiment is void on any substrate that fails**, and the brevican product is validated for hyaluronan binding, not for CS substitution | **[lab]** |
| 1.3 | **Calibration run: time to percent stripped.** Digest, sample over a time course, measure released chain material. Produces the curve that turns the model's x-axis into bench times | **[lab]** |
| 1.4 | **Decide whether to register the stripping-series shape.** Three outcomes instead of two, so a harder commitment -- but it costs dishes at several stripping levels. Costing decision (section 3) | **[people]** |
| 1.5 | **Secure the neoepitope readout.** The registration is bond-specific; a fragment-size readout cannot substitute (G12) | **[people]** |

**1.3 is the one that connects the computation to the bench.** Without
it, `figures/interval_shapes.png` predicts against an axis nobody can
set.

---

## Phase 2 -- the bench

Arms as registered, with two changes made on 2026-12-13:

| Arm | Purpose | Status |
| --- | --- | --- |
| 1 Vehicle | nothing appears on its own | as registered |
| 2 ChABC alone | chains came off | as registered |
| 3 ADAMTS-4 alone | the comparison everything is measured against | as registered |
| 4 ChABC to wash to ADAMTS-4 | **the test** | measure past 50% stripped: blind window 14.8-36.9%, every pair 10% apart past 46.2% (corrected 2026-12-14; the old "below 29% cannot discriminate" was wrong) |
| 5 ADAMTS-4 to wash to ChABC | **reassigned** -- cannot distinguish H0/H1/H2, so it is now a wash-carryover control, and with a stub readout it tests whether ADAMTS-4 affects ChABC | changed |
| 6 Both at once | the no-rinse reference | as registered |
| 7 Chondroitinase AC | stub-length control | as registered |

---

## Phase 3 -- what the data unlocks, in order

Each step needs the one above it.

| | Step | Needs |
| --- | --- | --- |
| 3.1 | **Fit the rate ratio** from the single-enzyme arms. The model's first measured constant | **[code]** |
| 3.2 | **Read the shape** -- flat, rising or falling. That is the hypothesis | **[code]** |
| 3.3 | **Check for a hump.** If the curve rises then falls, both mechanisms are running and neither H0, H1 nor H2 covers it | **[code]** |
| 3.4 | **Re-run the sensitivity analysis with the measured constant.** It names the next thing worth measuring | **[code]** |
| 3.5 | **Report the amended prediction against the outcome**, whichever way it went (amendment log, 2026-12-13) | **[code]** |

**3.3 is the one most likely to be skipped and most worth keeping.** A
hump is the only outcome that says the hypothesis set is incomplete,
and it is invisible unless somebody looks for it.

---

## Phase 4 -- after this experiment

Roughly in order of how much they would change the therapeutic claim.

| | Item | Needs |
| --- | --- | --- |
| 4.1 | **Transport (HT-d).** Does ChABC loosen tissue so ADAMTS-4 travels further? Strong synergy with no per-molecule shielding at all, and **a dish cannot see it**. The maths is weeks; the evidence needs tissue | **[code]** then **[lab]** |
| 4.2 | **Chain-count series** (versican V-2GAG / V-5GAG). The only instrument that separates shielding from docking when both are running | **[people]** |
| 4.3 | **Neurite outgrowth.** The step from "bond cut" to "inhibition reduced" is assumed everywhere in this repository and has never been measured here (HT) | **[lab]** |
| 4.4 | **Occupancy at Ser418 (G4).** The ceiling on H1, and uncomputable. Needs quantitative MS on the same material | **[lab]** |
| 4.5 | **Deimmunization of ChABC.** Epitope prediction on the Hettiaratchi thermostable scaffold; no published attempt found | **[code]** |

---

## Not blocked by any of the above

These need no bench and no permission, and two of them bound claims
already in the repository.

| | Item | Needs |
| --- | --- | --- |
| A | **G14 -- has anyone tested ADAMTS-4 against NG2?** C1's ceiling currently has no verified member, and NG2 is the most abundant scar CSPG. This is the single biggest unknown in the project and it is a literature question | **[read]** |
| B | **Fix the occupancy model** -- ideal chain, Gaussian density, instantaneous blocking. All three are wrong in ways whose direction is unknown | **[code]** |
| C | **Combined-mechanism and reverse-coupling terms** in `kinetics.py` | **[code]** |
| D | **Housekeeping** -- README layout section, AIMS.md, close A6 | **[code]** |

---

## The honest shape of this

Almost everything in Phases 1 and 2 is **[lab]** or **[people]**, and
none of it can be done alone. Almost everything in Phase 0 item 4-5,
Phase 3, and the unblocked list is **[code]** and can.

So the work that is actually available right now is: close the
statistical section, answer G14 from the literature, and fix what is
known to be wrong in the model. Everything else waits on a bench or on
somebody saying yes.

**That is not a small list, and it is not filler.** G14 alone decides
whether this therapy reaches a minority of the scar or most of it.
