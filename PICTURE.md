# The whole picture, in plain words

Written 2026-12-13 because the project had grown threads pointing at
different things. This file is the one place that says what is being
done and why. No jargon. Where a term is unavoidable it is defined here
and nowhere else.

If this file and another file disagree, the other file is probably right
about detail and this one is right about shape. Fix both.

---

## 1. What we are doing

Working out whether ChABC and ADAMTS-4 **help or hinder each other**,
and designing the cheapest experiment that would show it.

### The ladder of questions

Each rung needs the one below it answered first.

| | Question | Where it can be answered |
| --- | --- | --- |
| 1 | Does this therapy help people walk again? | out of reach |
| 2 | Does the combination reduce inhibition to nerve growth more than either enzyme alone? | **in a dish, with neurons** -- see the correction below |
| 3 | Do the two enzymes help or hinder each other on the molecule? | in a dish, no neurons |
| 4 | Which is it -- H0, H1 or H2? | same as 3, in mechanism terms |
| 5 | What experiment would tell them apart? | the model |
| 6 | What do we need to know to design that experiment? | the code |

**The poster claims 6, 5 and 4, aims at 3, and frames 2 and 1 as where
this goes.** That decision was taken 2026-12-13.

### A correction to an earlier framing

Rung 2 was previously described here as needing animals. **That was
wrong.** Neurite outgrowth assays and stripe assays are done in a dish:
neurons are plated on matrix that has been treated with the enzymes, and
how far they grow is measured. HYPOTHESES.md already says the readout is
"neurite outgrowth, or another functional assay, on the resulting
matrix".

So rung 2 is reachable without animals. It needs cultured neurons, which
is a real step up in cost and skill from a tube of purified protein, but
it is not an animal experiment. **Only rung 1, and the transport
question, need animals.**

---

## 2. The picture everything hangs on

The scar is full of molecules shaped like **bottlebrushes**: a stiff
handle with sugary bristles sticking out.

- The **bristles** are the CS chains. A growing nerve tip touches them
  and recoils.
- The **handle** is the core protein. It locks the brush into the
  surrounding mesh.
- **ChABC** cuts bristles.
- **ADAMTS-4** cuts the handle.

Every question in this project is some version of: *if you use both
pairs of scissors, do you clear more than either alone?*

### Additive, synergistic, antagonistic

Say ChABC alone removes 30% of the inhibition and ADAMTS-4 alone
removes 20%.

**Additive is not 50%.** That double-counts, because both are eating the
same pile. The right sum: ChABC leaves 70%, ADAMTS-4 then leaves 80% of
that, so 0.70 x 0.80 = 0.56 -> **44% removed.**

| Result | Name | Meaning |
| --- | --- | --- |
| more than 44% | **synergy** | one enzyme made the other better at its job |
| 44% | **additive** | they ignored each other |
| less than 44% | **antagonism** | one made the other worse |

### And this is the same thing as H0/H1/H2

`f` is the multiplier on how fast ADAMTS-4 cuts the handle. It depends on
how many bristles are left.

| | What `f` does | Which word |
| --- | --- | --- |
| **H0** | stays at 1 | **additive** |
| **H1** | goes up as bristles come off | **synergy** |
| **H2** | goes down as bristles come off | **antagonism** |

The central computational aim and H0/H1/H2 are one question, not two.

---

## 3. What has actually been computed

Four things. They are separate and were being confused with each other.

### 3a. Reach -- can a bristle touch the cut? (the original repo)

Count beads on a necklace. The cut is at bead 400. A bristle is attached
at bead 418. **Gap of 18 beads.**

Then: how long is the stretch of protein between them, and how long is
the bristle?

| | |
| --- | --- |
| Bristle length (44 disaccharides) | **25.19 nm** |
| Protein between cut and attachment, pulled straight | **6.30 nm** |
| Same protein as a loose coil | **2.17 nm** |
| Verdict | bristle covers the cut, **4.0x over** |

**Where 44 comes from, since it was asked:** METHODS.md 5 calls chain
size "the weakest input" -- about 44 disaccharides, roughly 22 kDa, with
the honest range given as **20 to 60**. It is a mid-range pick, not a
measurement, and the reach scales with it. At 20 disaccharides the reach
is 14.3 nm, still well over 6.30.

**What this result is worth:** less than it looks. The null model
(section 3e) showed the 18-bead gap is not closer than chance, and the
answer to "can it reach" was always likely to be yes.

### 3b. Occupancy -- is the bristle actually there? (new, 2026-12-13)

Reaching and being-in-the-way are different. A bristle sweeps a huge
space and the cut is one small spot inside it.

So: **what fraction of the time is a bristle sitting on the cut?**

**Corrected 2026-12-13.** The first version of this took one distance
and multiplied by a chain count, as if every bristle sat the same
distance from the cut. Brevican's four candidate sites are at residue
gaps of **18, 175, 187 and 215** -- not all 18. The calculation now uses
each site's own distance.

| Target | Sites used | Blocked fraction |
| --- | --- | --- |
| Brevican | 4 | **0.14% to 20.1%** |
| Versican V1 | 21 | 0.6% to 32.6% |
| Aggrecan | -- | **NO VERDICT** |

(The summary going round said "0.1 to 0.8%". It was never that: 0.1 to
8% under the first, superseded version, then 0.17 to 10.5%, and now
**0.14 to 20.1%**. The range widened on 2026-12-14 because only the
probe radius -- the number the model invents -- was being swept, while
chain size sat fixed at its mid value despite being the weakest sourced
input. Both are swept now. A second fault was found the same day: the
chain's stiffness was being passed into the calculation and silently
discarded, which made it look like stiffness did not matter. It does,
by about 3.4x.)

**Aggrecan now correctly returns no verdict.** Its attachment sites sit
in a different flexible region from its cleavage bond, with a folded
domain in between, and a worm-like chain cannot describe a path through
a folded domain. This repository already refused aggrecan everywhere
else (G7); the occupancy code now refuses it too. **The 5% to 96%
figure previously stated here is withdrawn** and should not be quoted.

### 3c. Kinetics -- what happens over time (new, 2026-12-13)

**This is not occupancy.** Different file, different question.

Occupancy asks "is a bristle in the way". Kinetics asks "what happens to
the whole population over hours, given two enzymes and an order".

Two quantities that change with time: how much bristle material is left,
and how much handle is still uncut. One line connects them -- the `f`
above.

What came out:

- **H0/H1/H2 are one formula with a dial**, with H0 sitting at dial zero
  inside both others.
- **The giveaway is a shape.** Vary how much chain has been stripped
  before ADAMTS-4 goes in, and plot how much handle got cut: H0
  **flat**, H1 **rising**, H2 **falling**.
  **But only past about 29% stripped.** Below that the H1 and H2
  predictions overlap once you allow for not knowing which enzyme is
  faster, so measurements taken there cannot discriminate. An earlier
  note here said the shapes stay distinct whatever the speeds; that was
  wrong at low stripping, and the limit is now computed and drawn on
  `figures/interval_shapes.png` rather than asserted.
- **Arm 5 of the registered panel cannot distinguish anything.** See the
  glossary entry on the wash.
- **A ceiling**, under H2 at full dependence only: clearance saturates
  at `1 - e^(-r)`. Not a cap below full dependence.

### 3d. The motif scan -- a dead end, found cheaply (new, 2026-12-13)

G14 proposed scanning for a published ADAMTS-4 cleavage pattern to guess
where it might cut NG2 and neurocan. Written and tested.

**It matches the two peptides the source paper validated, and misses all
five cleavage bonds this repository has mapped -- brevican included.**
Zero for five.

So a "no match" in NG2 would mean nothing, and a match would mean
little. **The route is dead.** Twenty minutes spent instead of a week.

### 3e. The null model -- is the gap closer than chance? (existing)

Take the cut site, move it to a random spot in the floppy region,
measure the distance to the nearest attachment point, repeat ten
thousand times. How often do you get 18 or less?

**About 38% of the time.**

- **What it kills:** any story where the chain was *positioned* there.
- **What it leaves:** the reach result, which is a claim in nanometres.
- **The twist:** if 18 beads is just ordinary lectican architecture, the
  mechanism applies to lecticans generally, not to brevican specially.

---

## 4. Glossary -- every term that caused trouble

**Replicates.** How many times you repeat the same condition. Measure
arm 4 once and you get one number with no idea how much it wobbles.
Measure it five times and the spread tells you whether a difference
between arms is real or noise. Too few replicates and a true effect is
invisible; that is what A4 is open about.

**The wash.** Arm 5 is "ADAMTS-4 first, then ChABC". To make that mean
anything you must physically remove ADAMTS-4 before adding ChABC --
rinse the molecules. Otherwise both enzymes are in the tube at once,
which is arm 6, not arm 5.
**Why it matters:** once ADAMTS-4 is rinsed away, the cutting is over.
Whatever it cut, it cut. Adding ChABC afterwards cannot change that
number. So arm 5 gives the same reading as "ADAMTS-4 alone" under H0, H1
and H2 alike -- it cannot tell them apart. What it *can* tell you is
whether the rinse worked: a bad rinse drifts arm 5 toward arm 6.
That is now its job.

**Speeds.** How fast each enzyme works. Only their *ratio* matters to
the model -- handle-cutting speed divided by bristle-cutting speed. No
measured value exists for this pair, which is why nothing in the
kinetics file is quotable as a number.

**Shapes.** What the graph of "cleavage versus waiting time" looks like:
flat, rising, or falling. Shapes survive not knowing the speeds. That is
the entire reason the project reports shapes and not values.

**Specific cut product versus total breakdown.** Two different things to
measure.
*Total breakdown* = how much the molecule got chewed up overall. Useless
here, because ChABC removing bristle mass and ADAMTS-4 cutting the
handle both make that number go up, and you cannot tell which did it.
*Specific cut product* = an antibody or mass-spec readout that sees only
the brand-new end created at Glu400-Ser401. That number moves only when
ADAMTS-4 cuts. It is the only readout that answers the question.

**Chain-length distribution.** How long the remaining bristles are, and
how that changes as ChABC works. It matters for one reason: a bristle
has to be above some length to still bother a nerve. **Nobody has
measured that threshold for PTPsigma**, so it is a free parameter -- but
the distribution itself is checkable at a bench with stub antibodies, so
it is one of the few places the model touches something measurable.

**Sensitivity analysis.** The model contains several numbers nobody has
measured. Run it many times, each with those numbers set differently
inside their plausible ranges, and see which one the answer depends on
most. The output is a ranking. **Its use: it names which single
measurement would reduce your uncertainty the most**, which is how you
decide what to do next instead of measuring everything.

**The loop.** Not a computation -- a sequence of actions:
model says what to measure -> bench measures it -> the measured numbers
replace guesses in the model -> the model predicts something it could
not before -> that prediction names the next experiment.
This repository has done half of one turn.

---

## 5. What the model and the bench give each other

### Model -> bench

- which arms to run, and which cannot work (arm 5)
- which waiting times to use
- which readout (specific cut product, not total breakdown)
- which substrate
- how many replicates

### Bench -> model

- the speed ratio -- the one missing number
- the shape -- which of H0/H1/H2
- the size of the effect, not just its direction
- whether the rinse worked
- the chain-length distribution over time

### Why bother putting results back

Right now the model has **no measured constant in it**, so it predicts
shapes only. Measure the speed ratio and every prediction becomes a
quantity. And a model checked against a dish is the only route to the
tissue question, which cannot be run.

The most valuable outcome is still a failure: **if the measured shape is
none of flat, rising or falling -- if it rises then falls -- the three
hypotheses do not cover reality and something is missing.** That is only
visible because the predictions were written down first.

---

## 6. The sharpest open argument

Raised 2026-12-13, and it is better than anything the files had:

> Aggrecan carries the most chains, so it should be the most shielded.
> Yet ADAMTS-4 cleaves aggrecan **better** when its chains are present
> (Miwa 2006). If dense chains do not prevent cleavage on aggrecan, how
> could three sparse chains prevent it on brevican?

**If that holds, H1 is weak on every substrate and the shielding
question is close to settled before the experiment.**

Two things to keep straight about it:

1. **It does not rest on the withdrawn aggrecan occupancy number.** It
   rests on where aggrecan's CS-2 site sits -- in the chain-dense
   region -- and on Miwa showing chains help there. That is a fact about
   site location plus a measurement, not a model output.
2. **The site-specificity escape is weaker than it was claimed to be.**
   It was argued in planning that Miwa shows the opposite sign at
   aggrecan's interglobular domain -- removing CS there *increasing*
   cleavage -- which would make the direction site-dependent and leave
   room for H1 at a bond in the interglobular position, such as
   brevican's.
   **Checked against the paper 2026-12-13: that is not what it
   reports.** Miwa's interglobular result is about **keratan sulfate**,
   not chondroitin sulfate -- keratanase treatment *reduced* IGD
   cleavage, and removing both CS and KS *restored* it, which the
   authors read as KS competing with CS for ADAMTS-4 binding. Both of
   the paper's CS results point the same way: chains assist ADAMTS-4.
   See METHODS.md 10.

**So the escape route is not in this paper.** If a genuine
"CS obstructs the interglobular domain" result exists it is somewhere
else and has not been found. Until it is, the argument above stands with
no counterweight from aggrecan, and H1's own support is a proximity that
is not closer than chance (G13) plus an occupancy of a few percent (3b).

Still reasoning rather than a result -- an argument from published
findings, not a measurement. **Written up formally 2026-12-13** in
HYPOTHESES.md, "Weighing H1 against H2: the argument from aggrecan",
with its premises graded by standing and four conditions that would
overturn it, recorded before any experiment.

---

## 7. The therapy claim, and six ways it could be true

Everything in sections 3 and 6 is about **one bond on one molecule**:
does the enzyme cut it, and do the chains help or get in the way. The
therapy claim is a different and much bigger thing, and the two get
confused constantly -- including in this repository, until it was given
a section of its own.

**The therapy claim, in one sentence:** give both enzymes and axons grow
back better than with either enzyme alone.

Call it **HT**. Three things make it different from H0/H1/H2:

1. **It is about "more than the sum", not "more".** Two treatments that
   each help a bit and add up are not interesting -- that is just doing
   two things. HT says the combination beats the *sum* of the parts.
2. **H1 and H2 are candidate explanations for it, not rivals to it.**
   If chains obstruct (H1), stripping them first should unmask the cut
   site and the pair should synergise. If chains are required (H2),
   stripping them should make ADAMTS-4 worse and the pair should fight
   each other. HT is the outcome; H1 and H2 are two of its possible
   causes.
3. **The readout is completely different.** H0/H1/H2 are measured as
   one bond being cut. HT is measured as axons growing. **Nothing in
   this repository measures anything growing.** The step from "bond cut"
   to "inhibition reduced" is assumed on every page.

### The six routes -- how the pair could help without any geometry

The reason this matters: **HT can be true even if the geometry says
nothing.** Here is every way the two enzymes could add up, in plain
words, with no reference to how far a chain reaches.

| | Plain words | Where it stands |
| --- | --- | --- |
| **HT-a** -- different molecules | Each enzyme hits proteins the other cannot touch | **Dead.** Every CSPG in the scar turned out to be an ADAMTS-4 substrate too, so there is no ChABC-only molecule |
| **HT-b** -- different switches | The chains and the core protein each inhibit growth by a *separate* route, so removing each one turns off a different switch | **The central one.** See below |
| **HT-c** -- taking the scaffold apart | Cutting the core releases the molecule from the hyaluronan mesh and the mesh falls apart; stripping chains leaves the mesh standing | Logged, untested |
| **HT-d** -- getting in | ChABC makes the tissue less dense, so ADAMTS-4 can physically travel further into it | Logged, untested, and **a dish cannot see it.** This is the one most likely to dominate in real tissue |
| **HT-e** -- the offcuts do things | The pieces cut off are biologically active in their own right, possibly helpfully, possibly not | Logged -- and now has a candidate, below |
| **HT-f** -- not all chains are equal | How inhibitory a chain is depends on its sulfation pattern, and ChABC removes every pattern indiscriminately | Logged, untested |
| **HT-g** -- the enzyme as a signal | ADAMTS-4 may lengthen neurites *without cutting anything*, by binding the cell surface and triggering a signal inside | **Weak, and the primary read 2026-12-23 makes it weaker.** Hamel 2008: single culture, laminin only, never on a CSPG substrate, and the mutant was never shown to be catalytically dead. A 2020 review restates it without hedging anyway. Does **not** undermine stage 1; testable in stage 2. See `HYPOTHESES.md` HT-g |

### HT-b: what brevican's own architecture says

This is the question that decides whether the two enzymes are doing
genuinely different jobs or quietly the same one. If cutting the core
already removes whatever the chains were doing, the pair is redundant
and the whole rationale collapses.

**Nobody has done the experiment.** There is no study testing whether
the released, chain-bearing fragment still binds the growth-cone
receptors. But the layout of the molecule answers it indirectly, and
the answer is encouraging:

- The receptors that read CSPGs -- PTPsigma, NgR1, NgR3 -- bind **the
  chains**, not the core. Strip the chains with ChABC and binding goes
  away.
- Brevican is held **on the cell surface by the C-terminal end of its
  core protein**, and that grip does not involve hyaluronan at all
  (Yamada 1997).
- **Every candidate chain site in this repository -- Ser418, Ser575,
  Ser587, Ser615 -- sits on the far side of the cut from G1.** So does
  the C-terminal anchor.

Put together: ADAMTS-4's cut leaves **the chains and the surface grip
on the same piece**. What floats off is the G1 end, which carries no
chains at all. The chains are not released into solution; they stay
pinned to the cell.

So the two enzymes really are doing different things. ChABC
**destroys** the thing the receptor reads. ADAMTS-4 **cuts the
molecule loose from the hyaluronan mesh** and leaves the receptor
ligand sitting where it was. That is HT-c, not HT-b -- and it means
core cleavage does *not* do ChABC's job for it.

**Status: this is an inference, not a measurement.** It chains together
two papers plus this repository's own site positions. It assumes the
chain at Ser418 is actually there (section 3b -- unmeasured), that the
unidentified surface receptor for brevican's C-terminus is present in
whatever system gets used, and that a tethered fragment still signals.
It is a **prediction**, and a falsifiable one: assay receptor binding
on the fragment before and after cleavage.

### HT-e has a candidate now, at this exact bond

Brevican cleavage at **Glu395-Ser396** -- the rat numbering for the bond
this whole repository is built on -- was shown to be *required* for
neurons to form new dendritic protrusions. Blocking the cleavage left
early plasticity intact but stopped the new protrusions appearing
(bioRxiv 2024.10.28.620597, published *EMBO Reports* 2025).

**This is the closest thing to evidence for HT that exists anywhere,
and it lands on our bond.** Until now the step from "bond cut" to
"something good happens" was pure assumption. It is now assumption plus
one result, in a physiological setting, at the right residue pair.

Three caveats, all real. The proteases were pinned down with inhibitors
rather than genetics. The authors' suggestion that the released piece is
itself an active signal (the HT-e reading) is explicitly speculative.
And the result they actually support is the permissive one -- cutting
removes a restriction -- not that the offcut does something new.

---

## 8. What is wrong right now

- ~~The aggrecan occupancy number is withdrawn and the function takes one
  distance for all chains.~~ **FIXED 2026-12-13.** Per-chain distances,
  and aggrecan now refuses.
- The occupancy model treats the bristle as a loose floppy string. CS is
  stiff and strongly charged. Direction of the error is not obvious.
- The occupancy model measures *instantaneous* blocking. What matters
  may be blocking that lasts long enough to stop a cut.
- ~~C1 has no verified member; NG2 has never been checked.~~
  **C1 IS FALSE, withdrawn 2026-12-13.** ADAMTS-4 cleaves NG2
  (Jiang 2023, METHODS.md 12), and phosphacan and neurocan too. Every
  CSPG in the scar table is a substrate, so the therapy reaches the
  whole scar rather than a minority of it. HT-a dies with it: no
  molecule is ChABC-only. The combination's rationale is now
  complementary *parts of the same molecules* -- ADAMTS-4 takes cores,
  ChABC takes the chains that stay inhibitory on the released
  fragments.
- **A4 is still open**: no effect-size threshold, no replicate number,
  no test in the registration.
- ~~Miwa 2006 is still not written into HYPOTHESES.md H2.~~ **DONE
  2026-12-13.** H2 now carries the ADAMTS-4 result, and METHODS.md 10
  records the two-route design, the MMP-13 control, and the correction
  about the interglobular domain.
- ~~The three-shapes figure does not exist yet.~~ **DONE 2026-12-13**,
  `figures/interval_shapes.png`. It marks its own limit: below about 29%
  of chain stripped the H1 and H2 bands overlap and the experiment
  cannot discriminate.
- **The occupancy model treats every segment as if it sat at the end of
  a full-length chain** -- `segment_density` multiplies the end-to-end
  Gaussian by the segment count. Interior segments sit closer in than
  that, so density near the anchor is under-counted, which is exactly
  where the bond is. Found 2026-12-14, not yet sized, and it points the
  opposite way from the tether-depletion caveat already on the list.
