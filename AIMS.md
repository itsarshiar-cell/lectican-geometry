# Aims -- 2026-12-01

Work committed for today. One entry per aim, each with a definition of
done. An aim is closed only when the repository shows it: code plus a
test, or a recorded decision in the file that owns the question.

Open gaps live in `GAPS.md`. This file is the shorter list of what is
being worked on *now*.

**What the aims are for.** Every aim below is about the geometry of one
bond. The reason any of it matters is **axonal regrowth** -- removing an
inhibitory matrix so that axons of neurons which *survived* the injury
can extend through the scar. Nothing in this project generates or
replaces neurons, and no aim here should be read as a neurogenesis
claim. The step from "bond cut" to "inhibition reduced" is assumed
throughout and has never been measured here -- it is stated and
numbered as HT in `HYPOTHESES.md`, which is the only place it is
argued.

---

## A1 -- Compute the ChABC stub reach in code, and fix what it is made of

**Status: DONE 2026-12-01.** `reach.chabc_stub_reach()`,
`reach.stub_false_negative_risk()` and `reach.stub_species_sweep()`
exist, with `stub_check()` in `tests/test_verified_facts.py`.
Composition resolved and recorded in METHODS.md 5b.

**What was found.**

- The stub is **4 chondroitinase-resistant linkage sugars + 1 CS
  disaccharide**, not 3 CS disaccharides. The old model was wrong about
  the molecule.
- **The number survived exactly** -- 2.670 nm either way -- because six
  sugars and three disaccharides share a contour. An arithmetic
  accident, now asserted by a test so it cannot drift unnoticed.
- **The stub is rod-like** (reach/contour 0.94-0.97), so unlike the
  chain reach it does not depend on persistence length -- the constant
  that was wrong by 2.5x until METHODS.md 5 was written.
- **Chondroitinase AC leaves a stub that reaches neither linker bound**
  (1.81 nm vs a 2.17 nm coil linker), making it the cleaner stub-length
  control. Added to PREREGISTRATION.md as arm 7, not as a replacement
  for ABC, since AC cannot cleave IdoA-containing regions.

**Residual weakness, deliberately left open:** the per-sugar rise
(0.465 nm) is derived from the CS helical rise and applied to the
linkage region, which is not a CS helix. No measured rise for the
linkage region was found. The function flags this in its return value.

<details><summary>Original statement of the aim</summary>

`HYPOTHESES.md` states a ChABC stub reach of **2.67 nm** (three
disaccharides) and uses it to argue that a null result in the
ChABC-first arm could be a false negative. That figure is load-bearing
-- it is the project's main false-negative risk -- and it is **not in
`src/reach.py`, not computed, and not tested**. It was calculated by
hand and written into a Markdown table.

**Two things to do, and the second is the real one.**

1. Implement it: a `chabc_stub_reach()` function in `src/reach.py`,
   derived from the same sourced constants as `chain_reach`, with a case
   in `tests/test_verified_facts.py` pinning the value. Mechanical.
2. **Resolve what the stub actually is.** Per `STRUCTURE.md` 2, the
   residual stub is probably **not** three CS disaccharides. The
   CS-to-serine linkage region is a GlcA-Gal-Gal-Xyl tetrasaccharide
   that chondroitinase does not cleave, so a `Res 6-mer` is plausibly
   the linkage tetrasaccharide **plus one CS disaccharide** -- different
   residues, different lengths, and the current 2.67 nm applies the CS
   disaccharide constant to all three units.

**Done when:** the function exists with a test, and `METHODS.md` records
which composition the constant assumes, with a source. If the
composition cannot be settled today, the aim closes by logging it as a
gap with the searches already done -- not by shipping the number as
though it were settled.

**Why it is first.** Every other aim here is bookkeeping. This one
changes a number that an experimental interpretation rests on.

</details>

---

## A2 -- Decide the single-bond question (G12)

**Status: DONE 2026-12-01. Decision: model the canonical bond only, and
say so.** Recorded in `GAPS.md` G12; scope sentence added to
`README.md`.

The schema change was rejected: the additional ADAMTS-4 sites are
z-score-ranked MS candidates from one study, and populating a per-bond
model with them would push unvalidated positions into every verdict the
repo produces. A wider model on weaker inputs is not an improvement.

**What made the decision cheap**, checked today: brevican has a
**single known** ADAMTS-4 site -- rat Glu395-Ser396 = human
Glu400-Ser401 -- so the project's one conservative-regime result is not
exposed to bond multiplicity. The cost falls on versican, whose
verdicts are now explicitly bond-conditional.

**Reopens if** the 2021 sites are independently validated, or if a
second bond is mapped on brevican.

<details><summary>Original statement of the aim</summary>

`GAPS.md` G12 records that every `d` in this project is measured to one
cleavage bond per substrate, and that ADAMTS-4 cleaves versican in more
places than that.

**Done when** one of these is true:

- a recorded decision that this project models the canonical
  neoepitope-generating bond only, with a sentence in `README.md` saying
  so -- the cheap, defensible option; or
- `targets.py` carries a bond list per target and `d_profile` emits one
  row per (bond, site) pair.

Not both, and not neither. The current state -- a single-bond model that
does not say it is one -- is the only unacceptable outcome.

</details>

---

## A3 -- Restate G9 structurally

**Status: DONE 2026-12-01.** G9 now carries the restatement.

**The sharpened claim:** the span the window model must traverse is
~290-370 residues, from the end of the catalytic domain (~428) to the
spacer exosites (717-795), and the TSR segment at 557-628 **had no
electron density** in PDB 3b2z. The region the model needs to measure
across is the region that was unresolved.

**So "wait for a full-length structure" is not the fix.** If that
linker is flexible, the catalytic-to-spacer separation is a
distribution, not a distance. Crosslinking MS and SAXS -- which report
ensembles and overall dimensions -- are arguably *more* useful here
than a crystal structure, which inverts the usual ordering of evidence.

G9 also now records the 167-fold vs 19-fold spacer-deletion result, and
states plainly that it strengthens H2's *mechanism* without making the
model more *computable*. Those are separate things and the entry says
so, to stop it being read as progress toward parameterisation.

<details><summary>Original statement of the aim</summary>

G9 says the H2 window is blocked because no full-length ADAMTS-4
structure exists. `STRUCTURE.md` 1 shows the problem is worse: the
catalytic-to-spacer span is ~290-370 residues and the TSR region at
557-628 had **no electron density** in PDB 3b2z. If that linker is
flexible, the catalytic-to-spacer distance is a **distribution, not a
number**, and a future structure would not by itself unblock the window
model.

**Done when** G9 carries that paragraph, so nobody treats "wait for a
structure" as the fix.

</details>

---

## A4 -- Close the pre-registration's statistical section

**Status: blocking. `PREREGISTRATION.md` 6 is incomplete.**

The registration states predicted directions with **no effect-size
threshold, no replicate number and no test**. A registered direction
without a threshold is still movable, which defeats the purpose.

Starting point: the ADAMTS-4 kinetics now recorded in section 3a
(kcat/Km 1.86 +/- 0.37 x 10^5 M^-1 s^-1 on V1, roughly 18-fold below
ADAMTS5).

**Done when** section 6 states a threshold, an n, a test and a
correction across substrates -- or when the aim is reassigned to whoever
will run the assay, recorded as such.

---

## A5 -- V2: fund it or strike section 7

**Status: DONE 2026-12-01. Decision: drop V2, strike section 7, sign a
three-arm panel** (brevican, V1, V3).

Section 7 was **struck, not weakened**. Two chain-bearing `d` points
cannot distinguish a monotonic fall from a window -- any two points fit
both -- so keeping the section with a caveat would have registered a
prediction no outcome could bear on, and invited a post-hoc reading of
whatever the two points did. The section heading is retained and left
empty, because a pre-registration that renumbers its own sections
destroys the ability to check what was registered when.

**Panel is now final.** That was the last design decision in the
document.

**But the registration still cannot be signed**, and the two should not
be conflated: section 10 items 3-7 remain open, and section 6 -- no
effect-size threshold, no replicate number, no test -- is the one that
makes a signature meaningless if taken now. See A4.

<details><summary>Original statement of the aim</summary>

No commercial source for versican V2 exists (`PREREGISTRATION.md` 2).
The options are to fund a construct or brain purification, or to sign a
three-arm panel and **strike section 7** -- two `d` points cannot carry
even an exploratory shape claim.

**Done when** the choice is recorded in the amendment log. This is a
decision, not a task; it needs no work beyond making it.

</details>

---

## A7 -- Give `d` a baseline (ADDED 2026-12-06)

**Status: DONE 2026-12-06.** `src/null_model.py`,
`tests/test_null_model.py`, `results/null_model.csv`, GAPS.md G13.

Every verdict in this project rests on `d`, and `d` had no baseline.
"18 residues is close" compared `d` to nothing.

**The finding, and it is not the comfortable one.** Nothing in the panel
reaches p <= 0.05. Brevican sits at p ~ 0.38 under both nulls: a
randomly placed bond in the same flexible region lands within 18
residues of an attachment site about 38% of the time. Versican is worse
than chance -- its nearest site is *farther* from the bond than random
placement gives, because its GAG domain is densely packed.

**What it cost and what it bought.** Cost: any reading of the spacing as
positioned or selected. That claim is now unavailable and none should be
made. Bought: the reach result is unchanged, since reach is a claim
about nanometres; and the mechanism's scope *widens*, because proximity
following from domain architecture makes it the expected condition for
lecticans rather than a brevican quirk.

**Both readings were pre-committed** in the module docstring before the
first run, so neither could be narrated afterwards. Whole-sequence
shuffling was rejected as a null with the reason recorded, and the test
suite asserts both nulls stay inside the flexible region so the
confound cannot return quietly.

**Why it was worth a day two weeks out.** It is the test a reviewer asks
for first, and the project now answers it before being asked. It is also
the only statistical result in the repository -- everything else is a
deterministic measurement.

---

## A6 -- Image analysis tool extension

**Status: BLOCKED -- I cannot reconstruct what this aim is.**

This was named as a carried-over aim, and there is nothing in the
repository to anchor it: no imaging code, no figure-generation code, and
no mention of images, plots or rendering anywhere in `src/`, `tests/` or
the Markdown files, beyond a note that a UniProt page would not render
through the available tooling (`METHODS.md` 11) and a GitHub runner
image remark (`README.md` 48).

**Needs one line defining it before it can be worked on.** The
plausible readings are different enough that guessing would waste the
day:

- generating figures from `results/*.csv` -- a `d` profile plot, a
  reach-vs-separation chart;
- extending the existing analysis code (`find_sites.py` / `d_profile.py`)
  with a new scan or output, where "image" means something else;
- analysing published figures or micrographs from papers, which would be
  a new capability and a scope change.

**Done when** the aim is defined here in one sentence. Then it can be
scheduled.

---

## Not aims for today

Recorded so they are not picked up by accident:

- **The chain-count series** (Foulcer V-2GAG / V-5GAG, see
  `PREREGISTRATION.md` 3a). The better instrument for H1 vs H2, but it
  needs constructs from another lab.
- **HT-a to HT-f** (`HYPOTHESES.md`). Logged today, none modelled. HT-d
  (transport) is the one most likely to matter and the furthest from
  this repository's methods.
- **Neurocan** (G1). Still blocked on a mapped cleavage site.
