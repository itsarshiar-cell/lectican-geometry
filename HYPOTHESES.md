# Hypotheses, and the experiments that would discriminate them

`METHODS.md` records what has been done and how trustworthy it is. This
file records what is *claimed*, what would distinguish each claim from
its alternatives, and -- where the answer is "nothing in this repo can" --
says so plainly.

Nothing here has been tested at a bench. These are designs, not results.

## Index

**Hypotheses** -- competing, mutually exclusive claims about what the CS
chains actually do. One experiment discriminates H0/H1/H2.

| | Claim | Status |
| --- | --- | --- |
| **H0** | Additive combination -- no shielding, order irrelevant | the null; needs no geometry |
| **H1** | Steric shielding -- chains obstruct cleavage | **demoted 2026-12-13** -- was this repo's hypothesis; now the least supported of the three, and still registered |
| **H2** | Chain-assisted cleavage -- chains are required | **currently the best supported**; the only one with a direct ADAMTS-4 measurement behind it (METHODS.md 10) |
| **H3** | Regulated occupancy via phosphorylation | speculative, parked |

**Standing as of 2026-12-13: H2 > H0 > H1.** This reverses the
repository's founding expectation and is stated here, before any bench
work, so that an H1-shaped result cannot later be presented as what was
predicted and an H2-shaped one cannot be presented as a discovery. The
reasoning is in the H1 entry below. **All three remain registered** --
the discriminating experiment reads a shape, and H1 is one of the three
shapes it can return.

**Constraints** -- not hypotheses. These bound what any result can mean,
and hold regardless of which hypothesis wins. They are numbered
separately because there is nothing to test: C1 follows from substrate
specificity, C2 from a limitation of this model.

| | |
| --- | --- |
| **C1** | **FALSE, withdrawn 2026-12-13.** ADAMTS-4 cleaves every CSPG in the scar table, NG2 included (METHODS.md 12) |
| **C2** | Substrate composition is time-dependent; this model is static |

Earlier drafts numbered C1 and C2 as "H4" and "H5", which wrongly implied
they were testable alternatives to H0-H2. They are not.

**HT -- the therapeutic hypothesis**, stated separately because it is
measured on a different axis from H0-H2 and is not an alternative to
them. See the HT section below. H0-H2 are about *cleavage of a bond*;
HT is about *reduction of inhibition to axonal regrowth*. The link
between the two is assumed everywhere in this repository and has never
been measured here.

---

## H0 -- Additive combination (the null that needs no geometry)

**Claim.** ChABC and ADAMTS-4 each degrade inhibitory brain matrix on
their own. Giving both produces more total degradation than either alone,
simply because two independent things were done.

**What it predicts.** `effect(A+B) = effect(A) + effect(B)`, and **order
does not matter**.

**Why it matters.** This is the rationale for combination therapy that
survives even if every geometric claim in this repository is false. It
is the honest default. Any stronger claim has to beat it.

---

## H1 -- Steric shielding (demoted 2026-12-13; still registered)

**Claim.** A CS chain anchored at Ser418 physically occupies the space
around the Glu400-Ser401 bond, obstructing ADAMTS-4. Removing the chains
first exposes the site.

**Basis.** d = 18 residues; an extended 18-residue linker spans at most
6.3 nm; a CS chain sweeps ~25 nm. See README and METHODS.md 5.

### Why it was demoted

This was the hypothesis the repository was built to test, and it is now
the weakest of the three. Nothing that moved it is a bench result:
H1's positive basis only ever established **reach**, which was never in
doubt and cannot discriminate; its proximity is **not closer than
chance** (G13); and the one direct ADAMTS-4 measurement runs the other
way (Miwa 2006, METHODS.md 10). The full argument, its premises and its
falsification conditions are set out in **"Weighing H1 against H2: the
argument from aggrecan"** below.

**What the demotion does not do.** It does not remove H1 from the
registered panel, and it must not be used to drop the brevican arm.

- The discriminating readout is a **shape** across the inter-enzyme
  interval, and H1 is the rising one. Retiring it leaves no registered
  outcome for a rising result, which converts a three-way test into a
  confirmation of H2.
- **H1 and H2 are not mutually exclusive within one substrate**
  (PREREGISTRATION.md, section 3). H2's effect has a ceiling and H1's
  does not; both can operate at different sites on one molecule.
- The evidence above is **aggrecan at a chain-dense site**. Brevican's
  bond sits in a disordered span with sparse chains, and **no
  chain-removal experiment has been run on brevican with any protease**
  -- which is why it remains the primary arm.
- No search has been run for a CS-obstructs result at a bond in the
  interglobular position. Miwa is not that paper (METHODS.md 10); the
  question of whether any paper is remains open.

**What it predicts, and this is the discriminating part.**

| Condition | H0 predicts | H1 predicts |
| --- | --- | --- |
| ADAMTS-4 alone | baseline | baseline |
| ChABC alone | own effect | own effect |
| **ChABC then ADAMTS-4** | additive | **more than additive** |
| **ADAMTS-4 then ChABC** | additive | **no better than ADAMTS-4 alone** |
| Simultaneous | additive | intermediate |

H1 is **order-dependent**; H0 is not. That asymmetry, not the total
effect size, is the signature to look for.

---

## H2 -- Chain-assisted cleavage (the sign could invert)

**Claim.** The chains are *required* for cleavage rather than
obstructive -- the protease docks onto them to position itself.

**Basis -- two results, and the second is for the right enzyme.**

1. ADAMTS5 is reported to dock onto two N-terminal GAG chains of
   versican-V1 in order to cleave at Glu441-Ala442
   (https://pmc.ncbi.nlm.nih.gov/articles/PMC4183820/). Shown for
   ADAMTS5, not ADAMTS-4.

2. **ADAMTS-4 itself requires CS for efficient cleavage of aggrecan in
   the CS-2 domain** (Miwa, Gerken & Hering 2006,
   https://doi.org/10.1016/j.matbio.2006.07.004). Chondroitinase
   ABC-treated aggrecan was cleaved less efficiently than CS-substituted
   aggrecan; the same result was obtained independently by expressing
   aggrecan in a xylosyltransferase-deficient cell line, so it is not a
   chondroitinase artefact; and MMP-13, which prefers the same region,
   showed no CS dependence, so it is specific to ADAMTS-4.
   **ADDED 2026-12-13. It was published in 2006 and this repository
   missed it until then.** See METHODS.md 10.

**So the enzyme gap in this entry is closed.** H2 no longer rests on
extrapolating from ADAMTS5 to ADAMTS-4; there is a direct ADAMTS-4
result, on a lectican, with two independent routes to the CS-deficient
substrate and a negative control enzyme. Weigh H1 and H2 accordingly --
H1's own basis is a proximity that `null_model.py` shows is not closer
than chance (G13), and an occupancy that `coverage.py` provisionally
puts at a few percent on brevican.

**What it predicts.** ChABC first makes cleavage **worse**. Exactly
opposite to H1, with the same geometry as input.

**Why this is the important hypothesis.** H1 and H2 are not
distinguished by any calculation in this repository. Geometry establishes
that the chain is close enough to interact; it cannot say whether
"close" means blocking or holding on. Only an experiment separates them.

### Could H2 be modelled after all? Threshold versus window

Geometry cannot separate H1 from H2 **on proximity**, because both
require a chain near the bond. But the two hypotheses differ in the
SHAPE of what they predict, and shape is computable.

| | H1 -- blocking | H2 -- docking |
| --- | --- | --- |
| Prediction vs separation `d` | **monotonic** -- any chain that reaches obstructs; nearer is worse for cleavage | **a window** -- cleavage is best at some intermediate `d` |
| Chains required | **one** is enough to shield | possibly **two**, per the ADAMTS5 result |
| Signature | threshold | **non-monotonic optimum** |

The docking mechanism is geometrically fussier than blocking. The
protease has to place its catalytic site on the scissile bond *while*
its ancillary domain grips a chain. That is satisfiable only over a
range of anchor distances: too near and the chain cannot span from its
anchor to the ancillary domain; too far and it cannot reach at all.
Blocking has no such upper limit -- it only gets easier as the chain
gets closer.

**So H2 predicts a non-monotonic optimum in `d`, and H1 predicts a
monotonic threshold.** That is falsifiable without ever resolving what
the chains "do" directly.

**Second signature, from the source finding itself.** The ADAMTS5 result
is specifically that docking required **two** N-terminal GAG chains
(https://pmc.ncbi.nlm.nih.gov/articles/PMC4183820/). If that
stoichiometry carries to ADAMTS-4, H2 needs **two** chains within range
of one bond while H1 needs only one. Chain count per bond is therefore a
second discriminator, and it is computable from the site lists this repo
already produces -- though it runs straight into the occupancy problem,
since two chains within range requires two sites both actually occupied.

### What it would take

**One new input: the spacing between ADAMTS-4's catalytic site and its
ancillary (spacer) domain.** With that distance, the window's bounds
follow from the same worm-like chain machinery already here -- a chain
of contour `Lc` anchored `d` residues away can reach an annulus, not a
disc, and the question becomes whether the ancillary domain's position
falls inside it.

**The honest objection.** That is structural information, and this
repository's stated position is that it contains no three-dimensional
coordinates and does no structural modelling. Taking enzyme dimensions
as an input would be a real change in kind, not a small extension, and
the README's description of the work would have to change with it. Worth
doing only deliberately.

**And the number does not currently exist.** Checked 2026-11-28: there
is no full-length ADAMTS-4 structure. The available one (PDB 3b2z)
covers the catalytic and disintegrin domains only, and the arrangement
of the ancillary domains relative to the catalytic site is unreported.
So this route is blocked on missing data rather than on the scope
decision -- **see GAPS.md G9**, which records what would unblock it and
why the README rewrite was deferred.

### Can the substrates in hand test it?

Partly, and the limitation matters. The scan has produced a natural
spread of separations:

| Substrate | d |
| --- | --- |
| Brevican | 18 |
| Versican V1 / V0 (predicted) | 66 |
| Versican V1 / V0 (curated) | 120 |
| Versican V2 | 161 |

If H2 held, cleavage efficiency across that series should be
**non-monotonic**; under H1 it should fall off monotonically as `d`
grows. Tempting -- but **confounded**. These substrates differ in
sequence, chain number, chain length, occupancy and isoform context, not
only in `d`. A non-monotonic result across them would have many
explanations besides a docking window.

**The clean version** is a linker-length series within a single scaffold:
one substrate, one bond, one attachment site, with the intervening
linker lengthened or shortened by engineering. That varies `d` and holds
everything else fixed, which is what makes a window interpretable. It is
a construct-design experiment, not an analysis -- but it is the
experiment the geometry argues for, and worth stating because it is
cheaper to design than to discover later.

**Status: logged, not pursued.** Nothing here is implemented. It is
recorded because H2 was previously written off as purely experimental,
and that was too strong -- the monotonic/window distinction is a real
computational handle, blocked on one structural number and on a decision
about whether this project is willing to use one.

---

## Weighing H1 against H2: the argument from aggrecan

**Stated 2026-12-13, BEFORE any experiment. This is a prediction, not a
result, and it is recorded here so that it cannot be narrated after the
fact -- the same discipline `null_model.py` used for G13.**

### The argument

> Aggrecan carries by far the most CS chains of any lectican, so if
> chains obstruct ADAMTS-4 anywhere, aggrecan is where obstruction
> should be most severe. Yet ADAMTS-4 cleaves aggrecan's CS-2 site
> **more** efficiently with its chains present than without them. If
> dense chains do not prevent cleavage there, sparse chains are
> unlikely to prevent it on brevican.
>
> **Therefore H2 is the better-supported hypothesis, and H1 -- this
> repository's founding hypothesis -- is probably wrong.**

### The premises, each with its standing

| | Premise | Standing |
| --- | --- | --- |
| 1 | Removing CS reduces ADAMTS-4 cleavage of aggrecan at CS-2 | **Measured.** Miwa 2006, two independent routes to CS-deficient substrate, with MMP-13 as a CS-independent control enzyme. METHODS.md 10 |
| 2 | Aggrecan's CS-2 site sits inside the chain-dense region | **Structural fact**, from where the site is, not from any model here |
| 3 | Brevican carries ~3 chains against aggrecan's ~100+ | Reported counts, not measured occupancies (G4) |
| 4 | Steric blocking at brevican's bond is small | **Model output, UNVERIFIED.** `coverage.py` gives 0.17-10.5%, and that model is crude by its own docstring |

Premises 1 and 2 carry the argument. Premises 3 and 4 only make it
quantitative; if 4 were withdrawn entirely the argument would still
stand on 1 and 2.

### What else points the same way

- ADAMTS5 docks on versican-V1's N-terminal GAG chains to cleave at
  Glu441-Ala442 -- a second enzyme, a second substrate, same direction.
- Deleting ADAMTS-4's substrate-gripping spacer domain costs it
  **167-fold** in versicanase activity, against 19-fold for ADAMTS5
  (STRUCTURE.md 1). An enzyme that collapses without its gripping end
  is an enzyme that needs something to grip.
- Miwa's own interglobular result is a **competition** between keratan
  sulfate and chondroitin sulfate for ADAMTS-4 binding, not an
  obstruction effect -- so even the one site that behaves differently
  behaves differently for grip reasons, not steric ones. METHODS.md 10.

### What H1 has left

- A chain that **can** reach the bond, 4.0x over (README, reach.py). But
  reaching is not occupying, and the occupancy estimate is a few percent.
- A separation of 18 residues that is **not closer than chance**,
  p ~ 0.38 under two independent nulls (G13).

### What would overturn this argument -- written down in advance

Any one of these, and the argument fails:

1. **The experiment gives the rising shape.** Arm 4 exceeding arm 6
   exceeding arm 3 is H1's signature (`kinetics.arm_predictions`). If
   that is what the bench returns, this argument was wrong.
2. **A published CS-obstruction result at an interglobular-position
   bond.** None was found, and the one case checked turned out to be
   about keratan sulfate. If such a result exists, premise 2's
   generalisation breaks.
3. **Brevican's interface turns out not to resemble aggrecan's.**
   Different protein, different enzyme-substrate contacts. The argument
   assumes a transferable mechanism and cannot prove one.
4. **Occupancy at Ser418 is near 100% and the chain is unusually long.**
   Then brevican's chain density at the bond might approach aggrecan's
   locally, and the "sparse versus dense" contrast dissolves. G4.

### What this argument is NOT

It is **not evidence that H2 is true.** It is a reason to expect H2,
assembled from other people's measurements on other molecules. Nothing
in this repository has been tested at a bench, and that includes this.

The claim that may be made from it:

> *The published evidence points toward H2, against this project's
> founding hypothesis. Here is the argument, here is what would
> overturn it, and here is the experiment that decides.*

The claim that may **not** be made from it:

> *We showed that chondroitin sulfate chains assist ADAMTS-4.*

### Why it is recorded rather than acted on

The repository was built around H1. Finding that the weight of evidence
runs the other way is the kind of conclusion most likely to be softened,
delayed, or quietly dropped. Writing it down in advance, with its own
falsification conditions, is the only way to stop that happening -- and
if the experiment returns H1's signature, this section stays exactly
where it is as the record of a prediction that failed.

A plain-language version of this argument, for readers who want the
shape before the sourcing, is in PICTURE.md 6.

## H3 -- Regulated occupancy (speculative, flagged as such)

**Claim.** Ser418 carries either a phosphate or a CS chain, so the cell
could modulate its own shielding.

**Status: weak, and deliberately not pursued.** Ser418 has one hydroxyl,
so the two modifications genuinely compete -- but per METHODS.md 7 they
have **never been observed in the same species**: CS attachment is
experimental in human only, phosphorylation in rat only, each propagated
to the other by homology, and the phospho call comes from a
high-throughput screen.

**Why it is recorded anyway.** It is one plausible mechanism by which
site occupancy could be well below 100%, which is the cap on H1's effect
size. It earns a line in this file and no further work until someone
observes both modifications in one sample.

---

## HT -- The therapeutic hypothesis, and why it is not H0

**Claim.** ChABC and ADAMTS-4 together reduce the inhibition of axonal
regrowth **more than either alone, and more than their sum**.

This is the claim that motivates the entire project, and until
2026-11-30 it had no number, no readout and no section. That omission
mattered, because it was being conflated with H0.

**It is not H0.** H0 is strictly additive: `effect(A+B) =
effect(A) + effect(B)`. HT asserts **super-additivity**, which is a
different claim requiring different evidence -- a dose-response surface
and a formal interaction test (Loewe additivity or Bliss independence),
not a fixed-dose comparison.

**It is downstream of H1 and H2, not parallel to them.** They predict
opposite signs for the interaction term:

| | Mechanism | Predicted interaction |
| --- | --- | --- |
| **H1** | chains obstruct | **synergy** -- ChABC unmasks substrate, ADAMTS-4 cuts more |
| **H2** | chains are required | **antagonism** -- ChABC removes what ADAMTS-4 needs |

So H1 and H2 are candidate *explanations* for HT's sign. HT is the
outcome; they are two of its possible mechanisms.

**The readout is different, and this repository does not have it.**
H0-H2 are measured as cleavage of one bond. HT is measured as neurite
outgrowth, or another functional assay, on the resulting matrix. Nothing
in this repository measures function, and the inference from "bond cut"
to "inhibition reduced" is assumed at every step without being stated.

### HT-a to HT-g -- mechanisms that produce a combined effect without any geometry

The important consequence: **HT can hold even if H2 wins.** These routes
require no per-molecule shielding at all, and several require no
geometry whatsoever. None of them were in this repository before
2026-11-30.

- **HT-a -- Disjoint substrate coverage. WEAKENED 2026-12-13, see
  METHODS.md 11.** As written, this said ChABC strips GAG from *all*
  CSPGs including ones ADAMTS-4 cannot cleave, while ADAMTS-4 cleaves
  lectican cores that ChABC leaves intact -- non-overlapping targets,
  strict additivity, no interaction term.
  **Two problems.** First, on a lectican both enzymes act on the *same
  molecule*: ChABC on its chains, ADAMTS-4 on its core. The targets are
  disjoint by *site*, not by *molecule*, and whether cutting one site
  changes the other is exactly what H1 and H2 ask. So "no interaction
  term" is self-undermining on precisely the substrates that matter.
  Second -- and this is now fatal -- **the set of molecules that only
  ChABC can touch is empty.** Phosphacan and neurocan are ADAMTS-4
  substrates (METHODS.md 11) and so is NG2 (METHODS.md 12). HT-a needed
  molecules outside ADAMTS-4's range and there are none in the scar
  table. **HT-a is dead**, not weakened. What replaces it is in C1
  above: the two enzymes are complementary on the same molecules, not
  across different ones.
- **HT-b -- Distinct inhibitory signals.** CS chains inhibit growth
  cones through receptor binding in a sulfation-dependent way; the
  lectican core contributes through matrix architecture. Removing each
  abolishes a different inhibitory channel. Separable by receptor-binding
  assay rather than by cleavage.
- **HT-c -- Lattice disassembly.** Lecticans crosslink to hyaluronan
  through the G1 domain. Core cleavage releases the G3-bearing fragment
  and breaks the lattice; chain stripping does not. Readout is matrix
  permeability or perineuronal-net staining.
- **HT-d -- Transport and access.** ChABC lowers matrix charge density
  and viscosity, improving ADAMTS-4 **diffusion through tissue**. This
  produces strong synergy with zero per-molecule shielding. **It is the
  mechanism that most threatens this project's framing**, because a
  solution-phase in vitro assay cannot see it, and it may dominate in
  vivo -- which would make the geometry largely irrelevant to the
  therapeutic question in either direction.
- **HT-e -- Product bioactivity.** Cleavage fragments are themselves
  bioactive. The combination changes which fragments exist, and those
  carry their own activity, possibly adverse. This confounds "more
  cleavage is better" directly.
- **HT-f -- Sulfation pattern.** Inhibitory potency depends on the
  4S/6S ratio and on CS-E content, which shift after injury. ChABC
  removes all of it, so benefit per chain removed is not constant, and
  it moves with the **C2** time course.
- **HT-g -- The enzyme as a signal.** ADAMTS-4 may extend neurites
  *without cleaving anything*, by engaging a cell-surface protein and
  activating ERK. **Weak, and weaker than its restatement suggests.**
  Source: Hamel et al., "Multimodal signaling by the ADAMTSs promotes
  neurite extension," *Exp Neurol* 2008;210:428-440 (PMC2614334), where
  a catalytic-domain point mutant E362Q increased neurite length.
  **Three limits, read in the primary 2026-12-23:**
  (i) the paper never demonstrates E362Q is catalytically dead --
  inactivity is asserted and cited to Gao 2004, and the paper's only
  cleavage assay tested wild-type enzyme;
  (ii) the mutant experiment is a **single neuronal culture**, its
  replicate's data not shown ("A single independent neuronal culture was
  utilized", Fig 4 legend);
  (iii) **no ERK measurement was made with the mutant at all** -- the
  entire MAP-kinase link rests on purified wild-type protein.
  **And the limit that matters most: the mutant was tested only on
  poly-L-lysine/laminin, never on a CSPG-inhibitory substrate.** The
  authors concede "at least on an artificial laminin substrate"; their
  CS-substrate data are "preliminary, unpublished" and not shown.
  Mohamedi et al. 2020, *Biomolecules* 10:403, nonetheless restates the
  claim without hedging: "this proteolytic activity toward proteoglycans
  seems to not be necessary to stimulate neurite extension in cultured
  neurons."
  **Consequence, stated so it is not over-read in either direction:**
  HT-g does **not** undermine the stage 1 cleavage readout, because the
  condition under which it would -- CSPG inhibition present -- has never
  been tested. It is directly testable with a catalytically dead control
  in the stage 2 outgrowth design, and that is where it belongs.

**Status: HT-a to HT-g are logged, none are modelled, none are tested.**
They are recorded because the project had been treating "shielding
versus docking" as an exhaustive account of how the two enzymes could
interact, and it is not. HT-a and HT-d in particular are more likely to
dominate in tissue than anything in H1 or H2.

**What this means for the geometry work.** It is not undermined -- H1 and
H2 remain the per-molecule question, and the geometry is the right tool
for it. What changes is the claim that may be made from a geometric
result: it bears on mechanism at one bond on one molecule, not on
whether the combination therapy works.

---

## The experiment that discriminates H0 / H1 / H2

In vitro, on native or recombinant brevican. Feasible with commercially
available reagents; no animal work required for the core design.

### Conditions (minimum six arms)

1. Vehicle
2. ChABC alone
3. ADAMTS-4 alone
4. **ChABC -> wash -> ADAMTS-4**
5. **ADAMTS-4 -> wash -> ChABC**
6. ChABC + ADAMTS-4 simultaneously

Arms 4 and 5 are the whole point. Arms 2, 3 and 6 are what make arms 4
and 5 interpretable.

### Readout

Quantify the ADAMTS-4 cleavage product, not total degradation:

- neoepitope-specific immunoblot against the new N- or C-terminus
  generated at Glu400-Ser401, or
- LC-MS/MS quantification of the peptide spanning the cut.

Total-degradation readouts cannot separate "ADAMTS-4 cut more" from
"ChABC removed more mass", which is precisely the confound the
hypotheses differ on.

### Reading the result

| Observation | Supports |
| --- | --- |
| arm 4 = arm 5 = additive | **H0** -- no shielding |
| arm 4 > arm 5, arm 5 = arm 3 | **H1** -- shielding |
| arm 4 < arm 3 | **H2** -- chains assist |

### Controls and confounds that must be handled

- **The washes are load-bearing.** Without enzyme removal between
  steps, arm 5 becomes arm 6 and the order comparison collapses.
- **ChABC truncates, it does not shave clean, and the stub is bigger
  than stated here before.** It digests CS to disaccharides but leaves a
  residual stub attached to the serine. An earlier version of this file
  put that stub at "~1-2 nm" and concluded it "should not shield across
  6.3 nm". **Both numbers were guesses and the second was too
  comfortable.**

  The glycoproteomics workflows that map these sites run ChABC and then
  search for a **residual hexasaccharide**. **Six sugars is not three CS
  disaccharides**, which is how this file used to model it: four of the
  six are the chondroitinase-resistant linkage region
  (GlcA-Gal-Gal-Xyl-O-Ser) and only two are CS. The composition is
  corrected and the number is now computed and tested
  (`reach.chabc_stub_reach()`, METHODS.md 5b) rather than quoted:

  | | Reach |
  | --- | --- |
  | Chondroitinase **AC** stub, tetrasaccharide | 1.81 nm |
  | **ChABC** stub, hexasaccharide | **2.67 nm** |
  | ChABC stub, octasaccharide variant | 3.51 nm |
  | Brevican linker, fully extended | 6.30 nm |
  | Brevican linker, as a worm-like coil | **2.17 nm** |

  The 2.67 nm figure is unchanged, because six sugars and three
  disaccharides have the same contour -- the old model was right by
  arithmetic accident. Unlike the chain reach, the stub is rod-like
  (reach/contour 0.96) so this number does **not** depend on the
  persistence length.

  So against the **conservative** bound the stub clearly cannot reach
  the bond (2.67 < 6.30). Against the **coil** estimate it marginally
  can (2.67 > 2.17, ratio 1.23).

  **Consequence for arm 4 of the experiment.** A null result in the
  ChABC-first arm could be a false negative -- the stub still reaching --
  rather than evidence against H1. The margin is small and rests on the
  coil model, so this is a flagged uncertainty rather than a finding. It
  does mean the experiment tests "chain truncated to six sugars", not
  "chain absent", and that a genuinely chain-free control would need
  something other than ChABC: a xylosyltransferase-null background, or a
  Ser-to-Ala mutant at the attachment site.

  **New, and actionable: chondroitinase AC leaves a stub that cannot
  reach the bond at all** (1.81 nm against a 2.17 nm coil linker),
  because it leaves the bare linkage tetrasaccharide where ABC leaves
  the hexasaccharide. AC is therefore the better control for *stub
  length*. It is a worse one for *chain coverage* -- ABC accepts both
  uronic acid epimers and AC cannot cleave IdoA-containing regions -- so
  the two belong as separate arms, not as substitutes. See METHODS.md 5b.
- **Dose matters.** Fixed-dose comparisons can show "more than additive"
  only crudely. A proper synergy claim (Loewe additivity / Bliss
  independence) needs a dose-response surface for both enzymes.
- **Occupancy caps arm 4.** If only a fraction of molecules carry a
  chain at Ser418, that fraction is the ceiling on the H1 effect. A null
  result is therefore ambiguous between "no shielding" and "shielding,
  but almost nothing was glycanated" -- which is why occupancy (below)
  should be measured in the same material.
- **Versican V3 is a free negative control.** It carries no GAG domains,
  so ChABC cannot change its cleavage. If it does, something is wrong
  with the assay rather than the biology.

---

## Occupancy: what fraction of Ser418 actually carries a chain?

The ceiling on H1, and the single most valuable unknown in the project.

**It cannot be computed.** Occupancy is a stoichiometry -- a property of
a population of molecules in a tissue -- not a property of a sequence.
No amount of sequence or polymer analysis yields it.

What computation *can* contribute:

- **Bounds from existing data.** Glycoproteomics datasets that report
  both modified and unmodified forms of the same peptide give a crude
  ratio. Phospho-stoichiometry data at the homologous rat site would
  bound CS occupancy from the other side, since the two compete.
- **A constraint from chain counts.** Brevican reportedly carries 1-3
  chains when glycanated, across 4 candidate sites -- which bounds
  per-site occupancy if chains distribute among them.
- **Treating it as a swept parameter**, which is what this repo does
  now. Reporting the predicted effect *as a function of* occupancy turns
  the unknown into an axis and answers the more useful question: how high
  would occupancy have to be for this to matter clinically?

**The measurement**, for whoever does it: ChABC-release followed by
quantitative MS of the Ser418-containing peptide, before and after, in
the same brain material used for the cleavage assay.

---

## Substrate priority -- and why scar tissue reorders it

The therapeutic target is **glial scar**, not healthy brain, and the
abundance ranking is not the same in the two.

In healthy adult brain, brevican is described as the most abundant CSPG.
In the injured CNS the picture changes:

| Molecule | In the scar | ADAMTS-4 substrate? |
| --- | --- | --- |
| **NG2 / CSPG4** | strongest; "massive production", still present 6 months post-lesion | **YES -- cleaved** (Jiang 2023, METHODS.md 12). *Adamts4* knockout impedes NG2 proteolysis |
| **Neurocan** | major astrocyte-derived scar component; onset 3-4 d, peaks 8-14 d | **yes, degraded** (Tauchi 2012); **site still unmapped** (G1) |
| **Versican** | moderately up at 2 weeks | yes (Glu441-Ala442 / Glu405-Gln406) |
| **Brevican** | moderately up; one report has it falling to a trough at 48 h then rising; a 2003 review says brevican and versican are absent from the **chronic** scar | yes (Glu400-Ser401) |
| **Phosphacan** | conflicting -- down at 7 d in one study, peaking at 2 months in another | **yes, degraded** (Tauchi 2012, METHODS.md 11); site unmapped |

Mostly rodent contusion/compression models; human and chronic-phase data
are thinner, and **no study quantifies all of them in one tissue at one
timepoint**. Treat this as a qualitative reordering, not a measurement.

### Three consequences

The first two are **constraints**, not hypotheses -- see the index.

**C1 -- WITHDRAWN 2026-12-13. It is false. See METHODS.md 12.**

ADAMTS-4 cleaves **every** CSPG in the scar table: brevican and versican
with mapped sites, neurocan and phosphacan by degradation (Tauchi 2012),
and **NG2 itself** -- *Adamts4* knockout impedes NG2 proteolysis in
oligodendrocyte precursor cells (Jiang 2023). The therapy does not reach
a minority of scar CSPG. It reaches all of it.

**This removes the project's main stated limitation and creates a
better question in its place:** if ADAMTS-4 alone reaches every
substrate, what does ChABC add? The answer is not more molecules but a
different *part* of the same ones -- ADAMTS-4 releases cores with their
CS chains still attached and still inhibitory through PTP-sigma, and
ChABC removes those chains. Each enzyme leaves exactly what the other
takes.

The rest of this entry is the reasoning as it stood before, kept because
three successive architectural arguments were wrong and that is worth
not repeating.

This previously read: NG2 dominates the scar and ADAMTS-4 cannot cleave
it, because ADAMTS-4 recognises lectican architecture and NG2 is a
transmembrane proteoglycan with no G1/G3 domains; therefore the therapy
reaches only a minority of scar CSPG. **The reasoning was invalid and
one of its conclusions was false.**

Invalid because ADAMTS-4's substrate range is not confined to lecticans
-- COMP, decorin, fibromodulin, biglycan, fibronectin and matrilin-3 are
reported substrates. "Not a lectican" predicts nothing.

False because phosphacan, listed here as unreachable, is degraded by
ADAMTS-4 in Tauchi 2012 -- the same paper this project's brevican result
comes from. Neurocan likewise.

**NG2 has since been checked, and it is a substrate too.** *Adamts4*
knockout impedes NG2 proteolysis in OPCs (Jiang 2023, METHODS.md 12),
which closed G14 on the same day this entry was first written and
removed the ceiling's last candidate member. NG2 is the most abundant
scar CSPG by these reports, so its being reachable widens the therapy's
scope instead of capping it. **Not one molecule has been shown to be
outside ADAMTS-4's reach**, and this constraint must not be quoted as
though one had.

Two further things changed with it. The old entry said "nothing about it
is testable -- it follows from ADAMTS-4's substrate specificity." That
was the error in one sentence: substrate specificity is an empirical
question, and it is tested by incubating the enzyme with the substrate,
which is what Tauchi did. C1 **is** testable, cheaply, and the test has
already been run for three of the five molecules in the table. And
because the reachable fraction of the scar is larger than stated, the
achievable effect is bounded *less* tightly than this repository has
been claiming -- a correction that runs in the project's favour, which
is the kind most likely to go unexamined.

**C2 -- substrate composition is time-dependent, and this model is not.**
Every number in this repository is static, but brevican may be falling
at 48 h while neurocan peaks at 8-14 d. "Which substrate dominates" has
no single answer; it has a time course. That makes **timing of
administration** a design parameter, not a detail -- and a prediction
this project could make if the per-substrate geometry were known.

**Neurocan is the highest-value addition, and is blocked.** It is a
lectican, a major scar component, and reviews list ADAMTS-4 among its
proteases -- but **no residue-level ADAMTS-4 cleavage site was found.**
The well-characterised neurocan cut is MMP-2's, at Met638-Leu639, which
is a different enzyme and cannot stand in. Without a mapped site there is
no `d` to compute, so neurocan cannot enter the geometry analysis at all.

Human neurocan is UniProt **O14594** (gene CSPG3). The blocking question
for whoever picks this up: *has any study mapped an ADAMTS-4 cleavage
site on neurocan?* The review to check first is "Hyalectanase Activities
by the ADAMTS Metalloproteases"
(https://pmc.ncbi.nlm.nih.gov/articles/PMC8000579/), which has a
dedicated neurocan section. If the answer is no, that is a publishable
gap rather than a dead end -- the geometry method is ready and waiting
on one number.

---

## Validating the attachment-site rule without circularity

`find_sites.py` scores Ser-Gly/Gly-Ser dipeptides with an acidic-flank
requirement. The acidic requirement came from Yamada et al., and
`tests/test_known_sites.py` validates against **Yamada's sites** -- so
the threshold was tuned on the data it is tested against. METHODS.md 4
says so, but the repo should not lean on that test as independent.

**DONE (2026-11-28).** Seidenbecher et al. scored rat brevican on the
**motif alone** -- no acidic criterion, different species, different
group -- so their sites are blind to the fitted threshold. Running the
rule on rat P55068 is therefore a real out-of-sample test. Results in
METHODS.md 4 and `tests/test_rule_generalisation.py`:

- motif-only scan finds **13** candidates; Seidenbecher independently
  report **13**. Exact agreement.
- `min_acidic=2` recovers **4/4** of their sites, over-calling 3.
- `min_acidic=3` recovers only 2/4.

So the threshold generalises, and the choice of 2 over 3 is now supported
by data neither value was tuned on. Precision is worse out of sample
(57% vs 75%), so on a new protein expect over-calling.

Curated CS attachment sites in the other lecticans (aggrecan, versican,
neurocan) remain a second independent set, annotated from different
literature, and have not been used.
