# What was added 2026-12-13, and why none of it is a result yet

Three files went in today. **Everything they produce is provisional.**
This file exists so that nobody -- including whoever wrote it -- can
later mistake any of it for a finding. It should be deleted only when
each item below has either been verified or removed.

| File | What it adds | Status |
| --- | --- | --- |
| `src/kinetics.py` | the time axis `reach.py` lacks; H0/H1/H2 as one nested formula | internally tested, **no measured constant anywhere in it** |
| `src/coverage.py` | occupancy: not "can a chain reach" but "how often does it" | internally tested, **crude by its own docstring** |
| `src/run_kinetics.py` | writes four provisional CSVs to `results/` | plumbing |
| `tests/test_kinetics.py` | 6 checks | passing |
| `tests/test_coverage.py` | 3 checks | passing |
| `figures/` | the three-shapes figure and the script that builds it | **drawn from `kinetics.py`, so it inherits its status** -- a design illustration, not data |

**Not covered by this file:** `src/cleavage_motif.py` and its test, which
were committed separately (`a477974`). That module is deterministic
string matching with no fitted or assumed constant, and its result is a
**negative** -- 0/5 recall on the bonds this repository has mapped --
asserted by its own test. Nothing in it can be mistaken for a finding in
the way the modules above can.

The new CSVs are **deliberately left ignored** by `.gitignore`, unlike
the committed snapshots. They are model output, not measurement, and
committing them would put them on the same footing as the sequence
results. Do not add them to the allowlist until this file is gone.

---

## 1. H0, H1 and H2 are one formula with a dial

Not three claims. `f(g)`, the multiplier on ADAMTS-4's cleavage rate:

    H0   f = 1
    H1   f = 1 - s*g
    H2   f = (1 - a) + a*g

Both reduce to H0 at dial zero, which is asserted by a test. For H1, `s`
is bounded above by **site occupancy** -- G4, the project's stated
ceiling on H1 -- and, as of today, also from below the steric estimate in
`coverage.py`. Both bounds are needed; neither is measured.

## 2. Arm 5 of the registered panel carries no information

`HYPOTHESES.md` reads H1 off "arm 4 > arm 5, arm 5 = arm 3". **The
second half is true by construction under all three hypotheses.** Once
ADAMTS-4 is washed out, later ChABC cannot change how much bond was
already cut, so arm 5 is arm 3 with extra steps.
`kinetics.arm5_is_informative` asserts the difference is zero for H0, H1
and H2 at every `r` in the sweep.

What arm 5 actually measures is **wash carryover** -- an imperfect wash
drifts it toward arm 6. Worth running, worth registering, but it is a
different claim from the one written down.

**This affects a pre-registered decision rule and belongs in A4.**
Conditional on the wash being perfect and the readout being
neoepitope-specific rather than total degradation; both are specified in
the registered design, so the conclusion follows -- but it follows from
the design, not from data.

## 3. The discriminating signature survives the unknown rates

Sweep the gap between the two enzymes and plot ADAMTS-4 cleavage:

| | shape |
| --- | --- |
| H0 | flat |
| H1 | rising |
| H2 | falling |

Distinct at every `r` from 0.25 to 4 (`tests/test_kinetics.py` 4), judged
on the endpoints. So the experiment can discriminate without anyone
knowing k1 or k2 -- **but only outside a blind window.**

**Corrected 2026-12-14.** This section previously said the H1 and H2
predictions overlap below about 29% stripped and separate only above
it. They do not overlap anywhere: at 9.5% stripped H1 is 0.34-0.43 and
H2 is 1.06-1.24. Near 29% both bands cross *through 1* and swap order,
which is what the old test -- `min(H1) <= max(H2)`, a test for "H1
entirely above H2" -- was detecting. `blind_window` in
`figures/make_interval_shapes.py` now reports the **three-way margin**:
the closest any two of the three bands get, in units of the reference
arm, so it is directly comparable to assay precision once somebody
specifies one. At the reference settings some pair is within 5% between
**14.8% and 36.9% stripped**; every pair stays 10% apart past **46.2%**
and 20% apart past **58.5%**. In the middle of the range the binding
pair is **H2 against H0**, not H1 against H2, which is why an
H1-vs-H2 test put the limit in the wrong place.

**The window is not a constant.** `make_interval_shapes.py --sweep`
moves it with the two chosen constants: `t_observe` 0.3 gives 5.8-19.7%,
0.7 gives 14.8-36.9%, 1.0 gives 16.5-47.3%, and 1.5 flattens every curve
so that no stripping level discriminates at all. At coupling strength
0.5 nothing separates below 57.7%; at 0.25, nothing anywhere. Neither
constant has been measured, so the window's position is itself
unverified, and the experiment's power depends on an effect size nobody
has bounded.

**One design decision carries this**, and it is recorded in
`arm_predictions`: ADAMTS-4 gets the same exposure in every arm
containing it. Read every arm at a common wall-clock endpoint instead
and H0 declines with gap too, making the signature an artefact of
readout timing.

## 4. The clearance ceiling, narrowed

Under H2 at **a = 1 only**, clearance saturates at `1 - exp(-r)` -- 63% at
r = 1, 22% at r = 0.25 -- regardless of dose or time. An earlier
statement of this was too strong: **at a < 1 there is no cap**, only
slower clearance. Both halves asserted by a test.

## 5. Reaching is not occupying, and for brevican the gap is large

`reach.py` says a chain covers the bond 4.0x over. `coverage.py` asks how
much of the time.

**Corrected 2026-12-13; the first version of this section was wrong.**
It took a single distance and multiplied by a chain count, as if every
chain sat the same distance from the bond. Brevican's four candidate
sites are at residue gaps of **18, 175, 187 and 215**. The calculation
now uses each site's own distance (`blocked_fraction_per_chain`), and
across the probe sweep gives

**0.14% to 20.1%** at brevican's four sites.

**That range widened on 2026-12-14, and the earlier 0.17-10.5% was too
narrow for a reason worth recording.** Only the probe radius was being
swept -- the parameter this module *invented*. Chain size sat fixed at 44
disaccharides, even though METHODS.md 5 calls chain size "the weakest
input" and gives its honest range as 20-60. Sweeping the invented
parameter while pinning the acknowledged-weakest sourced one understated
the uncertainty by about half. Both are now swept together
(`sweep_two_unknowns`, `sweep_bounds`):

| disaccharides | probe 0.5 nm | 1.0 | 1.5 | 2.0 |
| --- | --- | --- | --- | --- |
| 20 | 0.35% | 2.77% | 9.04% | 20.11% |
| 30 | 0.24% | 1.91% | 6.31% | 14.32% |
| 44 | 0.17% | 1.37% | 4.55% | 10.46% |
| 60 | 0.14% | 1.08% | 3.58% | 8.28% |

**And persistence length was never varying at all.** `segment_density`
accepted `persistence_nm` and silently discarded it, because
`reach.cs_chain_reach` did not take it -- so a sweep over the published
4.0-12.7 nm range returned a flat line and looked like insensitivity.
It is not insensitive: across that range the blocked fraction moves
**1.13% to 3.83%**, a 3.4-fold effect that was invisible. Fixed
2026-12-14 by giving `cs_chain_reach` the parameter; defaults are the
sourced values, so no previously published number moved.

**The aggrecan figure is withdrawn.** This section previously read "at
aggrecan's 120 chains the same model gives 5% to 96%". Aggrecan's
attachment sites sit in a different flexible region from its cleavage
bond with a folded domain in between, and a worm-like chain cannot
describe a path through a folded domain. The repository refuses aggrecan
everywhere else (G7) and `coverage.py` now refuses it too. **The 5-96%
figure must not be quoted.**

A summary circulated saying "0.1 to 0.8%". It was never that: it was
0.1 to 8% under the superseded single-distance version, and is 0.17 to
10.5% now.

These are not contradictory results -- they are the two halves of H1, and
the repo previously had only the first. A chain explores ~25 nm and the
bond is one small region inside that volume.

**If this survives scrutiny it weakens H1's mechanism on the one
substrate the project's conservative case rests on, and predicts that
steric blocking should be visible on aggrecan and not on brevican.**
That is a substrate-based discriminator, independent of the timing one.

Two caveats that could overturn it, both in the module docstring: the
model is an ideal chain (no excluded volume, no electrostatics, and CS
is a dense polyanion), and it measures instantaneous occupancy rather
than blocking over a productive encounter. If ADAMTS-4 needs a
long-lived clear approach, this underestimates, possibly badly.

A third thing, which cuts the other way and is worth noting: the
extended-versus-coil linker distinction that `reach.py`'s verdicts hinge
on moves this answer by at most 8%, because the chain reach dwarfs both
bounds. The parameter that matters most there barely matters here.

---

## What has to happen before any of this is quotable

1. **Probe radius.** Unsourced. No ADAMTS-4 catalytic-cleft dimension
   was found. Until there is one, only the shape across the sweep may be
   reported, never a value.
2. ~~**Miwa 2006 into HYPOTHESES.md.**~~ **DONE 2026-12-13**, commit
   `84a2e49`. H2's entry now carries the ADAMTS-4 result itself rather
   than resting on the ADAMTS5/versican extrapolation, METHODS.md 10
   records the two-route design and the MMP-13 control, and the
   consequence has been followed through: H1 was demoted (`d827394`)
   and brevican's registered prediction amended from increase to
   decrease.
3. **A4.** Section 6 still has no effect-size threshold, no n and no
   test. Everything above is a prediction about an experiment whose
   decision rules are not yet fixed.
4. **Independent check of the Gaussian density assumption** against any
   measured tethered-GAG segment profile, if one exists. Not searched
   for yet.
