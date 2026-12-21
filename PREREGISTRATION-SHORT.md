# Does removing chondroitin sulfate make brevican easier for ADAMTS-4 to cut?

Short-form pre-registration, 2026-12-21. Full version: `PREREGISTRATION.md`.
Supporting computation, provenance and the open-gaps ledger: this repository.

---

## The question, and why the answer is worth one blot

ChABC strips chondroitin sulfate chains. ADAMTS-4 cleaves lectican core
proteins. Both are proposed for degrading the glial scar, and **nobody
has tested them together.** If the chains obstruct ADAMTS-4's cleavage
site, ChABC must be given first. If they are required for it, giving
ChABC first makes things worse. The order of a two-enzyme therapy
depends on which is true, and the two possibilities are opposite.

One four-arm cleavage assay returns the sign.

## Substrate: human brevican, one bond

**Brevican is the only lectican where a conservative geometric verdict, a
single mapped ADAMTS-4 bond, and a commercial source coexist.** That is
the reason for choosing it, and it is a reason about tractability, not
about biological importance -- NG2 is the more abundant scar proteoglycan
and is not modelled here.

Cleavage is measured only at Glu400-Ser401 (human; Glu395-Ser396 rat).
Brevican has one known ADAMTS-4 site, so this substrate is not exposed to
the multi-site ambiguity that makes versican's verdicts conditional.

Supporting the choice, found after it was made: ADAMTS-4 knockout
essentially abolishes brevican proteolysis at 7 days post-injury
(Demircan 2014), and cleavage at this bond is required for neurons to
form new dendritic protrusions (*EMBO Reports* 2025).

## Four arms

| Arm | Condition | Purpose |
| --- | --- | --- |
| 1 | Vehicle | No cleavage product without enzyme; also detects substrate already cut during purification |
| 2 | ChABC alone, **time course** | No neoepitope from ChABC; **and** supplies the stripping calibration curve |
| 3 | ADAMTS-4 alone | The reference everything is normalised against |
| 4 | ChABC to wash to ADAMTS-4 | **The test** |

Arm 2 runs as a time course because it does two jobs. Arms excluded on
purpose: ADAMTS-4-then-ChABC carries no information -- the difference
between hypotheses is identically zero at every parameter value, proven
in `src/kinetics.py` -- and the simultaneous and chondroitinase-AC arms
refine mechanism rather than establishing the sign.

## Readout

Neoepitope-specific immunoblot against the terminus generated at the
registered bond, quantified by densitometry, normalised to arm 3.

Total-degradation and fragment-size readouts are **excluded**: they
cannot separate "ADAMTS-4 cut more" from "ChABC removed mass", which is
the confound the hypotheses differ on.

**Open reagent question, flagged before purchase.** Published neoepitope
antibodies are raised against EAMESE (mouse) and the fragment is called
G1-AVESE (rat). Cross-reactivity with the human sequence at Glu400 is
unconfirmed. If it fails, the registered substrate becomes rat brevican,
which this repository shows gives the same site-to-bond separation
(d = 18) independently.

## Precondition: the glycanation gate

**The experiment is void on any lot not confirmed to carry CS chains
before the protease acts.** Commercial recombinant brevican is validated
for hyaluronan binding, which reports on the G1 domain and says nothing
about the chains this design depends on. Confirmation is by band
sharpening after ChABC digestion, on each lot, recorded before data
collection and reported whatever it shows.

## Where to sample, and why it is not a fixed number

The three hypotheses' predicted curves **cross and swap order** as
stripping increases, so the same observation supports opposite
conclusions at different stripping levels. The crossover's position
depends on two constants nobody has measured.

Registered procedure: fit the rate ratio from arms 2 and 3, locate the
crossover, and sample where all three predictions are at least 10% apart.
**The stripping level is chosen from arm 2 and arm 3 data before arms 1
and 4 are quantified** -- data-driven, but blind to the outcome.

## Predictions and decision rules

| Observation | Supports |
| --- | --- |
| Arm 4 / arm 3 = 1 | **H0** -- chains irrelevant; order does not matter |
| Arm 4 / arm 3 > 1 | **H1** -- chains obstruct; give ChABC first |
| Arm 4 / arm 3 < 1 | **H2** -- chains assist; do not strip first |
| Arm 1 shows cleavage product | Substrate pre-cleaved; **void** |
| Arm 2 shows cleavage product | Readout not bond-specific; **void** |

**The registered prediction is H2**, amended 2026-12-13 from H1, before
any data existed, because ADAMTS-4 is reported to require CS at
aggrecan's CS-2 site (Miwa 2006) and because the geometry was never
evidence of direction. The amendment log is in `PREREGISTRATION.md`. All
three remain registered; the assay reads a sign and H1 is one of the
signs it can return.

## Replicates, effect size, analysis

- **n = 4 independent biological replicates** per arm, on separate days
  from separate substrate aliquots.
- **Effect threshold: a 1.5-fold change in arm 4 relative to arm 3.**
  Set by assay precision, not by prediction -- blot densitometry runs
  15-25% coefficient of variation, and no measured constant exists to
  predict an effect size. Smaller differences are reported but not
  claimed.
- **Test:** one-way ANOVA on log-transformed normalised signal, with
  Dunnett's correction against arm 3 as the single control. Log scale
  because fold-changes are multiplicative. α = 0.05, two-tailed.
- n = 4 cannot establish normality; the parametric test is pre-committed
  and all raw values are reported alongside.

## Pre-committed limitations

- **This measures one bond on one protein in a tube.** It does not
  measure axon growth. The step from "bond cut" to "inhibition reduced"
  is assumed, not tested, here.
- **Occupancy is unmeasured and is the ceiling on H1.** A null result is
  ambiguous between "no shielding" and "nothing was glycanated" unless
  the gate passed.
- **A dish cannot see tissue-level effects.** If ChABC helps mainly by
  loosening tissue so ADAMTS-4 travels further, this assay is blind to
  it and the geometry is largely irrelevant in either direction.
- **The separation is not closer than chance** (p ~ 0.38, two nulls). The
  proximity follows from domain architecture, not from selection. No
  claim of a positioned arrangement is made or implied.

## Out of scope

Versican and aggrecan; cleavage at any other bond; neurite outgrowth;
anything in vivo; immunogenicity; delivery.

---

*Pre-registered before data collection. Nothing above is a result.*
