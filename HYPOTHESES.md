# Hypotheses, and the experiments that would discriminate them

`METHODS.md` records what has been done and how trustworthy it is. This
file records what is *claimed*, what would distinguish each claim from
its alternatives, and -- where the answer is "nothing in this repo can" --
says so plainly.

Nothing here has been tested at a bench. These are designs, not results.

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

## H1 -- Steric shielding (this repo's hypothesis)

**Claim.** A CS chain anchored at Ser418 physically occupies the space
around the Glu400-Ser401 bond, obstructing ADAMTS-4. Removing the chains
first exposes the site.

**Basis.** d = 18 residues; an extended 18-residue linker spans at most
6.3 nm; a CS chain sweeps ~25 nm. See README and METHODS.md 5.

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

**Basis.** ADAMTS5 is reported to dock onto two N-terminal GAG chains of
versican-V1 in order to cleave at Glu441-Ala442
(https://pmc.ncbi.nlm.nih.gov/articles/PMC4183820/). Shown for ADAMTS5,
not ADAMTS-4 -- see METHODS.md 10.

**What it predicts.** ChABC first makes cleavage **worse**. Exactly
opposite to H1, with the same geometry as input.

**Why this is the important hypothesis.** H1 and H2 are not
distinguished by any calculation in this repository. Geometry establishes
that the chain is close enough to interact; it cannot say whether
"close" means blocking or holding on. Only an experiment separates them.

---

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
- **ChABC truncates, it does not shave clean.** It digests CS to
  disaccharides but leaves the linkage-region stub attached to Ser418.
  That stub is short (~1-2 nm) and should not shield across 6.3 nm, so
  H1 survives -- but the experiment tests "chain truncated", not "chain
  absent", and the write-up must say so.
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

## Validating the attachment-site rule without circularity

`find_sites.py` scores Ser-Gly/Gly-Ser dipeptides with an acidic-flank
requirement. The acidic requirement came from Yamada et al., and
`tests/test_known_sites.py` validates against **Yamada's sites** -- so
the threshold was tuned on the data it is tested against. METHODS.md 4
says so, but the repo should not lean on that test as independent.

**A genuinely held-out test exists and has not been run.** Seidenbecher
et al. scored rat brevican on the **motif alone** -- "Ser-Gly or Gly-Ser
dipeptides" -- with no acidic criterion. Their four sites are therefore
independent of the fitted parameter. Running the rule on rat P55068 with
the brevican-fitted threshold and asking whether it recovers precursor
positions 413, 546, 550 and 561 is a real out-of-sample test, costs
almost nothing, and is the next thing that should happen to this module.

Curated CS attachment sites in the other lecticans (aggrecan, versican,
neurocan) are a second independent set, annotated from different
literature.
