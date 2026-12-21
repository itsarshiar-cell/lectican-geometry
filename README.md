# lectican-geometry

Does removing chondroitin sulfate chains make a lectican core protein
easier for ADAMTS-4 to cut?

That question decides the order of a two-enzyme therapy. If the chains
physically block the cleavage site, you give chondroitinase ABC first and
ADAMTS-4 second. If they do not, order does not matter and the rationale
for combining the enzymes rests on simple additivity instead.

This repository answers it the cheap way first: sequence analysis plus
polymer arithmetic, before anyone touches a bench.

## Where this stands, as of 2026-12-21

**The computational phase is finished, and it answered less than it set
out to.** That is the honest summary, and the rest of this file is the
detail behind it.

What the computation established: a chain can physically reach the bond,
by about 4x, robustly across every published constant. What it cannot
establish, and never could, is **whether the chains block cleavage or
assist it** -- reach is a statement about nanometres and carries no sign.
The founding expectation was that they block. That prediction was
**inverted and re-registered on 2026-12-13**, before any data existed,
and the repository now registers the opposite.

Two results transfer to a bench, and both are about the experiment
rather than about the protein: the spacing is **not** closer than chance
(so no part of this is a claim about a selected arrangement), and one
arm of the planned panel carries **provably zero** information and has
been dropped.

**So the live work is no longer computational.** It is getting a
four-arm cleavage assay run by somebody with a bench. The instrument for
that is `PREREGISTRATION-SHORT.md` -- one page, brevican only, design and
analysis fixed in advance. `MAP.md` is the audit of what in here is
load-bearing and what is not; read it before trusting the size of this
repository as a signal of how much it has shown.

---

## What this code actually does

1. **Finds candidate attachment points.** Scans a sequence for serines
   that could carry a CS chain -- a serine next to a glycine, with acidic
   residues nearby.
2. **Checks them against curated sites.** UniProt annotates some CS
   attachment sites experimentally. Those are reported alongside the
   predictions, never merged with them.
3. **Measures the gap.** Counts residues between the ADAMTS-4 cleavage
   bond and the nearest site -- predicted and curated separately.
4. **Compares reach against gap.** Two polymer formulas, plus a check
   that the comparison is still valid at that distance.

## What this code is not

No structure prediction. No AlphaFold. No molecular dynamics. No docking.
Nothing here has three-dimensional coordinates in it. Step 1 is string
matching; step 4 is two equations evaluated for a few inputs. Describe it
as sequence analysis plus polymer-scaling estimates and you will be
describing it accurately.

Using enzyme dimensions was considered, for the one model that would
make H2 computationally testable, and **deferred** -- see GAPS.md G9. If
that ever changes, this section is the first thing that must change
with it.

**One cleavage bond per substrate.** Every separation this repository
reports is measured to the canonical, neoepitope-generating ADAMTS-4
bond -- brevican Glu400-Ser401, versican Glu441-Ala442 and its isoform
equivalents. ADAMTS-4 is known to cleave versican elsewhere as well, so
**the versican verdicts are conditional on that bond** and say nothing
about cleavage at the other reported sites. Brevican has a single known
ADAMTS-4 site, so its result is not exposed to this. The decision was
taken deliberately rather than by default -- see GAPS.md G12 for why the
additional sites are not modelled and what would change that.

---

## Running it

Needs Python 3 and nothing else. CI covers 3.11 through 3.14; the
code uses no version-specific syntax, but 3.9 and 3.10 are no longer
tested because the GitHub runner image stopped shipping them.

```
python3 tests/test_known_sites.py          # reproduces Yamada et al., including the over-call
python3 tests/test_verified_facts.py       # sequence integrity, d=18, sourced-range sweep, ChABC stub
python3 tests/test_isoform_numbering.py    # versican V1 441 <-> V0 1428, off-by-one guard
python3 tests/test_rule_generalisation.py  # out-of-sample recall, rat and versican
python3 tests/test_null_model.py           # pinned Monte Carlo p-values, seed 12345
python3 src/run_all.py                     # every target that has a sequence
```

## Layout

```
data/
  targets.py          one dict entry per protein -- this is the config
  isoform_specs.py    splice-isoform definitions, derived from VAR_SEQ
  sequences/          FASTA files, one record each
src/
  sequence_tools.py   read FASTA, 1-based residue lookup, verify a bond
  find_sites.py       the attachment-site scan
  isoforms.py         convert residue positions between isoform numberings
  reach.py            polymer reach estimates + sensitivity sweep,
                      and the residual ChABC/ChAC stub reach
  d_profile.py        every site vs every bond, not just the nearest
  null_model.py       is the observed separation closer than chance?
  coverage.py         occupancy: not "can a chain reach" but "how often"
                      -- crude by its own docstring, see UNVERIFIED.md
  kinetics.py         the time axis reach.py lacks; H0/H1/H2 as one
                      formula with a dial. No measured constant in it
  cleavage_motif.py   does ADAMTS-4's recognition pattern appear in
                      other CSPGs? Answer: 0/5 recall on the bonds this
                      repository has mapped. A dead end, kept as one
  run_all.py          runs everything, writes results/
  run_kinetics.py     same, for the kinetics model
tests/                eight suites, all offline and deterministic
results/              generated CSVs; the committed snapshots are
                      deliberate -- see results/README.md
figures/              three figures and the scripts that regenerate
                      them; every one labelled with what it is not
METHODS.md            provenance: every URL, every constant, every doubt
HYPOTHESES.md         competing claims (H0-H3), constraints (C1-C2), the
                      therapy claim (HT) and six routes to it, and the
                      experiment that would discriminate them
PREREGISTRATION.md    the full three-arm panel (brevican, versican V1,
                      versican V3). Items 4 and 5 are now closed; what
                      still blocks signing needs a lab or a person
PREREGISTRATION-SHORT.md
                      **the sendable version** -- brevican only, four
                      arms, one page, replicates and analysis fixed
MAP.md                which modules are load-bearing and which are not.
                      Read this before trusting the size of the tree
TIMELINE.md           what blocks what, each item marked [code],
                      [read], [lab] or [people]
PICTURE.md            the plain-language tour, no jargon; section 7 is
                      the therapy claim and the six ways it could hold
STRUCTURE.md          ADAMTS-4 and ChABC architecture, only the parts
                      the geometry and the stub argument depend on
AIMS.md               what is being worked on now
GAPS.md               what is missing, and what was already searched for
UNVERIFIED.md         what is provisional and must not be cited as a
                      finding until it is verified or removed
```

Adding a protein means adding a dict entry and a FASTA file. No code
changes. That is why this is one repository and not several.

---

## Reading the code, in order

Start at `src/sequence_tools.py`. The only subtle thing in the whole
repository lives there: papers number residues from 1, Python indexes
from 0, and the entire analysis is a claim about residue numbers. Every
lookup goes through `residue()` so the `-1` appears exactly once.

Then `src/find_sites.py`. Three mistakes are baked into its history as
warnings. A first version looked only for Ser-Gly, missed Ser418 (which
is Gly-Ser), and returned 175 residues instead of 18. A second skipped
the domain filter and called Ser132, a serine inside a disulfide-bonded
globular domain where no lectican carries a chain. A third is live: the
`SMALL_RESIDUES` rule has better recall than the default and is *not*
the default, because it makes the output worse -- read the comment above
the constants for why.

Then `src/isoforms.py`. Versican's isoforms are one protein numbered
four ways, and the conversion refuses to invent a number for a residue
that was spliced out. METHODS.md 6 is what happens when that bookkeeping
is done by hand instead.

Then `src/reach.py`. Every constant is sourced in METHODS.md 5, but they
carry real uncertainty, so the functions that matter are
`sensitivity_sweep()` -- does any defensible choice of constants
overturn the conclusion? -- and `extended_bound_is_informative()`, which
says whether the conservative comparison is still valid at a given
separation. Read both before quoting any single number.

`src/run_all.py` is plumbing. It is the least interesting file.

---

## Results

### Brevican, human -- the anchor case

| | |
| --- | --- |
| Sequence | UniProt Q96GW7, re-pulled and diffed -- identical, 911 aa |
| Cleavage bond | Glu400-Ser401, verified in the sequence |
| Candidates in the central domain (355-645) | 4 -- Ser418, Ser575, Ser587, Ser615 |
| Nearest to the cut | Ser418, **+18 residues** |
| Ser418 status | **curated CS attachment site** (O-linked Xyl; see GAPS.md G5 for how far that has been verified) |
| Linker, fully extended | 6.3 nm |
| Chain reach (44 disaccharides) | 25.2 nm |
| Worst corner of every sourced constant | 10.7 nm -- still 1.7x |
| **Verdict** | **covers the site, 4.0x** |
| **Verdict basis** | **conservative** |

"Conservative" is load-bearing. The comparison is against a linker
pulled completely straight, which is the hardest case for the
hypothesis, so the result holds for *every* backbone arrangement. It
depends on almost nothing.

Three reasons d = 18 is solid. Ser418 is the nearest candidate at either
acidic threshold and under every domain bound tested. Rat gives the
*same* d = 18 independently (Ser413 vs Glu395-Ser396). And the
attachment-site context `EDGGGGSSTPEDP` is identical in human, rat and
bovine.

But d = 18 is **not closer than chance**, and that is a separate
question from whether it is correct. Two Monte Carlo nulls -- randomising
the bond within its flexible region, and redrawing which serines carry
chains -- both put brevican at p ~ 0.38. A randomly placed bond lands
that close to an attachment site about 38% of the time. The proximity is
**structural**, following from site density in the GAG domain, not
positioned. See GAPS.md G13; the reach calculation is untouched, because
reach is a claim about nanometres and stands either way.

**Prediction, amended 2026-12-13: ChABC first should *decrease*
ADAMTS-4 cleavage of brevican.** This repository was built around the
opposite prediction. Miwa 2006 shows ADAMTS-4 requires CS at aggrecan's
CS-2 site, which closes the enzyme gap that made H2 look like a
different protease's result; the geometry below is unchanged but was
never evidence of *sign*. See PREREGISTRATION.md's amendment log and
HYPOTHESES.md, "Weighing H1 against H2". The amendment was made before
any data were collected.

### Every substrate, and why they are not equal evidence

| Substrate | d predicted | d curated | Regime | Covers? | Basis |
| --- | --- | --- | --- | --- | --- |
| **Brevican** | 18 | **18** | extended | yes, 4.0x | **conservative** |
| Versican V1 | 66 | 120 | mixed | yes | mixed |
| Versican V0 | 66 | 120 | mixed | yes | mixed |
| Versican V2 | 161 | -- | coil | yes, 2.1-4.6x | model-dependent |
| Versican V3 | -- | -- | -- | n/a | negative control, 0 curated sites |
| **Aggrecan** | -- | -- | -- | **NO VERDICT** | see GAPS.md G7 |

**Read the Basis column before quoting any row.** A conservative verdict
and a model-dependent one are not the same kind of claim:

- **Brevican's "yes" is close to arithmetic.** The chain clears a
  straight linker, so no conformational modelling is involved.
- **Versican's "yes" depends on a model.** Its separations are past the
  point where a straight linker is an informative bound -- a 66-residue
  linker is never straight -- so the verdict rests on the worm-like
  chain estimate and a 0.4 nm peptide persistence length.
- **Aggrecan gets no verdict at all.** Its cleavage bond and its CS
  sites sit in different flexible regions, separated by the folded G2
  domain. A worm-like chain cannot model a path through a folded domain,
  and the naive calculation fails *falsely positive*. The runner refuses
  rather than reporting a number.

Versican's `d` should be quoted as a **range of roughly 18-120**, not a
point. The predicted nearest site is not curated, and curated lists are
themselves incomplete (GAPS.md G8), so the true value is bounded from
both sides and known to be neither.

### The evidential base, stated plainly

`src/d_profile.py` evaluates every site against its bond rather than
only the nearest. Across **193 site/bond pairs**:

| Regime | Pairs |
| --- | --- |
| no verdict (folded domain between -- all aggrecan) | 123 |
| coil (model-dependent) | 67 |
| **extended (conservative)** | **3** |

All 70 pairs that got a verdict say the chain covers the site. But two of
the three conservative rows are *uncurated* versican predictions scraping
over the line at ratio 1.09. **Exactly one row is both conservative and
experimentally annotated: brevican Ser418, d = 18, 4.0x.**

That is the whole conservative base of this project -- one site. See
GAPS.md G11, and G5 for the further caveat that even Ser418's residue
assignment was chosen by a motif preference rather than localised
experimentally.

### Is the geometry closer than chance? No, on any substrate

`src/null_model.py` supplies the baseline `d` never had. Both nulls
resample inside the cleavage bond's own flexible region, so domain
architecture is held fixed.

| Substrate | Sites | Observed `d` | Null median | p (bond) | p (sites) |
| --- | --- | --- | --- | --- | --- |
| Brevican | 4 | 18 | 27 | 0.380 | 0.402 |
| Versican V1 | 23 | 66 | 26 | 0.842 | 0.786 |
| Versican V0 | 33 | 66 | 28 | 0.787 | 0.768 |
| Versican V2 | 10 | 161 | 36 | 0.941 | 0.916 |

Nothing reaches p <= 0.05. Versican runs the other way entirely -- its
nearest site is *farther* from the bond than random placement gives,
because its GAG domain is densely packed with sites.

**This removes exactly one claim and leaves the rest standing.** Gone is
any reading of the spacing as positioned or selected. Untouched is the
reach result, which is a statement about physical distance in
nanometres. And the consequence runs the useful way: if proximity
follows from domain architecture rather than selection, chain proximity
to a cleavage bond is the *expected* condition for lecticans rather than
a quirk of brevican, so the mechanism's scope widens.

Whole-sequence shuffling was rejected as a null, because permuting
residues destroys the domain architecture and returns a tiny p-value
establishing only that the protein has domains. The test suite asserts
both nulls stay inside the flexible region, so that confound cannot be
reintroduced quietly. Both readings were written down before the first
run. See GAPS.md G13.

### What versican was for

Versican's splice variants differ precisely in which chain-bearing
domains they contain: V0 has both GAG-alpha and GAG-beta, V1 only
GAG-beta, V2 only GAG-alpha, V3 neither. V3 carries no CS chains, which
makes it a negative control biology supplies for free -- and it
confirmed itself, deriving **zero** curated attachment sites.

More importantly, versican may point the opposite way. ADAMTS5 is
reported to dock onto versican-V1's N-terminal GAG chains in order to
cleave at Glu441-Ala442, meaning the chains are *required* rather than
obstructive. If that holds for ADAMTS-4, stripping chains should make
versican cleavage **worse** while making brevican cleavage better.

Two substrates, two opposite predictions, one shared mechanism question.
That is a discriminating experiment, not a bigger sample -- and the
geometry here cannot settle it. See HYPOTHESES.md H1 and H2.

---

## What is still open

The geometry says a chain is close enough to matter on every substrate
where the question is well posed. It does **not** say the chains block
rather than help, and it cannot.

The honest ledger lives in GAPS.md. The three that bound every
conclusion here:

- **Occupancy (G4).** What fraction of molecules actually carry a chain
  at the relevant serine? Unmeasured, uncomputable, and it is the
  ceiling on any effect. A null experiment would be ambiguous between
  "no shielding" and "nothing was glycanated".
- **Block or help (H2) -- and the sign now leans "help".** Geometry
  gives proximity, not its sign. The one model that would make this
  computable needs an ADAMTS-4 inter-domain distance that does not exist
  in the literature (G9). Meanwhile the evidence that does exist points
  away from this repository's founding expectation: **H1 was demoted
  2026-12-13** and the standing order is H2 > H0 > H1. The single direct
  ADAMTS-4 measurement, Miwa 2006, has chains *assisting* cleavage, and
  the d = 18 proximity is not closer than chance (G13). All three
  hypotheses remain registered -- the experiment reads a shape, and H1 is
  one of the shapes it can return. See HYPOTHESES.md H1, "Why it was
  demoted".
- **Substrate coverage (C1) -- WITHDRAWN 2026-12-13, it was false.**
  This said NG2/CSPG4 dominates the scar and ADAMTS-4 cannot cleave it,
  capping the achievable effect. **ADAMTS-4 cleaves NG2** -- *Adamts4*
  knockout impedes NG2 proteolysis in OPCs (Jiang 2023, METHODS.md 12)
  -- and it degrades phosphacan and neurocan too (Tauchi 2012,
  METHODS.md 11). Every CSPG in the scar table is a substrate. The
  reasoning behind C1 was architectural, never experimental, and it was
  wrong three times over. The therapy's reach is far wider than this
  repository has been claiming.

### Two findings from 2026-12-21, neither of them a measurement

- **Are the two enzymes redundant? Probably not, and the molecule's own
  layout is the reason.** The receptors that read CSPGs -- PTPsigma,
  NgR1, NgR3 -- bind the **chains**, not the core, so ChABC destroys
  what they read. Brevican is held on the cell surface by **the
  C-terminal end of its core protein** (Yamada 1997), and **every
  candidate chain site in this repository -- Ser418, Ser575, Ser587,
  Ser615 -- sits on the far side of the cut from G1**, as does that
  anchor. So ADAMTS-4's cleavage sheds the chain-free G1 end and leaves
  the chains still pinned to the cell. The two enzymes are doing
  different jobs, and core cleavage does not do ChABC's for it.
  **This is an inference across two papers plus this repository's own
  site positions -- a falsifiable prediction, not a result.** The
  experiment that would settle it, assaying receptor binding on the
  released fragment, has never been done for any lectican. See
  PICTURE.md 7.
- **The bond-cut-to-function step has one piece of evidence now.**
  Cleavage at Glu395-Ser396 -- this project's bond, rat numbering -- is
  **required** for neurons to form new dendritic protrusions; blocking
  it leaves early plasticity intact and stops the protrusions appearing
  (*EMBO Reports* 2025). Every page here had been assuming that cutting
  this bond does something, and that assumption is still mostly an
  assumption -- but it is no longer only that. Caveats: the proteases
  were identified with inhibitors rather than genetics, and the authors'
  suggestion that the offcut is itself an active signal is explicitly
  speculative.

### What would stop the experiment before it starts

- **The neoepitope antibody may not read human brevican.** Published
  antibodies are raised against EAMESE (mouse); the fragment is called
  G1-AVESE (rat). Cross-reactivity at human Glu400 is **unconfirmed**,
  and it is the readout the whole design depends on. If it fails, the
  substrate becomes rat brevican, which gives the same d = 18
  independently.
- **The commercial lot may carry no chains.** R&D 4009-BC is validated
  for hyaluronan binding, which reports on G1 and says nothing about CS
  substitution. The glycanation gate exists for this, and confirming it
  with the vendor costs nothing and protects the largest line item in
  the budget.

---

## License

Code and prose in this repository: **MIT** (see `LICENSE`).

Two things in here are *not* ours to license, and MIT does not purport to
cover them:

- `data/sequences/` holds sequence data derived from **UniProt**, which
  distributes under **CC-BY 4.0**. Attribution: UniProt Q96GW7, P55068,
  Q28062, P13611, P16112.
- METHODS.md cites published papers and one patent. Citing them is not
  redistributing them; the quoted constants are facts, not expression.

If you reuse this, the code is yours to take. The provenance trail in
METHODS.md is the part worth citing.
