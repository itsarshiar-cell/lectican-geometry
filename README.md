# lectican-geometry

Does removing chondroitin sulfate chains make a lectican core protein
easier for ADAMTS-4 to cut?

That question decides the order of a two-enzyme therapy. If the chains
physically block the cleavage site, you give chondroitinase ABC first and
ADAMTS-4 second. If they do not, order does not matter and the rationale
for combining the enzymes has to rest on something else.

This repository answers it the cheap way first: sequence analysis plus
polymer arithmetic, before anyone touches a bench.

---

## What this code actually does

Three things, all of them small:

1. **Finds candidate attachment points.** Scans a protein sequence for
   serines that could carry a CS chain, using the rule the brevican
   literature uses: a serine next to a glycine, with acidic residues
   nearby.
2. **Measures the gap.** Counts residues between the ADAMTS-4 cleavage
   bond and the nearest candidate.
3. **Compares reach against gap.** Estimates how far a CS chain can sweep
   and how far it would need to, using two standard polymer formulas.

## What this code is not

No structure prediction. No AlphaFold. No molecular dynamics. No docking.
Nothing here has three-dimensional coordinates in it. Step 1 is string
matching; step 3 is two equations evaluated for a few inputs. Describe it
as sequence analysis plus polymer-scaling estimates and you will be
describing it accurately.

---

## Running it

Needs Python 3 and nothing else.

```
python3 tests/test_known_sites.py    # check the method still reproduces a published result
python3 src/run_all.py               # run every target that has a sequence
```

## Layout

```
data/
  targets.py          one dict entry per protein -- this is the config
  sequences/          FASTA files, one record each
src/
  sequence_tools.py   read FASTA, 1-based residue lookup, verify a bond
  find_sites.py       the Ser-Gly / Gly-Ser scan
  reach.py            polymer reach estimates + sensitivity sweep
  run_all.py          runs everything, writes results/
tests/
  test_known_sites.py asserts we recover Yamada et al.'s bovine sites
results/               generated CSVs; the two brevican snapshots are
                       committed on purpose -- see results/README.md
METHODS.md             provenance: every URL, every constant, every doubt
HYPOTHESES.md          competing claims (H0-H3) and the constraints (C1-C2)
GAPS.md                what is missing, and what was already searched for
```

Adding a protein means adding a dict entry and a FASTA file. No code
changes. That is why this is one repository and not several.

---

## Reading the code, in order

Start at `src/sequence_tools.py`. The only subtle thing in the whole
repository lives there: papers number residues from 1, Python indexes
from 0, and the entire analysis is a claim about residue numbers. Every
lookup goes through `residue()` so the `-1` appears exactly once.

Then `src/find_sites.py`. The rule is four lines of logic, and two
mistakes are already baked into its history as warnings. A first version
looked only for Ser-Gly, missed Ser418 (which is Gly-Ser), and returned
175 residues instead of 18. A second version skipped the domain filter
and called Ser132 -- a serine sitting inside a disulfide-bonded globular
domain where no lectican carries a chain. Sequence pattern alone is a
screen, not an answer.

Then `src/reach.py`. Every constant is now sourced in METHODS.md section
5, but they still carry real uncertainty -- so the function that matters
is `sensitivity_sweep()`, which asks whether any defensible choice of
constants overturns the conclusion. None does. Read that before quoting
any single number the module returns.

`src/run_all.py` is plumbing. It is the least interesting file.

---

## Current result, human brevican

| | |
| --- | --- |
| Sequence | UniProt Q96GW7, re-pulled and diffed -- identical, 911 aa |
| Cleavage bond | Glu400-Ser401, verified in the sequence |
| Ser-Gly/Gly-Ser candidates (whole protein) | 11 |
| Inside the central domain (355-645, exact UniProt bounds) | 4 -- Ser418, Ser575, Ser587, Ser615 |
| Of those, with >=3 acidic nearby | 2 -- Ser418, Ser587 |
| Nearest to the cut | Ser418, **+18 residues** |
| Ser418 status | **experimentally annotated CS attachment site** (O-linked Xyl, PubMed 37453717) |
| Linker span, fully extended | 6.3 nm |
| CS chain reach (44 disaccharides, sourced constants) | 25.2 nm |
| Worst case over the whole sourced parameter range | 10.7 nm -- still 1.7x |

The chain reaches about four times further than it needs to, even
against a linker pulled completely straight -- and at least 1.7x further
at the most pessimistic corner of every published constant. **Prediction:
ChABC first should increase ADAMTS-4 cleavage of brevican.**

Three reasons d = 18 is solid. Ser418 is the nearest candidate at either
acidic threshold, so it does not depend on where that cut-off is drawn.
It is the nearest candidate under either domain bound, exact or
approximate. And rat gives the *same* d = 18 independently
(Ser413 vs Glu395-Ser396), with the attachment-site context
`EDGGGGSSTPEDP` identical in human, rat and bovine.

**The one remaining cap** is occupancy: brevican is a "part-time"
proteoglycan, so only the fraction of molecules actually bearing a chain
at Ser418 can be shielded at all, and no source found so far reports that
fraction. Report the magnitude as a range. (UniProt also annotates
Ser418 as a phosphoserine, which cannot coexist with xylosylation on the
same molecule -- a second reason occupancy is the live question.)

Everything else that was open has been closed: see METHODS.md sections
1, 4, 5, 6 and 7. The rat/human numbering "conflict" was a
precursor-versus-mature numbering artifact, and two of the six polymer
constants were wrong -- both in the conservative direction.

---

## License

Code and prose in this repository: **MIT** (see `LICENSE`).

Two things in here are *not* ours to license, and MIT does not purport to
cover them:

- `data/sequences/` holds sequence data derived from **UniProt**, which
  distributes under **CC-BY 4.0**. Attribution: UniProt Q96GW7 (human),
  P55068 (rat), Q28062 (bovine).
- METHODS.md cites published papers and one patent. Citing them is not
  redistributing them; the quoted constants are facts, not expression.

If you reuse this, the code is yours to take. The provenance trail in
METHODS.md is the part worth citing.

---

## Why versican is next, and why it is not just more of the same

Versican's splice variants differ precisely in which chain-bearing
domains they contain: V0 has both GAG-alpha and GAG-beta, V1 has only
GAG-beta, V2 has only GAG-alpha, V3 has neither. V3 carries no CS chains
at all, which makes it a negative control that biology supplies for free.

More importantly, versican may point the opposite way. ADAMTS5 has been
reported to dock onto versican-V1's N-terminal GAG chains in order to
cleave at Glu441-Ala442 -- meaning the chains are *required*, not
obstructive. If that holds for ADAMTS-4 too, then stripping chains should
make versican cleavage **worse** while making brevican cleavage better.

Two substrates, two opposite predictions, one shared mechanism question.
That is a discriminating experiment, not a bigger sample.
