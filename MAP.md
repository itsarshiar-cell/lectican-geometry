# Plain-language map

The one sentence everything is measured against:

> Glial scar sugar chains block axon regrowth. Two enzymes each cut them
> differently. Does giving both help more than either alone, and does the
> order matter?

"Load-bearing" below means: does this piece serve that sentence. Not "is it
good code" and not "is it correct" — several correct, careful modules are
not load-bearing, and that is the thing worth seeing.

---

## Code

| Module | What it asks, in normal words | Load-bearing? |
|---|---|---|
| `sequence_tools.py` | Nothing. It opens sequence files and counts residues from 1 instead of 0. | **Plumbing.** Keep. Asks no question; prevents off-by-one errors. |
| `find_sites.py` | Where on the protein do the sugar chains attach? | **Yes.** Every distance in the repo starts here. Honest about itself: pattern matching, finds 15 of 17 known sites. |
| `isoforms.py` | If a paper numbered a position in one splice variant, what is it in another? | **Plumbing.** Keep only if versican stays in scope. Returns `None` rather than a plausible wrong number, which is the right design. |
| `reach.py` | Can a sugar chain physically stretch far enough to cover the cut site? | **Half.** Answer: yes, about 4× over, and that holds across the whole published parameter range. Best-sourced thing here. But it answers the footnote, not the sentence. |
| `null_model.py` | Is the cut site *unusually* close to an attachment site, or is 18 residues just ordinary? | **Yes, negatively.** Answer: ordinary (p ≈ 0.38, 0.40). This kills the "the arrangement looks deliberate" reading. A real result. |
| `d_profile.py` | What is the distance from every attachment site to every cut bond, not just the nearest? | **No.** Built to supply the x-axis of a shape test whose y-axis has to come from a bench. Its own docstring says so. Nothing ever measured the y. |
| `coverage.py` | How much of the time is the bond actually covered, rather than merely reachable? | **No.** The right question, wrong instrument. The probe radius is unsourced and the docstring says the largest error has an unknown *sign*. |
| `cleavage_motif.py` | Does the ADAMTS-4 recognition pattern appear in neurocan or NG2? | **No. Cut it.** Its own header says the motif fails to describe brevican's real cut site — the one site this whole repo is built on. A scanner that misses the only known positive. |
| `kinetics.py` | If you give the enzymes in an order, what do the three hypotheses predict over time? | **Yes, but only two bits of it.** See below. |
| `run_all.py`, `run_kinetics.py` | Nothing. They run the above and write CSVs. | **Plumbing.** Keep. |
| `tests/` | Does any of this do what it claims? | **Keep all of it.** These caught the real errors (aggrecan false positive, motif recall, isoform numbering). |

### What survives from `kinetics.py`

Two things, and they survive because they are statements about **your
experiment**, which you control, rather than about brevican, which you don't:

1. **Arm 5 carries exactly zero information.** Proven, not fitted — the
   difference between hypotheses is identically zero at every parameter value.
   Drop the arm.
2. **A blind interval exists.** There are stripping levels where no hypothesis
   separates from another, so "sample wherever is convenient" is not safe.

What does **not** survive: the number 15–37%. It moves to 5.8–19.7%, or
16.5–47.3%, or vanishes entirely, depending on two constants nobody has
measured. The transferable instruction is *fit the rate ratio from your own
single-enzyme arms, then find your own window* — not a range to quote.

---

## Documents

`GAPS.md` is 57 KB, `METHODS.md` 38 KB, `HYPOTHESES.md` 35 KB. That is about
130 KB of prose for 11 modules, roughly 4× the code. Most of it is careful and
correct; the volume is itself the problem, because it makes the project look
larger than its findings.

| Document | Verdict |
|---|---|
| `AIMS.md` | **Keep, and reread it.** It already says the bond-cut → regrowth step is assumed and never measured. That admission is the project's most important sentence. |
| `UNVERIFIED.md` | **Keep.** Short, honest, does real work. |
| `PREREGISTRATION.md` | **Keep, revise.** The 2026-12-13 amendment weakened it — both chain-bearing substrates now predict the same direction, which is the bet Miwa already implies. |
| `METHODS.md` | **Keep the constants table.** It is the provenance for `reach.py` and the reason that module is defensible. |
| `GAPS.md` | **Harvest, then retire.** G2 and G7 contain findings. The rest is a log of questions that generated more questions. |
| `HYPOTHESES.md` | **Compress.** Three hypotheses do not need 35 KB. |
| `POSTER.md`, `PICTURE.md`, `TIMELINE.md`, `STRUCTURE.md`, `README.md` | **Housekeeping.** Fine as is. |

---

## The short version

Eleven modules. Two produced findings that transfer to a bench — the null
model's "this spacing is ordinary" and the kinetics module's "arm 5 is dead,
and blind intervals exist." One (`reach.py`) produced a well-sourced answer to
a question that turned out to be a footnote. The rest are plumbing, or are
correct work on questions that cannot be closed without in vitro data.

Two real results from eleven modules is a normal yield. It only hurts because
the poster was built as though all eleven produced something.
