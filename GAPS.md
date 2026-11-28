# Open gaps

Questions that block work, with what has already been checked so nobody
repeats it. One entry per gap.

`METHODS.md` records provenance of what *is* known. `HYPOTHESES.md`
records competing mechanistic claims and the experiments that would
settle them. **This file records what is missing.**

Each entry states the blocker, what was searched, and what would close
it. A gap with a confirmed negative search result is more useful than an
unexamined one -- it becomes a finding rather than an absence.

---

## G1 -- No mapped ADAMTS-4 cleavage site on neurocan

**Status: certified gap. Three independent searches, 2026-11-28.**

Neurocan (human **O14594**, gene CSPG3) is a lectican and a major
astrocyte-derived component of the glial scar, with onset 3-4 days post
injury and a peak at 8-14 days. For a scar-directed therapy it is
arguably a higher-priority substrate than brevican. It cannot be
analysed here.

**The blocker.** Every number this project produces derives from `d`,
the residue separation between a cleavage bond and the nearest CS
attachment site. Without a mapped cleavage site there is no `d`, and no
analysis is possible -- not a weaker analysis, none.

**What the searches found.**

- Multiple reviews state neurocan **is** cleaved by ADAMTS-4 (and
  ADAMTS-5, ADAMTS-12). The proteolysis is not in doubt.
- **No review or primary source gives a residue-level position** for an
  ADAMTS-4 cut on neurocan.
- The well-characterised neurocan cleavage is **MMP-2's, at
  Met638-Leu639**, generating the neurocan-130 and neurocan-C fragments.
  Different enzyme; cannot substitute.
- One source refers to "a neurocan site cleaved by recombinant ADAMTS-1
  and ADAMTS-4" without giving its position.

**Not yet exhausted.** The review most likely to contain it is
"Hyalectanase Activities by the ADAMTS Metalloproteases"
(https://pmc.ncbi.nlm.nih.gov/articles/PMC8000579/), which has a
dedicated neurocan section whose figures were not retrieved. Primary
literature from the Fosang or Tully groups is the next place to look.

**What closes it.** One residue pair. Then neurocan becomes a
`targets.py` entry and runs with no code changes.

**Do not** add neurocan to `targets.py` with an inferred or
homology-guessed site. METHODS.md 6 documents what a plausible-looking
wrong residue number costs this project.

---

## G2 -- The motif rule misses a real attachment site

**Status: discovered 2026-11-28 by the versican scan. This one is a
correction, not an absence.**

The site rule's motif component -- serine adjacent to glycine, either
order -- was treated as settled, inherited from Seidenbecher et al. and
not in question. The versican scan shows it is **not sufficient as a
necessary condition**.

UniProt curates **seven** CS attachment sites on versican P13611. One of
them, **Ser2247**, has no adjacent glycine at all:

    2247 context:  RPTIQE S DTELLF
                       ^^^ ^ ^^^
                   Glu2246  Asp2248

The motif scan therefore cannot find it, at any acidic threshold. A real,
curated, CS-bearing serine sits outside the rule's reach entirely.

**Consequence.** `find_sites.py` has a **false-negative mode that no
threshold adjustment can fix**, because the miss happens before the
acidic filter is reached. Any statement of the form "the nearest
attachment site is N residues away" is really "the nearest site *that
matches this motif*", and the true nearest site may be closer and
unmatched. That direction of error is **not** conservative for the
shielding hypothesis in general, and must be stated whenever `d` is
quoted.

**How strong is the annotation?** All seven versican CS sites carry
`ECO:0000269` (experimental). Evidence per site, read from the flat
file:

| Site | Papers |
| --- | --- |
| 659 | 32337544 |
| 1548 | 25326458, 32337544, 36213313 |
| 1631 | 32337544, 36213313 |
| 1935 | 36213313 |
| 1959 | 32337544, 36213313 |
| **2247** | **32337544 only** |
| 2254 | 36213313 |

So this gap rests on **one experimental paper**, PubMed 32337544, which
has not been read -- same class of caveat as G5. Two readings are open:
the motif really is not necessary, or that single annotation is wrong.
Both are worth knowing, and only reading the paper distinguishes them.
Note the motif rule is independently known to be **insufficient** (31
candidates called for 7 curated sites on V0), which does not depend on
Ser2247 at all.

**What closes it.** Read PubMed 32337544 to confirm Ser2247. Then either
a motif-independent scoring approach (see G3), or an explicit statement
of the recall limit measured against curated sites, every time `d` is
reported. The last is cheap and is now done -- `run_all.py` prints
recovered and missed curated sites per target.

---

## G3 -- Over-calling, and no way yet to filter it

The rule's precision is poor and gets worse on larger proteins.

| Protein | Called (acidic >=2) | Known sites recovered | Note |
| --- | --- | --- | --- |
| Brevican, human | 4 | 3/3 Yamada | threshold fitted on this set |
| Brevican, rat | 7 | 4/4 Seidenbecher | independent; 57% precision |
| **Versican V0** | **31** | **5/7 UniProt curated** | independent; misses 1631 (acidic=1) and 2247 (no motif) |

**The dangerous direction.** `d` is set by the *nearest* candidate, so a
false positive nearer the cut than the true nearest site makes `d`
smaller, which makes shielding look **more** likely. Over-calling biases
this project toward confirming its own hypothesis.

**It already happened.** On versican V0, cleavage at 1428:

| | Position | d |
| --- | --- | --- |
| Nearest **predicted** candidate | 1494 | **66** |
| Nearest **UniProt-curated** site | 1548 | **120** |

Ser1494 is **not** among UniProt's curated sites. Trusting the
prediction nearly halves `d`. Both values still clear the chain's reach
once the linker is modelled properly, so no conclusion flips here -- but
the bias is real and was caught only because versican has curated sites
to check against. Brevican's d = 18 rests on Ser418, which *is* curated,
so brevican is not affected.

**Candidate filters, cheapest first.**

1. **Curated annotation as a filter.** Report `d` twice: to the nearest
   predicted site and to the nearest curated site. Costs nothing and
   bounds the answer. **Do this now.**
2. **Cross-species conservation.** A real site should be conserved;
   brevican's Ser418 context is byte-identical across human, rat and
   bovine. A false positive probably is not. The sequences and the
   machinery are already here.
3. **Disorder requirement.** Already partly in place via the domain
   filter. UniProt's per-residue `REGION Disordered` annotations are
   finer-grained than the domain bounds currently used.
4. **Rank instead of threshold.** Score candidates (acidic count,
   conservation, disorder, local charge) and report ranked rather than
   binary. Removes the threshold-fitting problem of METHODS.md 4
   entirely.
5. **Glycoproteomics datasets** as experimental site lists, which would
   also help G2 and the occupancy question.

**What the V3 negative control showed.** Versican V3 carries neither GAG
domain, so any candidate in it is definitionally false. The motif scan
finds 4, and 2 survive acidic >= 2 (V3 379 and 502). Both map to V0 3120
and 3243 -- **outside** the 348-3089 GAG span, so the *domain filter*
rejects them. That is a clean demonstration that the domain filter, not
the acidic filter, is what prevents this class of false positive, and it
confirms the domain filter is part of the method rather than
housekeeping.

---

## G4 -- Occupancy, for every substrate

Fully stated in HYPOTHESES.md. Recorded here because it is the single
most valuable unknown and cannot be computed.

Brevican is a "part-time" proteoglycan carrying 1-3 chains when
glycanated across 4 candidate sites. Versican V1 reportedly carries far
more. **Neither per-site occupancy is published.** It is the ceiling on
any shielding effect, and a null experimental result is ambiguous
between "no shielding" and "nothing was glycanated" without it.

**What closes it.** ChABC-release plus quantitative MS of the
site-containing peptide, in the same material as the cleavage assay.

---

## G5 -- PubMed 37453717 has not been read

The Ser418 CS annotation cites two experimental papers, PubMed 25326458
and 37453717. **Neither has been retrieved.** What is verified is that
UniProt's curators assert experimental evidence; what the experiments
were, how many peptides supported the site, and whether the assignment
was site-specific or chain-level are all unknown.

Brevican's entire attachment-site claim rests on these two papers. Read
them before any submission. ~30 minutes.

---

## G6 -- Which `d` is right for versican, and the model's distance regime

The versican scan produced separations far larger than brevican's:

| Target | d | Extended linker | Extended bound usable? |
| --- | --- | --- | --- |
| Brevican | 18 | 6.3 nm | yes, at every chain size |
| Versican V1 / V0 | 66 | 23.1 nm | **no at n=20**, marginal at n=44 |
| Versican V2 | 161 | 56.3 nm | **no at any chain size** |

At brevican's d = 18 the fully extended linker is a valid worst case and
carries the argument. **At versican's distances it is not** -- it exceeds
the chain's reach, so `covers_site` reports False for reasons of
arithmetic rather than biology. A 66-residue linker is never straight.

The coil estimate is the physically relevant figure there, and it still
clears comfortably:

| d | Coil (lp 0.4 nm) | vs chain n=20 | vs chain n=44 |
| --- | --- | --- | --- |
| 66 | 4.26 nm | 3.4x | 5.9x |
| 120 | 5.77 nm | 2.5x | 4.4x |
| 161 | 6.69 nm | 2.1x | 3.8x |

**This is why METHODS.md 5a was fixed before the versican scan rather
than after.** Had the Kohn-based formula still been in place, the one
number versican actually depends on would have been the broken one.

**FIXED 2026-11-28.** `shielding_verdict()` now reports a `regime`
("extended" or "coil"), picks the appropriate comparison for
`covers_site`, and carries `verdict_strength` plus both raw comparisons
(`covers_site_vs_extended`, `covers_site_vs_coil`) so nothing is hidden
by the choice. `run_all.py` prints the regime per row and states what
the verdict rests on.

**The part that remains open is interpretive, not computational.** A
coil-regime verdict is weaker IN KIND than an extended-regime one:

| Target | d | Regime | What the verdict depends on |
| --- | --- | --- | --- |
| Brevican | 18 | extended | almost nothing -- clears a straight linker, so clears every conformation |
| Versican V1 / V0 | 66 | **mixed** | conservative at n=44/60, model-dependent at n=20 |
| Versican V2 | 161 | **coil** | the WLC model and the 0.4 nm peptide persistence length |

So brevican and versican results must not be quoted as carrying equal
evidential weight. Versican's "yes" is a statement about a model;
brevican's is close to a statement about arithmetic. Any write-up
comparing the two substrates has to say so -- that asymmetry is
currently recorded only here and in the runner's output, not in the
README's result table.
