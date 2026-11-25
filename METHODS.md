# Methods and provenance

Everything below is written so a reader can check it, and so nothing is
described as more than it is.

## 1. The sequence

Human brevican, UniProt **Q96GW7**, 911-residue precursor (signal peptide
1-22).

The UniProt entry page would not render through the tooling available
(JavaScript app, returned a fallback message). The sequence was taken
instead from the HMDB protein record **HMDBP02632**
(https://hmdb.ca/proteins/HMDBP02632), which prints it as plain text, and
pasted into `data/sequences/`. Length checked as 911, matching UniProt's
stated value.

**Weak link.** This is a secondary database, transcribed by eye. Before
any of this is submitted, re-pull from

    https://rest.uniprot.org/uniprotkb/Q96GW7.fasta

and diff against the file in this repo. Takes a minute and closes the
only transcription risk in the project.

## 2. The cleavage site

Positions 400 and 401 read Glu and Ser, context `...QEATES|ESRGAIYSIPIM...`.
Direct lookup, verified in code by `check_cleavage_site()` -- the runner
refuses to proceed if the sequence does not hold the expected pair.

Literature: ADAMTS4 cleaves brevican at Glu395-Ser396 (rat), stated to
correspond to Glu400-Ser401 in human.
- https://www.jbc.org/article/S0021-9258(19)66117-X/fulltext
- https://onlinelibrary.wiley.com/doi/full/10.1002/pgr2.70011

## 3. The attachment-site rule

Serine with glycine immediately before or after; acidic residues counted
within +/- 6.

Both motifs count. Seidenbecher et al. scored "Ser-Gly or Gly-Ser
dipeptides" and found 13 in rat brevican:
https://www.jbc.org/article/S0021-9258(18)88130-3/fulltext

Acidic flanking as an additional requirement, and the bovine sites
Ser-418 / Ser-576 / Ser-588: Yamada et al. 1994, described in
https://patents.google.com/patent/WO1995026201A1/en

## 4. Validation -- and a correction

11 candidates in human (vs 13 reported in rat -- same order, as expected
for orthologues of different length).

An earlier write-up of this analysis claimed the three strongest hits
were Ser418, Ser575, Ser587, cleanly matching Yamada et al. **That was
wrong.** What the scan actually returns:

| Filter | Result | vs Yamada (418/575/587) |
| --- | --- | --- |
| whole protein, acidic >=3 | 132, 418, 587 | misses 575, adds 132 |
| central domain, acidic >=2 | 418, 575, 587, 615 | all three, plus 615 |
| central domain, acidic >=3 | 418, 587 | misses 575 |

Two things follow. First, the domain filter is part of the method, not
housekeeping: Ser132 sits inside the G1 Ig-like domain, inside the
disulfide-bonded globular region, where lecticans carry no chains
(essentially all GAG attachment sites are in the central domain --
https://www1.udel.edu/chem/polenova/Cartilage_hydrogels/Lecticans_brain_extracelMatrix_CMLS2000.pdf).
Second, no single acidic threshold reproduces the published set exactly.
The rule is a screen that recovers all three real sites at the looser
cut-off while over-calling by one. Say that, not "3 for 3".

The central domain is set to residues 353-645, taken from where the Link
domain disulfides end (277-352) and where the EGF-like domain begins
(~649). **Approximate** -- replace with exact UniProt domain boundaries.

None of this moves the headline number: Ser418 is the nearest candidate
to Glu400 at every threshold tested, so d = 18 is insensitive to the
cut-off. `tests/test_known_sites.py` now asserts the real behaviour,
including the over-call, so the claim cannot quietly drift back.

## 5. Polymer constants -- NOT YET SOURCED

| Constant | Value | Status |
| --- | --- | --- |
| IDP scaling prefactor | 0.19 nm | unsourced |
| IDP scaling exponent | 0.57 | unsourced |
| CS persistence length | 4.0 nm | unsourced |
| CS contour per disaccharide | 1.0 nm | unsourced |
| Extended peptide per residue | 0.35 nm | unsourced |
| Brevican chain size | ~44 disaccharides (~22 kDa) | from a secondary review |

These came from background knowledge, not from papers that were opened
and read. Until each has a citation, `reach.py` produces an
order-of-magnitude argument and must be labelled as one.

## 6. Numbering conflict -- OPEN

Seidenbecher et al. report rat brevican GAG sites at Ser-391, Ser-524,
Ser-528, Ser-539, and state bovine has three sites homologous to rat
Ser-391, Ser-528, Ser-539.

| | Nearest GAG site | Cleavage | Offset |
| --- | --- | --- | --- |
| Rat (Seidenbecher) | Ser391 | Glu395-Ser396 | 4 residues upstream |
| Human (this repo) | Ser418 | Glu400-Ser401 | 18 residues downstream |

The orientation flips. Bovine Ser418 is called homologous to rat Ser391
(offset 27), but human Glu400 is called equivalent to rat Glu395 (offset
5). Both cannot hold across under 30 residues without an indel between
them -- possible in this non-homologous central domain, but it has to be
shown.

**Fix:** align rat (Q63351), bovine and human (Q96GW7) brevican over
residues ~350-450 and read the correspondence off the alignment instead
of trusting three papers' numbering. Not yet done.

The prediction survives either reading: d is 4 or 18, both far inside a
chain's reach. Report a range until the alignment settles it.

## 7. Is Ser418 really a CS site? -- OPEN

GlyGen and UniProt annotate O-glycosylation at Ser418
(https://research.bioinformatics.udel.edu/iptmnet/entry/Q96GW7). This is
**not** evidence of GAG attachment: the large O-glycoproteomics surveys
that feed such annotations map GalNAc-type O-glycosylation, initiated by
a different sugar than the xylose that starts a CS chain
(https://pmc.ncbi.nlm.nih.gov/articles/PMC3655468/).

Support for Ser418 as a CS site therefore remains sequence prediction
plus homology to rat Ser-391. No site-directed mutagenesis study of
brevican's attachment sites was found, unlike biglycan or neuroglycan C
where the sites were pinned down that way.

## 8. Occupancy caps the effect size

Brevican is a "part-time" proteoglycan: much of it in brain carries no
GAG chains at all, and the glycanated form carries only 1-3.
https://www.researchgate.net/publication/15053768_Molecular_cloning_of_Brevican_a_novel_brain_proteoglycan_of_the_aggrecanversican_family

Shielding can only act on molecules actually bearing a chain at Ser418.
The ceiling on any ChABC-first effect is that occupancy fraction, which
no source opened so far reports. Give the magnitude as a range.

## 9. Versican cleavage sites, for when those targets are enabled

- Glu441-Ala442, GAG-beta domain, V1 enumeration; equals Glu1428-Ala1429
  in V0. Generates the DPEAAE neoepitope. Cleaved by ADAMTS-1 and
  ADAMTS-4: https://www.jbc.org/article/S0021-9258(19)34463-1/fulltext
- GAG-alpha domain site at residue 405, V2/V0 enumeration. **Sources
  disagree on the P1' residue**: "Glu405-Gln406" in one review,
  "E405-A406" in another (https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8233476/).
  `cleavage_expect` is left None for V2 so the code cannot pretend to
  verify a bond we have not pinned down.
- Isoform composition -- V0: GAG-alpha + GAG-beta; V1: GAG-beta; V2:
  GAG-alpha; V3: neither:
  https://journals.sagepub.com/doi/10.1369/00221554251331271

## 10. The finding that may invert the hypothesis for versican

"Docking of ADAMTS5 with two N-terminal GAG chains of versican-V1 via its
ancillary domain is required for versican processing at Glu441-Ala442."
https://pmc.ncbi.nlm.nih.gov/articles/PMC4183820/

If chains are required for cleavage rather than obstructing it, removing
them should reduce cleavage. Shown for ADAMTS5, not ADAMTS-4 -- that gap
matters and should not be glossed.
