# The two enzymes, structurally -- only the parts this project depends on

This file exists because several of this project's conclusions turn on
enzyme architecture, and the architecture was never written down. It is
deliberately partial: it covers what bears on `d`, on the H2 window
model (G9), and on the ChABC stub (HYPOTHESES.md, the experiment
section), and nothing else.

**Scope warning, consistent with the README.** Recording domain
boundaries is not the same as doing structural modelling. No coordinates
are used anywhere in this repository and none are introduced here. These
are sequence-level domain positions and published observations about
them.

---

## 1. ADAMTS-4 -- a protease with a separate gripping end

### Domain order

ADAMTS-4 is a secreted, multidomain zinc metalloprotease. From the N
terminus:

| Domain | Residues (human) | What it does here |
| --- | --- | --- |
| Signal peptide + propeptide | furin site at **208-212** | keeps the enzyme latent until cleaved off |
| **Catalytic** | **214-428** | holds the zinc; cuts the scissile bond |
| Disintegrin-like | **438-508**, after a 9-residue linker | structural; part of the resolved crystal |
| Thrombospondin repeat (TSR) | ~**557-628** | **no electron density in the crystal** |
| Cysteine-rich | boundaries not established in sources read | |
| **Spacer** | hypervariable loops at **717-724** and **788-795** | **substrate recognition -- the exosites** |

Sources: domain inventory and furin site,
https://www.sciencedirect.com/topics/biochemistry-genetics-and-molecular-biology/adamts4;
catalytic domain 214-428 and disintegrin 438-508 with the 9-residue
linker and the undefined 557-628 density, Mosyak et al., Protein Science
2008, https://onlinelibrary.wiley.com/doi/10.1110/ps.073287008;
spacer hypervariable loop positions, Santamaria et al., Sci Rep 2019,
https://pmc.ncbi.nlm.nih.gov/articles/PMC6662762/.

The region after the catalytic domain -- disintegrin, TSR, cysteine-rich,
spacer -- is collectively the **ancillary domain**. That is the term
HYPOTHESES.md H2 uses.

### The two facts that matter most

**1. Cutting and gripping happen at different ends of the molecule.**
The catalytic site is at 214-428; the recognition exosites are in the
spacer at 717-795. H2 is the hypothesis that a CS chain must reach from
its attachment point to that distant gripping end *while* the catalytic
site sits on the bond. That is why H2 predicts a window rather than a
threshold: the two contacts must be satisfiable simultaneously.

**2. ADAMTS-4 depends on that gripping end far more than ADAMTS5 does.**
Deleting the spacer costs ADAMTS-5 19-fold in versicanase activity and
ADAMTS-4 **167-fold** (Santamaria 2019). ADAMTS-4 is also the weaker
versicanase overall -- kcat/Km 1.86 vs 34.6 x 10^5 M^-1 s^-1 on V1.

This cuts against H1 for versican and is why PREREGISTRATION.md
registers H2 for the V1 arm. An enzyme whose activity collapses without
its substrate-gripping domain is an enzyme that needs something to grip.

### Why G9 is blocked, restated structurally

G9 records that the H2 window cannot be parameterised because the
catalytic-to-spacer distance is unknown. The structural reason is
sharper than "no full-length structure exists":

- PDB **3b2z** covers the catalytic and disintegrin domains only.
- The intervening TSR region, ~557-628, **had no electron density** even
  in that structure.
- The span from the end of the catalytic domain (~428) to the spacer
  loops (~717-795) is roughly **290-370 residues**, much of it
  unresolved.

**So a full-length structure might not yield a distance at all.** If
that linker is genuinely flexible, the catalytic-to-spacer separation is
a *distribution*, not a number, and the H2 window would have to be
modelled as a range of enzyme conformations rather than a fixed
geometry. That is a harder problem than G9 currently describes, and it
should be recorded there as such before anyone treats "wait for a
structure" as the fix.

---

## 2. Chondroitinase ABC -- two enzymes, not one

### What is actually in the tube

"Chondroitinase ABC" from *Proteus vulgaris* is conventionally supplied
as a **mixture of two distinct enzymes**:

| | Action | Consequence |
| --- | --- | --- |
| **ChABC I** (chondroitin sulfate ABC endolyase) | **endolytic** -- cuts internally, wide-open substrate cleft | fragments long chains |
| **ChABC II** (ABC exolyase) | **exolytic** -- processively removes disaccharides from an end | drives depolymerisation to completion |

The complete depolymerisation of CS to unsaturated disaccharides
attributed to "chondroitinase ABC" is most likely the **combination** of
the endo- and exo-acting enzymes, not the action of one
(https://pmc.ncbi.nlm.nih.gov/articles/PMC1134771/).

### Architecture

Both are three-domain enzymes. ChABC I: an N-terminal domain whose fold
resembles carbohydrate-binding domains of xylanases and lectins, with
middle and C-terminal domains resembling chondroitin lyase AC and
bacterial hyaluronidases; the catalytic site sits in a cleft between
domains, with open and closed conformations for substrate entry and
product release (Huang et al., J Mol Biol 2003,
https://pubmed.ncbi.nlm.nih.gov/12706721/). ChABC II has an N-terminal
domain at residues 14-170, a catalytic domain at 171-593, and a
C-terminal domain at 594-1014.

### Mechanism

Both act by **beta-elimination**, not hydrolysis. In ChABC I, Tyr242 acts
as the general base abstracting the C5 proton from glucuronic acid, with
Asn183 and His233 neutralising the glucuronate carboxylate. Residue
numbering differs between reports (His501/Tyr508/Arg560 are given
elsewhere), so any specific residue claim should be traced to its own
paper before use.

**Why beta-elimination matters here.** It leaves an unsaturated
(4,5-dehydro) uronic acid at the new end. This is the chemistry behind
the Delta-disaccharide products that glycoproteomics workflows detect,
and it is what makes ChABC digestion visible as a mobility shift on a
gel -- the band-sharpening test used as the glycanation gate in
PREREGISTRATION.md 5a.

### The stub, and why the endo/exo split complicates it

HYPOTHESES.md puts the residual ChABC stub at a **hexasaccharide --
three disaccharides, reach 2.67 nm** -- taken from glycoproteomics
workflows that search for `Res 6-mer` after digestion. Against
brevican's extended linker bound (6.30 nm) the stub cannot reach the
bond; against the coil estimate (2.17 nm) it marginally can, ratio 1.23.
That margin is the project's main false-negative risk.

**The structural facts above make the 2.67 nm figure less safe than it
looks, in both directions:**

- A processive **exolyase** trimming to completion argues for a *shorter*
  residual stub than an endolyase alone would leave.
- But the **linkage region** (the GlcA-Gal-Gal-Xyl tetrasaccharide that
  attaches CS to the serine) is not chondroitin and is not a
  chondroitinase substrate, so some stub always remains regardless of
  how processive the exolyase is.
- So "hexasaccharide" may be the linkage tetrasaccharide plus one
  disaccharide rather than three CS disaccharides. **Those are different
  molecules with different lengths**, and this repository's 2.67 nm uses
  the CS disaccharide constant for all three units.

**This is an open item, not a finding.** It is the thing to resolve
before the stub number is used to argue anything, and it is listed in
AIMS.md.

---

## 3. What a reader should take from this file

1. ADAMTS-4 cuts at one end and recognises at the other, ~290-370
   residues apart, through a linker that is disordered where it has been
   looked at. That is the whole basis of H2's window, and the reason the
   window cannot yet be computed.
2. ADAMTS-4 needs its gripping domain much more than ADAMTS5 does. That
   is a structural argument for H2 on versican, independent of the
   geometry.
3. ChABC is two enzymes with different action patterns, and the stub it
   leaves is a composite of CS disaccharide and a chondroitinase-
   resistant linkage tetrasaccharide. The project's stub reach treats it
   as uniform CS. That needs fixing.
