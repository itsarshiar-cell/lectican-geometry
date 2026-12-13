"""Scan a sequence for the ADAMTS-4 cleavage motif.

*** THIS MODULE IS A SCANNER, NOT A RESULT. Nothing has been run on
NG2 or neurocan, and no conclusion about G14 or G1 should be drawn from
it until its recall on known sites is understood -- which
`tests/test_cleavage_motif.py` measures and which is NOT good. ***

THE MOTIF
---------
From phage display against a 13-mer library of diversity 10^8:

    E-(AFVLMY)-X(0,1)-(RK)-X(2,3)-(ST)-(VYIFWMLA)

with Glu as P1, i.e. the scissile bond falls immediately after the
leading E. Hills R, Mazzarella R, Fok K, Liu M, Nemirovskiy O, Leone J,
et al., "Identification of an ADAMTS-4 Cleavage Motif Using Phage
Display Leads to the Development of Fluorogenic Peptide Substrates and
Reveals Matrilin-3 as a Novel Substrate", J Biol Chem
2007;282(15):11101-9, https://doi.org/10.1074/jbc.M611588200
(DOI resolved 2026-12-13; no retraction or notice.) See METHODS.md 11.

WHY IT IS HERE
--------------
G14 asks whether ADAMTS-4 can cleave NG2, and G1 asks where it cleaves
neurocan. Both are blocked on a residue-level site that nobody has
mapped. This module is the cheap partial route recorded in G14: scan for
the motif and see.

It is sequence pattern matching, exactly like `find_sites.py`, and
introduces no coordinates and no structural modelling. The README's
scope statement is unaffected.

WHAT IT CANNOT DO, AND THIS IS THE IMPORTANT PART
-------------------------------------------------
`find_sites.py` carries three mistakes in its history as warnings. This
module starts with one already known, before a single scan:

  **The motif does not describe brevican's own cleavage site.** Brevican
  is cut at Glu400-Ser401, so its P1' is serine -- and serine is not in
  (AFVLMY). The one ADAMTS-4 site this entire repository is built on is
  a motif miss.

That bounds every inference from this scanner, in one direction only:

  * A motif HIT is worth following up. The motif was selected for
    cleavable peptides, so a hit marks a plausible candidate bond.
  * A motif MISS means very little. The motif misses a real, known,
    well-characterised site on the project's anchor substrate, so
    "no match in NG2" is NOT evidence that ADAMTS-4 cannot cleave NG2.

Anyone using an absence of hits to argue for C1 is repeating, in a new
form, the inference failure that METHODS.md 11 records.

Phage display selects for what a protease will cut in a short, free,
unstructured peptide. Real substrates are folded, glycanated, and
presented in a matrix, and ADAMTS-4 in particular depends heavily on its
distant spacer exosites for substrate recognition (STRUCTURE.md 1) --
which a 13-mer cannot engage at all. A motif derived this way describes
the catalytic cleft's preference, not the enzyme's substrate repertoire.
"""

import re

# --- the motif, component by component -------------------------------
# Written out rather than as one opaque regex so that each class can be
# checked against the paper independently.
P1 = "E"                      # Glu, the residue before the scissile bond
P1_PRIME = "AFVLMY"           # position immediately after the cut
GAP_1 = (0, 1)                # X(0,1)
BASIC = "RK"                  # (RK)
GAP_2 = (2, 3)                # X(2,3)
HYDROXYL = "ST"               # (ST)
P_LAST = "VYIFWMLA"           # final position

MOTIF_REGEX = "%s[%s].{%d,%d}[%s].{%d,%d}[%s][%s]" % (
    P1, P1_PRIME, GAP_1[0], GAP_1[1], BASIC, GAP_2[0], GAP_2[1],
    HYDROXYL, P_LAST,
)
MOTIF_PATTERN = re.compile(MOTIF_REGEX)

# Shortest and longest the whole motif can be, for sanity checks.
MIN_LEN = 1 + 1 + GAP_1[0] + 1 + GAP_2[0] + 1 + 1
MAX_LEN = 1 + 1 + GAP_1[1] + 1 + GAP_2[1] + 1 + 1
# ---------------------------------------------------------------------


def find_motif_sites(seq, region=None):
    """Every motif match in `seq`, as candidate ADAMTS-4 bonds.

    `region` is an optional 1-based inclusive (start, end) to restrict
    the scan, so a caller can stay inside a flexible span the way
    `find_sites.py` stays inside a domain bound.

    Matches may overlap, so the scan steps one residue at a time rather
    than using `finditer`, which would skip a match starting inside the
    previous one.

    Returns a list of dicts: `p1` and `p1_prime` are the 1-based
    positions of the predicted scissile bond, `match` the matched
    substring.
    """
    lo, hi = (1, len(seq)) if region is None else region
    out = []
    for i in range(lo - 1, min(hi, len(seq))):
        m = MOTIF_PATTERN.match(seq, i)
        if m and m.end() <= hi:
            out.append({
                "p1": i + 1,
                "p1_prime": i + 2,
                "match": m.group(0),
                # flagged on every row so it cannot be dropped downstream
                "status": "PREDICTION -- motif match, not a mapped site",
            })
    return out


def bond_matches_motif(seq, p1):
    """Does the motif match starting at the known bond's P1 residue?

    Used to measure recall on sites that ARE mapped, which is the only
    honest way to calibrate the scanner. `p1` is 1-based.
    """
    if p1 < 1 or p1 > len(seq):
        raise ValueError("p1 %d outside sequence of length %d" % (p1, len(seq)))
    m = MOTIF_PATTERN.match(seq, p1 - 1)
    return {
        "p1": p1,
        "matches": m is not None,
        "match": m.group(0) if m else None,
        "context": seq[max(0, p1 - 1): p1 + MAX_LEN - 1],
    }


def recall_on_known_bonds(targets, read_fasta, root=""):
    """Recall of the motif across every target with a mapped bond.

    `targets` is the TARGETS dict and `read_fasta` is injected rather
    than imported so this module stays importable on its own.

    Returns {target_key: bond_matches_motif(...)} plus a "_summary" key.
    This is a MEASUREMENT OF THE SCANNER, not a result about biology.
    """
    import os
    out = {}
    hit = miss = 0
    for key, spec in targets.items():
        if not spec.get("fasta") or not spec.get("cleavage"):
            continue
        path = os.path.join(root, spec["fasta"]) if root else spec["fasta"]
        if not os.path.exists(path):
            continue
        seq = read_fasta(path)
        if isinstance(seq, tuple):          # sequence_tools returns (header, seq)
            seq = seq[1]
        res = bond_matches_motif(seq, spec["cleavage"][0])
        res["name"] = spec["name"]
        out[key] = res
        if res["matches"]:
            hit += 1
        else:
            miss += 1
    out["_summary"] = {"hit": hit, "miss": miss,
                       "recall": (hit / (hit + miss)) if (hit + miss) else None}
    return out
