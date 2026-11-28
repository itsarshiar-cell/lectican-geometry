"""Find candidate glycosaminoglycan (GAG) attachment serines.

The rule comes from the brevican literature, not from us:

  * a serine with a glycine immediately before OR after it
    (both Ser-Gly and Gly-Ser count -- Seidenbecher et al. 1995 scored
    both, and using only Ser-Gly misses real sites)
  * acidic residues (D or E) nearby make attachment more likely
    (Yamada et al. 1994, via patent WO1995026201A1)

This is pattern matching over a string. There is no model and no
prediction in any machine-learning sense: the same input always gives
exactly the same output, and you can check any line of it by hand.
"""

ACIDIC = set("DE")


# Residues accepted next to the serine.
#
# GLYCINE_ONLY is the rule this project started with, taken from
# Seidenbecher et al.'s Ser-Gly/Gly-Ser dipeptide scoring.
#
# SMALL_RESIDUES is Toledo et al. 2020's stated criterion (Glycobiology
# 30:989-1002, PMID 32337544): CS chains attach to serines adjacent to
# small residues, "typically glycine but occasionally alanine and
# serine". That is the source paper's own wording, so adopting it is not
# fitting to a validation set -- which matters, because METHODS.md 4
# documents what happened the last time a parameter here was tuned on
# the data it was then tested against.
#
# Measured against all 17 curated CS sites in the four lecticans
# (GAPS.md G2): glycine-only recovers 15/17, small-residues 16/17. The
# gain is neurocan Ser381, a Ser-Ala site.
# WHY THE NARROWER RULE IS STILL THE DEFAULT
#
# The extended rule has better recall, but it makes this project's actual
# output worse. `d` is set by the NEAREST candidate, and on versican V0
# the extended rule admits Ser1446 -- not a curated site -- which
# collapses d from 66 to 18 while the nearest CURATED site stays at 120.
# A rule that finds more real sites but shrinks d is a bad trade here,
# because small d is exactly what makes shielding look likely. Choosing
# glycine-only is therefore both the conservative choice and the one that
# keeps d comparable with everything recorded so far.
#
#   rule          brevican d   versican V0 d   recall (full pipeline)
#   glycine-only      18            66              14/17
#   small-residues    18            18              15/17
#   curated sites     18           120                 --
#
# Neither predicted d is known to be right: curated site lists are
# INCOMPLETE (aggrecan carries ~100 chains and UniProt curates 7), so
# Ser1446 may well be a real but unannotated site. The honest position is
# that d spans a range, which is what run_all.py now reports. See
# GAPS.md G2 and G3.
GLYCINE_ONLY = "G"
SMALL_RESIDUES = "GAS"


def find_candidates(seq, flank=6, neighbours=GLYCINE_ONLY):
    """Return a list of candidate attachment sites, N-terminus to C.

    `neighbours` is the set of residues accepted immediately before or
    after the serine. Default GLYCINE_ONLY ("G"); pass SMALL_RESIDUES
    ("GAS") for the higher-recall rule from Toledo et al. Both are kept
    callable so the two can be compared rather than one silently
    replacing the other -- see the note above on why the narrower one is
    the default, and tests/test_rule_generalisation.py.

    Each entry is a dict with:
      pos     1-based position of the serine
      motif   e.g. 'SG', 'GS', 'SA', 'ASG' -- the neighbour(s) matched,
              written in sequence order around the S
      context the surrounding sequence, for eyeballing
      acidic  how many D/E residues sit within +/- `flank`
    """
    out = []
    for i, aa in enumerate(seq):
        if aa != "S":
            continue
        pos = i + 1
        before = seq[i - 1] if i > 0 else ""
        after = seq[i + 1] if i + 1 < len(seq) else ""

        hit_before = before in neighbours and before != ""
        hit_after = after in neighbours and after != ""
        if not (hit_before or hit_after):
            continue

        # Motif label in sequence order, so 'GS' and 'SG' keep their old
        # meanings and a both-sides hit reads like 'GSG' / 'ASA'.
        motif = (before if hit_before else "") + "S" + (after if hit_after else "")

        lo = max(0, i - flank)
        hi = min(len(seq), i + flank + 1)
        ctx = seq[lo:hi]
        out.append({
            "pos": pos,
            "motif": motif,
            "context": ctx,
            "acidic": sum(1 for c in ctx if c in ACIDIC),
        })
    return out


def strong_candidates(candidates, min_acidic=3):
    """Candidates with enough acidic flanking to be taken seriously."""
    return [c for c in candidates if c["acidic"] >= min_acidic]


def nearest_to(candidates, position):
    """The candidate closest in sequence to `position`, with its distance.

    Returns (candidate, signed_offset). A positive offset means the
    attachment site is C-terminal (downstream) of `position`.
    """
    if not candidates:
        return None, None
    best = min(candidates, key=lambda c: abs(c["pos"] - position))
    return best, best["pos"] - position


def in_region(candidates, region):
    """Keep only candidates inside a (start, end) 1-based residue range.

    Why this matters: the sequence rule on its own is not sufficient.
    Lecticans carry essentially all their GAG chains in the central
    domain, between the N-terminal G1 and the C-terminal G3 globular
    regions. A Ser-Gly sitting inside a disulfide-bonded globular domain
    is not a plausible attachment point however acidic its neighbours
    are, and our scan finds one (Ser132, inside the G1 Ig-like domain).

    Filtering by domain is therefore part of the method, not a tidy-up.
    """
    if region is None:
        return list(candidates)
    start, end = region
    return [c for c in candidates if start <= c["pos"] <= end]
