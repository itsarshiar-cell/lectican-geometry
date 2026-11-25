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


def find_candidates(seq, flank=6):
    """Return a list of candidate attachment sites, N-terminus to C.

    Each entry is a dict with:
      pos     1-based position of the serine
      motif   'SG', 'GS', or 'GSG' if both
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

        motif = None
        if after == "G":
            motif = "SG"
        if before == "G":
            motif = "GS" if motif is None else "GSG"
        if motif is None:
            continue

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
