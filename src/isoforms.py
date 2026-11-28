"""Convert residue positions between splice-isoform enumerations.

The mechanism; the per-protein data lives in `data/isoforms.py`.

An isoform is the canonical sequence with stretches deleted. So a
position in isoform coordinates maps to canonical coordinates by adding
back the length of every deletion that falls before it, and a canonical
position maps the other way by subtracting those -- unless it sits
INSIDE a deletion, in which case it does not exist in that isoform at
all, and the honest answer is None rather than a number.

That None is the whole point. The failure mode this module exists to
prevent is a position being silently converted into a plausible-looking
wrong number, which is exactly what METHODS.md section 6 documents.

The data module is named `isoform_specs` rather than `isoforms` because
`src/` and `data/` are both on sys.path and the names would collide.
"""

from isoform_specs import ISOFORM_SPECS


def _deletions_before(spec, canonical_pos):
    """Total residues deleted strictly before `canonical_pos`."""
    return sum(
        end - start + 1
        for start, end in spec["deletions"]
        if end < canonical_pos
    )


def _in_deletion(spec, canonical_pos):
    """The deletion interval containing this position, or None."""
    for start, end in spec["deletions"]:
        if start <= canonical_pos <= end:
            return (start, end)
    return None


def get_spec(protein, isoform):
    """Look up one isoform's spec, with a useful error if it is absent."""
    try:
        entry = ISOFORM_SPECS[protein]
    except KeyError:
        raise KeyError(
            f"no isoform spec for {protein!r}; known: {sorted(ISOFORM_SPECS)}"
        )
    try:
        return entry["isoforms"][isoform]
    except KeyError:
        raise KeyError(
            f"{protein!r} has no isoform {isoform!r}; "
            f"known: {sorted(entry['isoforms'])}"
        )


def to_canonical(protein, isoform, pos):
    """Isoform position -> canonical position.

    Always succeeds for a position within the isoform: every residue of
    an isoform exists in the canonical sequence, by construction.
    """
    spec = get_spec(protein, isoform)
    if not 1 <= pos <= spec["length"]:
        raise ValueError(
            f"{isoform} position {pos} outside 1..{spec['length']}"
        )
    # Walk the deletions in canonical order, adding each one back once the
    # running isoform index has passed its start.
    canonical = pos
    for start, end in sorted(spec["deletions"]):
        if canonical >= start:
            canonical += end - start + 1
    return canonical


def from_canonical(protein, isoform, pos):
    """Canonical position -> isoform position, or None if spliced out.

    Returns None rather than a number when the residue is absent from
    this isoform. Callers must handle None; treating it as 0 or skipping
    the check is how a wrong residue number enters an analysis.
    """
    spec = get_spec(protein, isoform)
    if _in_deletion(spec, pos) is not None:
        return None
    return pos - _deletions_before(spec, pos)


def convert(protein, from_isoform, to_isoform, pos):
    """Position in one isoform's numbering -> another's.

    Returns None if the residue does not exist in `to_isoform`.
    """
    return from_canonical(
        protein, to_isoform, to_canonical(protein, from_isoform, pos)
    )


def is_substituted(protein, isoform, canonical_pos):
    """Does this isoform carry a DIFFERENT residue at this position?

    A substituted position exists in both sequences but is not the same
    residue, so a sequence-based check (a motif scan, a cleavage-bond
    assertion) can legitimately disagree between isoforms there. Worth
    knowing before concluding that one of them is wrong.
    """
    spec = get_spec(protein, isoform)
    return canonical_pos in spec["substitutions"]


def splice_junctions(protein, isoform):
    """Canonical positions flanking each deletion, in isoform coordinates.

    A deletion fuses two stretches that were not adjacent in the
    canonical sequence, creating sequence context that exists in NO other
    isoform. A motif scan can therefore find a site at a junction that is
    an artifact of splicing, or miss one that the splice destroyed.

    Returns the isoform position immediately 5' of each fusion, so a
    caller can flag candidates landing within a window of it.
    """
    spec = get_spec(protein, isoform)
    out = []
    for start, end in sorted(spec["deletions"]):
        before = from_canonical(protein, isoform, start - 1)
        if before is not None:
            out.append({
                "isoform_pos_before_junction": before,
                "canonical_deleted": (start, end),
                "residues_removed": end - start + 1,
            })
    return out
