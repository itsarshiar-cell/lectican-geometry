"""Splice-isoform definitions, for proteins whose isoforms renumber.

WHY THIS FILE EXISTS
--------------------
Versican's isoforms are not different proteins. They are the same gene
product with whole domains spliced out, and each one is numbered from its
own residue 1. So a single physical bond has several different names:

    Glu441-Ala442   in V1 enumeration
    Glu1428-Ala1429 in V0 enumeration

Same bond. Different number. METHODS.md section 6 documents what happened
to this project the last time two numbering conventions were mixed --
a precursor-versus-mature slip that produced a plausible-looking wrong
answer and survived several drafts. Versican offers four chances to make
the same mistake, so the conversion is written down, derived from UniProt
rather than from papers, and tested.

HOW A SPEC IS BUILT
-------------------
Read the UniProt `VAR_SEQ` features for the canonical entry. Each isoform
is the canonical sequence with certain stretches deleted and, sometimes,
single residues substituted. Record those, and both directions of
conversion follow mechanically.

Fields
------
canonical       accession of the displayed/canonical sequence
canonical_name  which isoform the canonical sequence IS
length          residue count, checked against the isoform FASTA
deletions       [(start, end)] in CANONICAL coordinates, inclusive,
                removed to produce this isoform
substitutions   {canonical_pos: residue} -- position still present but
                carrying a different residue than canonical
notes           anything a reader would otherwise have to rediscover
"""

# Human versican, UniProt P13611. Splice boundaries read from the
# VAR_SEQ feature table on 2026-11-28:
#
#   VSP_003082  348        P -> R   (in V1 and V3)
#   VSP_003083  349..1335  Missing  (in V1)        -> 987 residues
#   VSP_003084  1336..3089 Missing  (in V2)        -> 1754 residues
#   VSP_003085  349..3089  Missing  (in V3)        -> 2741 residues
#   VSP_003086  3355..3396 substituted (in Vint)   -- not modelled
#
# NOTE the off-by-one trap. UniProt annotates the GAG-alpha REGION as
# 348..1335, which is 988 residues -- but the splice removes only
# 349..1335 (987) and SUBSTITUTES 348. Using the region length as the
# offset gives 1429 instead of 1428 for the V1 cleavage bond, i.e. it
# silently points at Ala442 instead of Glu441. Derive offsets from
# VAR_SEQ, never from REGION.

VERSICAN_HUMAN = {
    "canonical": "P13611",
    "canonical_name": "V0",
    "isoforms": {
        "V0": {
            "accession": "P13611-1",
            "length": 3396,
            "deletions": [],
            "substitutions": {},
            "notes": "Canonical. Carries both GAG-alpha and GAG-beta.",
        },
        "V1": {
            "accession": "P13611-2",
            "length": 2409,
            "deletions": [(349, 1335)],          # GAG-alpha spliced out
            "substitutions": {348: "R"},
            "notes": (
                "GAG-beta only. THE IMPORTANT ONE: ADAMTS5 is reported to "
                "dock onto V1's N-terminal GAG chains in order to cleave at "
                "Glu441-Ala442, so here the chains may be REQUIRED rather "
                "than blocking -- see HYPOTHESES.md H2."
            ),
        },
        "V2": {
            "accession": "P13611-3",
            "length": 1642,
            "deletions": [(1336, 3089)],         # GAG-beta spliced out
            "substitutions": {},
            "notes": (
                "GAG-alpha only. Positions up to 1335 coincide with V0, "
                "which is why the GAG-alpha site at 405 is quoted as "
                "'V2/V0 enumeration' -- both are 405."
            ),
        },
        "V3": {
            "accession": "P13611-4",
            "length": 655,
            "deletions": [(349, 3089)],          # both GAG domains gone
            "substitutions": {348: "R"},
            "notes": (
                "Carries neither GAG domain, so bears no CS chains. The "
                "built-in negative control: whatever the chains do, V3 "
                "cannot do it."
            ),
        },
        # Vint (P13611-5) differs only in the C-terminal tail, far from
        # any GAG domain or known ADAMTS-4 site. Deliberately not modelled
        # -- add it if a cleavage site in that region ever matters.
    },
    # Functional regions, in CANONICAL (V0) coordinates. UniProt REGION
    # features. Use these for domain filtering, not for offsets.
    "regions": {
        "GAG-alpha": (348, 1335),
        "GAG-beta": (1336, 3089),
    },
}

ISOFORM_SPECS = {
    "versican_human": VERSICAN_HUMAN,
}
