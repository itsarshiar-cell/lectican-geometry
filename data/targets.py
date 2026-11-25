"""One entry per protein we analyse.

This is the whole reason the repo is one repo rather than several:
adding a new lectican is adding a dict here plus a FASTA file. The code
in src/ never changes.

Fields
------
name            human-readable
accession       UniProt accession (isoform suffix where relevant)
fasta           path under data/sequences, or None if not fetched yet
cleavage        (P1, P1') 1-based positions of the scissile bond
central_domain  (start, end) of the GAG-bearing central region, or absent
cleavage_expect two-letter string the code asserts it finds there
numbering       which paper's enumeration `cleavage` is in
notes           anything that would otherwise be lost
"""

TARGETS = {
    "brevican_human": {
        "name": "Brevican, human",
        "accession": "Q96GW7",
        "fasta": "data/sequences/Q96GW7_brevican_human.fasta",
        "cleavage": (400, 401),
        "cleavage_expect": "ES",
        "numbering": "human precursor, incl. signal peptide 1-22",
        "central_domain": (353, 645),  # approximate; see METHODS.md 4
        "notes": (
            "Single known ADAMTS-4 site. Rat equivalent is Glu395-Ser396. "
            "Rat/human offset is disputed -- see METHODS.md, 'Numbering conflict'."
        ),
    },

    # ---- not yet fetched. Drop the FASTA in and set `fasta` to run these. ----

    "versican_v1_human": {
        "name": "Versican V1, human (GAG-beta only)",
        "accession": "P13611-2",
        "fasta": None,
        "cleavage": (441, 442),
        "cleavage_expect": "EA",
        "numbering": "V1 isoform enumeration",
        "notes": (
            "Glu441-Ala442 in the GAG-beta domain; generates the DPEAAE "
            "neoepitope. THE IMPORTANT ONE: ADAMTS5 is reported to dock onto "
            "versican-V1's N-terminal GAG chains in order to cleave here, so "
            "for this target the chains may be REQUIRED rather than blocking. "
            "Opposite prediction to brevican."
        ),
    },
    "versican_v0_human": {
        "name": "Versican V0, human (GAG-alpha + GAG-beta)",
        "accession": "P13611-1",
        "fasta": None,
        "cleavage": (1428, 1429),
        "cleavage_expect": "EA",
        "numbering": "V0 isoform enumeration",
        "notes": "Same bond as V1's Glu441-Ala442, renumbered for the longer isoform.",
    },
    "versican_v2_human": {
        "name": "Versican V2, human (GAG-alpha only)",
        "accession": "P13611-3",
        "fasta": None,
        "cleavage": (405, 406),
        "cleavage_expect": None,   # DISPUTED -- see notes
        "numbering": "V2/V0 enumeration",
        "notes": (
            "Sources disagree on P1': 'Glu405-Gln406' in one review, "
            "'E405-A406' in another. cleavage_expect is deliberately None so "
            "the code will not pretend to verify a bond we cannot pin down. "
            "Resolve before using."
        ),
    },
    "versican_v3_human": {
        "name": "Versican V3, human (no GAG domains)",
        "accession": "P13611-4",
        "fasta": None,
        "cleavage": None,
        "cleavage_expect": None,
        "numbering": None,
        "notes": (
            "Carries neither GAG-alpha nor GAG-beta, so it bears no CS chains. "
            "The built-in negative control: whatever the chains do, V3 cannot "
            "do it."
        ),
    },
}
