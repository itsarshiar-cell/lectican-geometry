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
        # Exact: UniProt Q96GW7 has Link 2 ending at 354 and EGF-like
        # starting at 646, so the inter-domain central region is 355-645.
        # UniProt also annotates 391-641 as "Disordered"; both choices give
        # the same candidate set. See METHODS.md 4.
        "central_domain": (355, 645),
        "notes": (
            "Single known ADAMTS-4 site. Rat equivalent is Glu395-Ser396 "
            "(P55068), a constant offset of 5 from human across this region. "
            "Ser418 is annotated by UniProt as a genuine CS attachment site "
            "(O-linked Xyl, PubMed 37453717). See METHODS.md 6 and 7."
        ),
    },

    # ---- versican isoforms, all four wired up 2026-11-28 ----

    "versican_v1_human": {
        "name": "Versican V1, human (GAG-beta only)",
        "accession": "P13611-2",
        "fasta": "data/sequences/P13611-2_versican_v1_human.fasta",
        "cleavage": (441, 442),
        "cleavage_expect": "EA",
        "numbering": "V1 isoform enumeration",
        # GAG-beta. Canonical (V0) 1336-3089 converted into V1 numbering
        # by src/isoforms.py, NOT by hand: isoforms.from_canonical(
        # "versican_human", "V1", 1336) == 349 and (..., 3089) == 2102.
        "central_domain": (349, 2102),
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
        "fasta": "data/sequences/P13611-1_versican_v0_human.fasta",
        "cleavage": (1428, 1429),
        "cleavage_expect": "EA",
        "numbering": "V0 isoform enumeration",
        # Both GAG domains: GAG-alpha 348-1335 + GAG-beta 1336-3089 are
        # contiguous in V0, so the combined span is 348-3089.
        "central_domain": (348, 3089),
        "notes": "Same bond as V1's Glu441-Ala442, renumbered for the longer isoform.",
    },
    "versican_v2_human": {
        "name": "Versican V2, human (GAG-alpha only)",
        "accession": "P13611-3",
        "fasta": "data/sequences/P13611-3_versican_v2_human.fasta",
        "cleavage": (405, 406),
        "cleavage_expect": "EQ",   # RESOLVED 2026-11-28, see METHODS.md 9
        "numbering": "V2/V0 enumeration (they coincide below 1336)",
        # GAG-alpha. V2's only deletion starts at 1336, so positions up to
        # 1335 are identical to V0 and need no conversion.
        "central_domain": (348, 1335),
        "notes": (
            "Two reviews disagreed on P1': 'Glu405-Gln406' vs 'E405-A406'. "
            "The sequence settles it -- positions 405/406 read Glu-Gln in "
            "both P13611-1 (V0) and P13611-3 (V2), so there is no alanine "
            "at 406 in either enumeration. See METHODS.md 9."
        ),
    },
    "versican_v3_human": {
        "name": "Versican V3, human (no GAG domains)",
        "accession": "P13611-4",
        "fasta": "data/sequences/P13611-4_versican_v3_human.fasta",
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
