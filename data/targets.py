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
flexible_regions  [(start, end)] spans that are continuously disordered,
                i.e. contain no folded domain. The polymer model is only
                valid when the cleavage site and the attachment site lie
                in the SAME span -- a worm-like chain cannot describe a
                path that crosses a disulfide-bonded globular domain.
                Aggrecan is the case that forced this field to exist.
curated_cs_sites  positions UniProt annotates as CARBOHYD "O-linked
                (Xyl...) (chondroitin sulfate) serine", in THIS target's
                numbering. Experimentally backed sites, independent of
                find_sites.py. Used to report d a second way -- see
                GAPS.md G3, which records that the predicted nearest
                site can be closer than the nearest curated one and so
                biases toward shielding.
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
        # UniProt Q96GW7 has Link 2 ending at 354 and EGF-like starting
        # at 646, so the inter-domain central region is 355-645. NOTE those
        # DOMAIN bounds are ECO:0000255 (PROSITE sequence-analysis
        # prediction), and the alternative "Disordered" 391-641 is
        # ECO:0000256 (MobiDB-lite predictor) -- both computational, not
        # measured. Do not describe them as exact. METHODS.md 4.
        # UniProt also annotates 391-641 as "Disordered"; both choices give
        # the same candidate set. See METHODS.md 4.
        "central_domain": (355, 645),
        # ECO:0000269, PubMed 25326458 and 37453717. See METHODS.md 7.
        "curated_cs_sites": [418],
        # Link 2 ends 354, EGF-like starts 646: one continuous span, and
        # it contains both the cleavage bond (400) and Ser418.
        "flexible_regions": [(355, 645)],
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
        # UniProt's 7 curated sites in V0 coords [659, 1548, 1631, 1935,
        # 1959, 2247, 2254], converted by isoforms.from_canonical. V0 659
        # sits in GAG-alpha and is spliced out of V1.
        "curated_cs_sites": [561, 644, 948, 972, 1260, 1267],
        "flexible_regions": [(349, 2102)],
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
        # UniProt P13611 CARBOHYD, canonical coordinates.
        "curated_cs_sites": [659, 1548, 1631, 1935, 1959, 2247, 2254],
        # GAG-alpha (348-1335) and GAG-beta (1336-3089) are contiguous
        # with no folded domain between, so they form ONE flexible span.
        "flexible_regions": [(348, 3089)],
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
        # Only V0 659 survives in V2; the other six are in GAG-beta.
        "curated_cs_sites": [659],
        "flexible_regions": [(348, 1335)],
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
        # All 7 of versican's curated CS sites lie in the spliced-out
        # region, so V3 has NONE. Derived, not asserted: UniProt's
        # annotations and the numbering layer agree that the built-in
        # negative control really carries no attachment sites.
        "curated_cs_sites": [],
        "flexible_regions": [],
        "notes": (
            "Carries neither GAG-alpha nor GAG-beta, so it bears no CS chains. "
            "The built-in negative control: whatever the chains do, V3 cannot "
            "do it."
        ),
    },

    "aggrecan_human": {
        "name": "Aggrecan, human",
        "accession": "P16112",
        "fasta": "data/sequences/P16112_aggrecan_human.fasta",
        # UniProt SITE 392..393 "Cleavage; by aggrecanase". Verified as
        # Glu-Ala in the sequence. This is the classic interglobular-domain
        # (IGD) aggrecanase site; the widely quoted "Glu373-Ala374" is the
        # same bond in bovine/rat numbering.
        "cleavage": (392, 393),
        "cleavage_expect": "EA",
        "numbering": "human precursor P16112 (2530 aa)",
        "central_domain": (676, 2278),
        # UniProt CARBOHYD, O-linked (Xyl...) chondroitin sulfate.
        "curated_cs_sites": [1530, 1567, 1581, 1587, 1591, 1601, 1703],
        # TWO separate flexible spans, and that is the whole point.
        # The IGD sits between Link 2 (ends 350) and Link 3 (starts 478).
        # The CS-bearing region sits after Link 4 (ends 675). Between them
        # lie Link 3 (478-573) and Link 4 (579-675) -- the folded,
        # disulfide-bonded G2 domain. The cleavage bond is in the FIRST
        # span and every CS site is in the SECOND, so no worm-like chain
        # connects them and this target must not produce a reach verdict.
        "flexible_regions": [(351, 477), (676, 2278)],
        "notes": (
            "ADAMTS-4 is named aggrecanase-1 and aggrecan is its canonical "
            "substrate, so this target looks like it should be the strongest "
            "case. It is instead the one that exposes a limit of the method: "
            "d = 1138 residues from the IGD cleavage site to the nearest "
            "curated CS site, with the folded G2 domain in between. A naive "
            "coil calculation returns 'covers = True' at that separation, "
            "which is physically meaningless. See GAPS.md G7. Literature "
            "reports further aggrecanase sites WITHIN the CS domain; those "
            "are not in UniProt as SITE features and are not entered here."
        ),
    },
}