"""How far can a CS chain reach, and how far does it need to?

Two closed-form expressions. No simulation, no sampling -- these are
formulas you could evaluate on a calculator, and that is worth saying
out loud so nobody describes this work as molecular modelling.

ON THE CONSTANTS
----------------
Every parameter below is now traced to a published source (METHODS.md
section 5). They still carry real uncertainty -- persistence length in
particular spans 8-13 nm across methods -- so this module remains an
order-of-magnitude argument. The point is that the conclusion does not
depend on where in that range you land: see `sensitivity_sweep()`, which
evaluates the worst case over the whole sourced parameter space.
"""

import math

# --- parameters, each sourced in METHODS.md section 5 -----------------
# Kohn et al. 2004 PNAS: Rg = 1.927 * N^0.598 angstroms, SAXS, 28 proteins.
IDP_PREFACTOR = 0.1927    # nm
IDP_EXPONENT = 0.598      # dimensionless

# CS persistence length. Published values span 8-13 nm (coarse-grained
# simulation, SANS, salt-dependence studies). 10.3 nm is the Martini 3
# estimate; the low end is used as the conservative case.
CS_PERSISTENCE_NM = 10.3  # nm
CS_PERSISTENCE_RANGE_NM = (4.0, 12.7)   # 4.0 = this repo's old unsourced guess, kept as a floor

# Helical axial rise per disaccharide, X-ray fibre/crystal diffraction:
# 0.913 nm (C4S, Ca salt) to 0.95 nm (C6S three-fold helix).
CS_CONTOUR_PER_DISACCHARIDE_NM = 0.93
CS_CONTOUR_RANGE_NM = (0.91, 1.00)

# Axial rise per residue of a fully extended (beta) backbone. Textbook.
EXTENDED_PEPTIDE_NM_PER_RESIDUE = 0.35

# Persistence length of a disordered polypeptide backbone. Single-molecule
# force spectroscopy on cNup153 gives 0.39 +/- 0.14 nm; simulation from
# dihedral preferences gives ~0.4 nm (0.39 for ubiquitin, matching AFM).
# Reported values run 0.3-1.0 nm depending on method and solvent, so the
# range is swept rather than trusted. See METHODS.md section 5a.
PEPTIDE_PERSISTENCE_NM = 0.4
PEPTIDE_PERSISTENCE_RANGE_NM = (0.3, 1.0)
# ---------------------------------------------------------------------


def _wlc_end_to_end(lp, lc):
    """Worm-like chain RMS end-to-end distance, in nm.

        Ree^2 = 2*lp*Lc * (1 - (lp/Lc)*(1 - exp(-Lc/lp)))

    The standard model for a polymer that is neither floppy string nor
    rigid rod. `lp` (persistence length) is how far along the chain you
    travel before it forgets which way it was pointing; `lc` is the
    contour length, the chain's fully stretched-out length.

    Limits: lc << lp gives a rigid rod, Ree -> lc. lc >> lp approaches a
    random walk, Ree -> sqrt(2*lp*lc) from below.

    Both polymers in this module go through here, which is the point --
    see the note on `peptide_coil_reach`.
    """
    if lc <= 0:
        return 0.0
    return math.sqrt(2 * lp * lc * (1 - (lp / lc) * (1 - math.exp(-lc / lp))))


def peptide_coil_reach(n_residues):
    """End-to-end distance (nm) of a disordered peptide linker.

    Modelled as a worm-like chain with a polypeptide persistence length
    -- the SAME model used for the CS chain, just with different
    constants. One physical model for both polymers.

    WHY THIS REPLACED AN EARLIER VERSION
    ------------------------------------
    This used to evaluate Kohn et al.'s radius-of-gyration scaling law,
    `sqrt(6) * 0.1927 * N^0.598`. That was wrong twice over:

      1. `sqrt(6) * Rg` is the ideal-chain conversion. With an
         excluded-volume exponent (nu = 0.598) the ratio is ~6.3, not 6.
         Small -- a couple of percent.

      2. The real problem: Kohn's law describes the radius of gyration of
         an ENTIRE denatured protein of N residues. Applying it to an
         18-residue INTERNAL segment of a folded protein extrapolates far
         below the fitted range AND asks for a different quantity -- an
         internal segment has both ends tethered to the rest of the
         structure, which constrains it differently from a free chain.

    Neither defect changed any published conclusion, because the
    shielding argument rests on `peptide_extended_reach` (the worst case)
    and never on this function. It matters for substrates where the
    separation is large enough that a fully extended linker stops being
    an informative bound -- see `extended_bound_is_informative`.

    `peptide_coil_reach_kohn` is retained for the comparison documented
    in METHODS.md section 5a. It is not used by anything.
    """
    lc = EXTENDED_PEPTIDE_NM_PER_RESIDUE * n_residues
    return _wlc_end_to_end(PEPTIDE_PERSISTENCE_NM, lc)


def peptide_coil_reach_kohn(n_residues):
    """DEPRECATED. The superseded Kohn-scaling estimate, kept for comparison.

    Do not use for conclusions. See `peptide_coil_reach` for why, and
    METHODS.md section 5a for the numbers side by side.
    """
    rg = IDP_PREFACTOR * n_residues ** IDP_EXPONENT
    return math.sqrt(6) * rg


def peptide_extended_reach(n_residues):
    """Length (nm) of the same peptide pulled completely straight.

    The worst case for the shielding argument: if even a fully extended
    linker is shorter than the chain's reach, the chain can cover the
    cleavage site regardless of how the backbone is arranged.
    """
    return EXTENDED_PEPTIDE_NM_PER_RESIDUE * n_residues


def cs_chain_reach(n_disaccharides, persistence_nm=None,
                   contour_per_disaccharide_nm=None):
    """End-to-end distance (nm) of a CS chain, as a worm-like chain.

    `persistence_nm` and `contour_per_disaccharide_nm` default to the
    sourced values (`CS_PERSISTENCE_NM`, `CS_CONTOUR_PER_DISACCHARIDE_NM`),
    so every call that omits them returns exactly what it did before.
    They exist so a caller can sweep the published ranges --
    `CS_PERSISTENCE_RANGE_NM`, `CS_CONTOUR_RANGE_NM` -- without
    reimplementing the worm-like chain.

    **Added 2026-12-14.** `coverage.segment_density` had been accepting
    both as keywords and silently discarding them, because this function
    did not take them: the result was a flat, fabricated insensitivity to
    persistence length. Taking them here is what makes that sweep real.
    """
    lp = CS_PERSISTENCE_NM if persistence_nm is None else persistence_nm
    rise = (CS_CONTOUR_PER_DISACCHARIDE_NM if contour_per_disaccharide_nm
            is None else contour_per_disaccharide_nm)
    return _wlc_end_to_end(lp, rise * n_disaccharides)


def extended_bound_is_informative(separation_residues, n_disaccharides):
    """Is the fully-extended linker still a useful worst case?

    The shielding argument compares chain reach against a linker pulled
    completely straight, because that is the hardest case for the
    hypothesis. That logic only works while the extended linker is
    SHORTER than the chain's reach.

    Past a crossover separation the extended linker exceeds the chain,
    and `covers_site` starts reporting False -- not because the chain
    cannot reach, but because a long linker is never straight. Beyond
    that point the coil estimate is the physically relevant one and this
    function returns False, meaning: stop quoting the extended bound and
    use `peptide_coil_reach`.

    For brevican (d = 18) the crossover sits far above 18 at every
    sourced constant, which is why the broken coil formula never
    mattered there. Large-separation substrates are a different story.
    """
    chain = cs_chain_reach(n_disaccharides)
    return {
        "separation_residues": separation_residues,
        "chain_reach_nm": chain,
        "crossover_residues": chain / EXTENDED_PEPTIDE_NM_PER_RESIDUE,
        "extended_bound_usable": peptide_extended_reach(separation_residues) < chain,
    }


def shielding_verdict(separation_residues, n_disaccharides):
    """Can a chain anchored `separation_residues` away cover the site?

    TWO REGIMES, AND THE VERDICT MEANS DIFFERENT THINGS IN EACH
    -----------------------------------------------------------
    The preferred comparison is against a FULLY EXTENDED linker, because
    that is the hardest case for the hypothesis: any real conformation is
    shorter, so clearing the extended length clears every arrangement of
    the backbone. A verdict reached that way is conservative and depends
    on almost nothing.

    That logic only holds while the extended linker is SHORTER than the
    chain's reach. Past the crossover (~30 residues at the pessimistic
    corner, ~72 at the central estimate) the extended linker exceeds the
    chain, and comparing against it would report "no" for a long linker
    that is simply never straight -- an arithmetic artifact, not biology.

    So past the crossover the verdict switches to the COIL estimate, and
    `regime` says which comparison was used. A coil-regime verdict is
    weaker IN KIND, not merely in margin: it depends on the worm-like
    chain model and the 0.4 nm peptide persistence length, where an
    extended-regime verdict does not.

    Brevican (d = 18) is extended-regime. Versican (d = 66 and 161) is
    coil-regime. Quoting them as if they carried the same evidential
    weight would be wrong, which is what this split exists to prevent.
    """
    chain = cs_chain_reach(n_disaccharides)
    extended = peptide_extended_reach(separation_residues)
    coil = peptide_coil_reach(separation_residues)
    extended_usable = extended < chain

    if extended_usable:
        regime = "extended"
        covers = chain > extended
        strength = "conservative"
    else:
        regime = "coil"
        covers = chain > coil
        strength = "model-dependent"

    return {
        "separation_residues": separation_residues,
        "chain_reach_nm": chain,
        "linker_extended_nm": extended,
        "linker_coil_nm": coil,
        "ratio_vs_extended": chain / extended if extended else float("inf"),
        "ratio_vs_coil": chain / coil if coil else float("inf"),
        # Which comparison the verdict below actually used.
        "regime": regime,
        "verdict_strength": strength,
        "extended_bound_usable": extended_usable,
        # Regime-appropriate. Read `regime` before quoting this.
        "covers_site": covers,
        # Both raw comparisons, so nothing is hidden by the choice above.
        "covers_site_vs_extended": chain > extended,
        "covers_site_vs_coil": chain > coil,
    }


def sensitivity_sweep(separation_residues, n_disaccharides_range=(20, 44, 60)):
    """Worst case for the shielding hypothesis over the sourced ranges.

    The constants above are uncertain, so the honest question is not
    "what is the reach?" but "does any defensible choice of constants
    overturn the conclusion?". This evaluates the corners and returns
    the least favourable one.

    If `covers_site` is True here, it is True everywhere in the range,
    and the claim does not rest on a parameter choice.
    """
    extended = peptide_extended_reach(separation_residues)
    worst = None
    for lp in CS_PERSISTENCE_RANGE_NM:
        for rise in CS_CONTOUR_RANGE_NM:
            for n in n_disaccharides_range:
                reach = _wlc_end_to_end(lp, rise * n)
                if worst is None or reach < worst["chain_reach_nm"]:
                    worst = {
                        "persistence_nm": lp,
                        "contour_per_disaccharide_nm": rise,
                        "n_disaccharides": n,
                        "chain_reach_nm": reach,
                    }
    worst["linker_extended_nm"] = extended
    worst["ratio_vs_extended"] = worst["chain_reach_nm"] / extended if extended else float("inf")
    worst["covers_site"] = worst["chain_reach_nm"] > extended
    return worst


# --- the ChABC residual stub ------------------------------------------
# Chondroitinase ABC does not shave the serine clean. It leaves a
# residual glycan, and the composition matters because this repository
# previously modelled it as three CS disaccharides, which it is not.
#
# The canonical remnant (ChABC, and ChABC B) is a HEXASACCHARIDE:
#   - the CS-protein linkage region tetrasaccharide, GlcA-Gal-Gal-Xyl-O-Ser,
#     which is NOT chondroitin and is NOT a chondroitinase substrate, so
#     it survives digestion however processive the exolyase is; plus
#   - ONE unsaturated CS disaccharide, dehydrated at the terminal GlcA.
# So of the six sugars, FOUR are linkage region and TWO are CS.
# Reported as the predominant species (~90%) after ChABC depolymerisation,
# with longer variants also present; chondroitinase AC instead leaves the
# bare tetrasaccharide, and a bikunin-type linkage missing one Gal leaves
# a pentasaccharide. Sources in METHODS.md section 5b.
#
# Axial rise is therefore quoted PER MONOSACCHARIDE, not per CS
# disaccharide, since two thirds of the stub is not a CS helix. The value
# is derived from the same X-ray helical rise used for CS
# (0.93 nm per disaccharide => 0.465 nm per sugar) and applying it to the
# linkage region is an ASSUMPTION, flagged in the return value.
SUGAR_RISE_NM = CS_CONTOUR_PER_DISACCHARIDE_NM / 2.0
SUGAR_RISE_RANGE_NM = (CS_CONTOUR_RANGE_NM[0] / 2.0, CS_CONTOUR_RANGE_NM[1] / 2.0)

# Residual stub species, in monosaccharides.
STUB_SPECIES = {
    "tetrasaccharide": 4,   # chondroitinase AC; linkage region alone
    "pentasaccharide": 5,   # bikunin-type linkage, one Gal short
    "hexasaccharide": 6,    # ChABC, the ~90% species: linkage + 1 CS disacch.
    "octasaccharide": 8,    # a longer variant; the worst case for a false negative
}


def chabc_stub_reach(species="hexasaccharide", sugar_rise_nm=SUGAR_RISE_NM):
    """How far can the glycan ChABC leaves behind still reach, in nm?

    This is the project's main FALSE-NEGATIVE risk, not a supporting
    detail. If the stub can still span the linker to the cleavage bond,
    then a null result in the ChABC-first arm of the experiment is
    uninformative rather than evidence against H1 -- the chain was
    truncated, not removed.

    WHY THIS IS NOT `cs_chain_reach(3)`
    -----------------------------------
    It used to be. Three CS disaccharides and a hexasaccharide stub have
    the same sugar COUNT, so the contour lengths agree, but they are not
    the same molecule: four of the six sugars are linkage region, which
    has no CS helix and is not a chondroitinase substrate. Modelling it
    as CS was a composition error that happened not to change the number.
    It is written out explicitly here so the coincidence is visible
    rather than load-bearing.

    AND THE MODEL BARELY MATTERS AT THIS LENGTH
    -------------------------------------------
    The stub's contour (~2.8 nm) is far below any persistence length in
    this module (CS: 10.3 nm), so it is effectively a rigid rod and the
    worm-like chain correction costs only a few percent. `rod_fraction`
    reports reach/contour. This is the opposite of the full-chain case,
    where the WLC model does the work -- so the stub number is robust
    against the persistence length, which is the single most uncertain
    constant in this repository.
    """
    if species not in STUB_SPECIES:
        raise ValueError(
            "unknown stub species %r; expected one of %s"
            % (species, sorted(STUB_SPECIES))
        )
    n_sugars = STUB_SPECIES[species]
    contour = sugar_rise_nm * n_sugars
    reach = _wlc_end_to_end(CS_PERSISTENCE_NM, contour)
    return {
        "species": species,
        "n_sugars": n_sugars,
        "n_linkage_sugars": min(n_sugars, 4),
        "n_cs_sugars": max(0, n_sugars - 4),
        "sugar_rise_nm": sugar_rise_nm,
        "contour_nm": contour,
        "reach_nm": reach,
        # ~1.0 means a rigid rod: the WLC model is doing almost nothing.
        "rod_fraction": reach / contour if contour else 0.0,
        # The linkage region is not a CS helix; its rise is assumed, not measured.
        "rise_assumed_for_linkage_region": True,
    }


def stub_false_negative_risk(separation_residues, species="hexasaccharide"):
    """Can the ChABC stub still cover the cleavage bond?

    Compares the stub against BOTH linker bounds, because the answer
    differs between them and the difference is the whole point:

      - vs the fully extended linker: if the stub is shorter, it cannot
        reach under any backbone conformation. A clean negative.
      - vs the worm-like coil estimate: a real, relaxed linker is much
        shorter than extended, so the stub may well reach it.

    For brevican (d = 18) the stub clears the coil estimate and not the
    extended one, which is exactly the uncomfortable middle: the honest
    reading is that the ChABC-first arm is AMBIGUOUS, and that a
    genuinely chain-free control needs a xylosyltransferase-null
    background or a Ser-to-Ala mutant rather than an enzyme.
    """
    stub = chabc_stub_reach(species)
    extended = peptide_extended_reach(separation_residues)
    coil = peptide_coil_reach(separation_residues)
    reaches_coil = stub["reach_nm"] > coil
    reaches_extended = stub["reach_nm"] > extended
    if reaches_extended:
        verdict = "stub reaches the bond under any conformation"
    elif reaches_coil:
        verdict = "ambiguous -- stub reaches a relaxed linker but not an extended one"
    else:
        verdict = "stub cannot reach the bond"
    return {
        "separation_residues": separation_residues,
        "species": species,
        "stub_reach_nm": stub["reach_nm"],
        "linker_extended_nm": extended,
        "linker_coil_nm": coil,
        "ratio_vs_coil": stub["reach_nm"] / coil if coil else float("inf"),
        "ratio_vs_extended": stub["reach_nm"] / extended if extended else float("inf"),
        "reaches_vs_coil": reaches_coil,
        "reaches_vs_extended": reaches_extended,
        "verdict": verdict,
    }


def stub_species_sweep(separation_residues):
    """Every stub species against one separation, worst case last.

    The hexasaccharide is the ~90% species, but longer variants are
    reported, and a longer stub is the worse case for H1. Sweeping makes
    the exposure visible instead of resting on the modal species.
    """
    order = sorted(STUB_SPECIES, key=lambda s: STUB_SPECIES[s])
    return [stub_false_negative_risk(separation_residues, s) for s in order]
