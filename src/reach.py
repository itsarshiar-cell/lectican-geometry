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
# ---------------------------------------------------------------------


def peptide_coil_reach(n_residues):
    """End-to-end distance (nm) of a disordered peptide of n residues."""
    rg = IDP_PREFACTOR * n_residues ** IDP_EXPONENT
    return math.sqrt(6) * rg


def peptide_extended_reach(n_residues):
    """Length (nm) of the same peptide pulled completely straight.

    The worst case for the shielding argument: if even a fully extended
    linker is shorter than the chain's reach, the chain can cover the
    cleavage site regardless of how the backbone is arranged.
    """
    return EXTENDED_PEPTIDE_NM_PER_RESIDUE * n_residues


def cs_chain_reach(n_disaccharides):
    """End-to-end distance (nm) of a CS chain, as a worm-like chain.

    Ree^2 = 2*lp*Lc * (1 - (lp/Lc)*(1 - exp(-Lc/lp)))

    A worm-like chain is the standard model for a polymer that is neither
    floppy string nor rigid rod. `lp` (persistence length) is how far
    along the chain you have to travel before it forgets which way it was
    pointing.
    """
    lp = CS_PERSISTENCE_NM
    lc = CS_CONTOUR_PER_DISACCHARIDE_NM * n_disaccharides
    mean_square = 2 * lp * lc * (1 - (lp / lc) * (1 - math.exp(-lc / lp)))
    return math.sqrt(mean_square)


def shielding_verdict(separation_residues, n_disaccharides):
    """Can a chain anchored `separation_residues` away cover the site?

    Compares chain reach against the HARDEST case for the hypothesis --
    a fully extended peptide linker. Returns a dict, not a bare yes/no,
    because the ratio is the interesting part.
    """
    chain = cs_chain_reach(n_disaccharides)
    extended = peptide_extended_reach(separation_residues)
    coil = peptide_coil_reach(separation_residues)
    return {
        "separation_residues": separation_residues,
        "chain_reach_nm": chain,
        "linker_extended_nm": extended,
        "linker_coil_nm": coil,
        "ratio_vs_extended": chain / extended if extended else float("inf"),
        "covers_site": chain > extended,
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
                lc = rise * n
                reach = math.sqrt(
                    2 * lp * lc * (1 - (lp / lc) * (1 - math.exp(-lc / lp)))
                )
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
