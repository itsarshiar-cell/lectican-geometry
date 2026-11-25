"""How far can a CS chain reach, and how far does it need to?

Two closed-form expressions. No simulation, no sampling -- these are
formulas you could evaluate on a calculator, and that is worth saying
out loud so nobody describes this work as molecular modelling.

WARNING ON THE CONSTANTS
------------------------
The parameter values below came from background knowledge and have NOT
yet been traced to a primary source. Until they are, every number out of
this module is an order-of-magnitude argument, not a measurement. See
METHODS.md, section 5.
"""

import math

# --- parameters, all currently UNSOURCED -----------------------------
IDP_PREFACTOR = 0.19      # nm, radius-of-gyration scaling for a disordered chain
IDP_EXPONENT = 0.57       # dimensionless
CS_PERSISTENCE_NM = 4.0   # nm, stiffness of a chondroitin sulfate chain
CS_CONTOUR_PER_DISACCHARIDE_NM = 1.0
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
