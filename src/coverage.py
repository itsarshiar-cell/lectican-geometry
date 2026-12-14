"""How much of the time is the cleavage bond actually blocked?

*** UNVERIFIED. EVERY NUMBER THIS MODULE PRODUCES IS PROVISIONAL. ***

`reach.py` answers a yes/no question: can a chain anchored `d` residues
away reach the bond? For brevican the answer is yes, 4.0x over. This
module asks the question that follows and that the repo has never asked:

    given that it CAN reach, what fraction of the time does it?

That distinction is the whole content of H1. Shielding is not "a chain
is nearby" -- it is "a chain is in the way when ADAMTS-4 tries". A
tethered chain explores a large volume, and the bond is one small region
inside it, so reaching and occupying are very different quantities.

THE MODEL, AND IT IS CRUDE
--------------------------
A Gaussian segment cloud. The chain is treated as an ideal tethered
polymer whose segment density around its anchor is

    rho(L) = N_seg * (3 / (2*pi*R^2))^(3/2) * exp(-3*L^2 / (2*R^2))

with `R` the RMS end-to-end reach already computed by `reach.cs_chain_reach`
and `L` the anchor-to-bond distance already computed by the linker
models. Segments per cubic nanometre.

The bond is blocked when a segment occupies a probe volume at the bond.
Treating chains as independent and occupancy as Poisson:

    blocked(n) = 1 - exp(-n * rho(L) * v_probe)

WHAT IS WRONG WITH IT, STATED BEFORE ANY RESULT
-----------------------------------------------
  1. Ideal chain. No excluded volume, no electrostatics. CS is a dense
     polyanion, so self-avoidance and charge both push segments away
     from the anchor -- this is the largest unquantified error and its
     sign is not obvious.
  2. Gaussian density is wrong near the tether. Real tethered chains are
     depleted at the attachment surface. The bond sits close to the
     anchor, which is exactly where the Gaussian form is least reliable.
  3. Instantaneous occupancy, not kinetic blocking. A real protease
     needs a productive encounter lasting some finite time. If that time
     is long compared with chain relaxation, the relevant quantity is
     not instantaneous occupancy and this module underestimates
     blocking, possibly by a lot.
  4. The probe radius is UNSOURCED. No measured dimension for ADAMTS-4's
     catalytic cleft was found, so it is swept, never fixed.
  5. Chains treated as independent. At aggrecan's chain density that is
     plainly false.

None of this is fixable without the structural work the README rules
out. The module exists because the SHAPE of blocked(n) is what module 3
needs for H1, and a crude shape swept over its unknowns is worth more
than no shape at all -- provided nobody quotes a single value from it.
"""

import math

import reach

# --- UNSOURCED sweep parameters --------------------------------------
# Radius of the clear patch ADAMTS-4's catalytic face is assumed to
# need, in nm. NOT MEASURED. No catalytic-cleft dimension for ADAMTS-4
# was found in the sources read (see STRUCTURE.md 1, GAPS.md G9). The
# range below spans "a single sugar" to "a small domain face" and is a
# guess at the right order of magnitude, nothing more.
PROBE_RADIUS_SWEEP_NM = (0.5, 1.0, 1.5, 2.0)

# Chain counts per molecule, from the literature inventory in
# HYPOTHESES.md / README. Brevican is reported at 1-3 chains when
# glycanated; the others are nominal site counts, not measured
# occupancies, and occupancy is unknown for all of them (G4).
CHAIN_COUNTS = {"brevican": 3, "neurocan": 7, "versican_v1": 20, "aggrecan": 120}

# Disaccharides per chain. 44 is the value `reach.py` uses for the
# brevican reach result; applied to the others here for want of anything
# better, which is itself an assumption worth distrusting.
DISACCHARIDES_PER_CHAIN = 44

# Chain size is swept too, and this was a real omission until
# 2026-12-14. METHODS.md 5 calls chain size "the weakest input" and gives
# the honest range as 20-60 disaccharides, yet only the probe radius --
# the parameter this module INVENTED -- was being swept, while the
# acknowledged-weakest sourced input sat fixed at its mid value. Across
# this range the blocked fraction moves about 2.6-fold, which is the
# same order as the probe sweep's effect. Reporting one sweep without
# the other understated the uncertainty.
DISACCHARIDE_SWEEP = (20, 30, 44, 60)
# ---------------------------------------------------------------------


def segment_density(anchor_to_bond_nm, n_disaccharides=DISACCHARIDES_PER_CHAIN,
                    persistence_nm=None, contour_per_disaccharide_nm=None):
    """Segments per nm^3 at distance `anchor_to_bond_nm` from the anchor.

    Gaussian tethered-chain density. See the module docstring for the
    five reasons this is approximate.
    """
    r = reach.cs_chain_reach(
        n_disaccharides,
        persistence_nm=persistence_nm,
        contour_per_disaccharide_nm=contour_per_disaccharide_nm,
    )
    if r <= 0:
        return 0.0
    pref = (3.0 / (2.0 * math.pi * r * r)) ** 1.5
    return n_disaccharides * pref * math.exp(-3.0 * anchor_to_bond_nm ** 2 / (2.0 * r * r))


def blocked_fraction(n_chains, probe_radius_nm, anchor_to_bond_nm,
                     n_disaccharides=DISACCHARIDES_PER_CHAIN):
    """Fraction of the time the bond is occluded, under the Poisson model.

    UNVERIFIED. Do not quote a single value; quote the shape across the
    probe sweep.
    """
    v_probe = (4.0 / 3.0) * math.pi * probe_radius_nm ** 3
    rho = segment_density(anchor_to_bond_nm, n_disaccharides)
    return 1.0 - math.exp(-n_chains * rho * v_probe)


def coverage_table(anchor_to_bond_nm, counts=None, probes=PROBE_RADIUS_SWEEP_NM):
    """blocked_fraction over (chain count) x (probe radius).

    Returns {count: {probe_radius: blocked_fraction}}.
    """
    counts = counts or sorted(set(CHAIN_COUNTS.values()) | {1})
    return {n: {a: blocked_fraction(n, a, anchor_to_bond_nm) for a in probes}
            for n in counts}


def h1_strength_estimate(distances_nm, probe_radius_nm,
                         n_disaccharides=DISACCHARIDES_PER_CHAIN):
    """The `s` that `kinetics.coupling` would take for H1, from geometry.

    `kinetics` treats H1 as f = 1 - s*g, with `s` bounded above by SITE
    occupancy -- the fraction of molecules carrying a chain at all (G4).
    This supplies the OTHER bound, STERIC OCCLUSION: how much of the time
    a chain that is present sits on the bond. Both are needed and neither
    is measured.

    **Signature changed 2026-12-14.** It previously took a single
    `anchor_to_bond_nm` and a chain count and called `blocked_fraction`,
    the superseded single-distance form -- so it placed brevican's chains
    at gaps 175, 187 and 215 as though all four sat at 18, and
    overstated `s`. It now takes one distance per chain, like
    `blocked_fraction_per_chain`. Build the list with
    `residue_gaps_to_nm`, or take it from `coverage_for_target`.

    The bound is often written `s <= min(occupancy, steric)`. That is
    valid but loose: a chain that is absent and a chain that is elsewhere
    are independent failures, so the PRODUCT is the tighter combination.
    `min` is kept because neither factor is measured and the looser
    bound cannot be wrong in the unsafe direction.

    UNVERIFIED, and inherits every weakness in the module docstring.
    """
    return blocked_fraction_per_chain(distances_nm, probe_radius_nm,
                                      n_disaccharides)


# =====================================================================
# PER-CHAIN DISTANCES -- the corrected calculation (2026-12-13)
# =====================================================================
# The functions above take ONE anchor-to-bond distance and multiply by a
# chain count, which assumes every chain is the same distance from the
# bond. That is false, and badly so: brevican's four candidate sites sit
# at residue gaps of 18, 175, 187 and 215, and aggrecan's are hundreds
# of residues away across a folded domain. The single-distance form
# overstates blocking by treating distant chains as if they were the
# near one.
#
# It is kept, not deleted, because the earlier result tables used it and
# the history should stay legible. `h1_strength_estimate` used it too
# until 2026-12-14, which meant the bound fed to `kinetics` was computed
# the superseded way long after the rest of the module was corrected;
# see that function. Everything new should use `coverage_for_target`.

def blocked_fraction_per_chain(distances_nm, probe_radius_nm,
                               n_disaccharides=DISACCHARIDES_PER_CHAIN):
    """Occlusion from chains at their OWN distances from the bond.

    `distances_nm` is one anchor-to-bond distance per chain. Each chain
    contributes its own segment density at its own distance; the
    densities add, and occupancy is Poisson over the total:

        blocked = 1 - exp(-v_probe * sum_i rho(L_i))

    Still inherits every weakness in the module docstring -- ideal
    chain, Gaussian density, instantaneous occupancy, unsourced probe
    radius. What it fixes is only the distance bookkeeping.
    """
    v_probe = (4.0 / 3.0) * math.pi * probe_radius_nm ** 3
    rho_total = sum(segment_density(L, n_disaccharides) for L in distances_nm)
    return 1.0 - math.exp(-rho_total * v_probe)


def sweep_two_unknowns(distances_nm, probes=PROBE_RADIUS_SWEEP_NM,
                       sizes=DISACCHARIDE_SWEEP):
    """Blocked fraction over (probe radius) x (chain size).

    The honest presentation of this module's result: a 2-D range, not a
    1-D one. Both axes are unknowns of comparable weight -- the probe
    radius is unsourced and invented here, chain size is sourced but is
    METHODS.md 5's "weakest input" -- and quoting a sweep over one while
    fixing the other understates how little is pinned down.

    Returns {n_disaccharides: {probe_radius: blocked_fraction}}.
    """
    return {n: {a: blocked_fraction_per_chain(distances_nm, a, n)
                for a in probes}
            for n in sizes}


def sweep_bounds(distances_nm, probes=PROBE_RADIUS_SWEEP_NM,
                 sizes=DISACCHARIDE_SWEEP):
    """(min, max) blocked fraction across both sweeps. The quotable range."""
    grid = sweep_two_unknowns(distances_nm, probes, sizes)
    vals = [v for row in grid.values() for v in row.values()]
    return min(vals), max(vals)


def residue_gaps_to_nm(gaps, linker="coil"):
    """Convert residue separations to spatial anchor-to-bond distances.

    `coil` uses the worm-like chain estimate, `extended` the fully
    straight bound. Coil is the default because `reach.py`'s own
    `extended_bound_is_informative` shows the straight bound stops being
    a useful comparison past short separations, and most per-chain gaps
    here are long.
    """
    if linker == "extended":
        return [reach.peptide_extended_reach(g) for g in gaps]
    if linker == "coil":
        return [reach.peptide_coil_reach(g) for g in gaps]
    raise ValueError("linker must be 'coil' or 'extended', got %r" % (linker,))


def coverage_for_target(spec, candidate_positions, probe_radius_nm,
                        linker="coil", n_disaccharides=DISACCHARIDES_PER_CHAIN):
    """Blocked fraction for one target, using each site's own distance.

    `spec` is a TARGETS entry; `candidate_positions` the attachment-site
    positions to count. Sites in a DIFFERENT flexible region from the
    cleavage bond are excluded and reported, because a worm-like chain
    cannot describe a path through a folded domain -- the same refusal
    `d_profile.py` makes (GAPS.md G7). If no site shares the bond's
    region, the function REFUSES rather than returning a number, which
    is what the single-distance form failed to do for aggrecan.

    Returns a dict with the verdict, the per-site breakdown, and the
    sites that were excluded.
    """
    cut = spec.get("cleavage")
    if not cut:
        return {"verdict": "no verdict", "reason": "no cleavage bond for this target"}
    bond = cut[0]
    flex = spec.get("flexible_regions")

    def region_of(pos):
        if flex is None:
            return "unknown"
        for i, (lo, hi) in enumerate(flex):
            if lo <= pos <= hi:
                return i
        return None

    bond_region = region_of(bond)
    same, excluded = [], []
    for pos in candidate_positions:
        if region_of(pos) == bond_region and bond_region is not None:
            same.append(pos)
        else:
            excluded.append(pos)

    if not same:
        return {
            "verdict": "no verdict",
            "reason": ("no attachment site shares the bond's flexible region; "
                       "a worm-like chain cannot cross a folded domain (G7)"),
            "excluded": excluded,
        }

    gaps = [abs(p - bond) for p in same]
    distances = residue_gaps_to_nm(gaps, linker=linker)
    per_site = [
        {"pos": p, "gap_residues": g, "distance_nm": round(d, 3),
         "blocked_alone": blocked_fraction_per_chain([d], probe_radius_nm, n_disaccharides)}
        for p, g, d in zip(same, gaps, distances)
    ]
    return {
        "verdict": "computed",
        "status": "UNVERIFIED -- see module docstring",
        "bond": bond,
        "linker": linker,
        "probe_radius_nm": probe_radius_nm,
        "sites_used": same,
        "excluded": excluded,
        "blocked_fraction": blocked_fraction_per_chain(distances, probe_radius_nm, n_disaccharides),
        "per_site": per_site,
    }
