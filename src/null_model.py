"""Is the observed cut-to-site separation closer than chance?

WHY THIS EXISTS
---------------
Every geometric verdict in this repository starts from one number: `d`,
the residue separation between the cleavage bond and the nearest CS
attachment site. On brevican d = 18, which is small enough that a chain
clears even a fully extended linker four times over.

But "small" is not a measurement. Small compared to WHAT? Nothing
anywhere else in this project answers that, and until it does, d = 18 is
a number with no baseline attached. If a randomly placed cleavage bond
would land within 18 residues of an attachment site most of the time,
then the observed proximity carries no information, and any reading of
it as a positioned or selected arrangement is unsupported.

This module builds the baseline by simulation. It does NOT test whether
chains shield the bond -- nothing here measures cleavage, and proximity
never gives the sign (HYPOTHESES.md H1 vs H2). It tests one narrower
claim: that the observed separation is closer than the sequence's own
site density would produce by accident.

THE TWO NULLS, AND THE ONE THAT WAS REJECTED
--------------------------------------------
`bond_position` -- keep the real sequence and the real attachment sites,
and place the cleavage bond at a uniformly random position inside the
SAME flexible region. Asks: given how this protein actually arranges its
attachment sites, is the real protease bond unusually close to one?

`site_positions` -- keep the real bond, and redraw the same NUMBER of
attachment sites from the serines available in that region. Asks: given
that this domain carries N chain-bearing serines somewhere among its
serines, is the nearest one unusually close to the bond? This one
controls for serine distribution, which the first does not.

REJECTED: shuffling the whole sequence. Permuting residues destroys the
domain architecture along with everything else. Real lecticans
concentrate Ser-Gly motifs in the GAG-bearing central domain, so a
shuffled sequence scatters them uniformly and the test returns a tiny
p-value that proves only that the protein has domains. That is a
confound, not a result. Both nulls used here therefore resample WITHIN
the flexible region and leave the architecture intact.

WHAT COUNTS AS A RESULT
-----------------------
Pre-committed before the first run, so neither outcome can be narrated
after the fact:

  p small   -- the separation is closer than site density predicts. The
               arrangement carries information beyond "chains are dense
               here", and a selection argument becomes available.
  p large   -- the separation is unremarkable. The proximity is
               STRUCTURAL: a consequence of attachment-site density in
               the GAG domain, not a feature of the bond's position.
               This does not touch the reach calculation, which is a
               claim about physical distance and stands either way. It
               removes exactly one thing: any claim that the spacing is
               specially positioned.

The second outcome is not a negative result. A generic geometry means
chain proximity is the EXPECTED condition for lecticans rather than a
quirk of brevican, which widens the mechanism's scope rather than
narrowing it. See GAPS.md G13.

Targets whose cleavage bond and attachment sites lie in different
flexible regions are refused here exactly as they are everywhere else in
this project (GAPS.md G7): there is no meaningful separation to test.
"""

import os
import random
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "data"))

from sequence_tools import read_fasta
from find_sites import find_candidates, strong_candidates, in_region
from targets import TARGETS

# Monte Carlo settings. The seed is fixed because every test in this
# repository is offline and deterministic, and a p-value that moves
# between runs cannot be asserted.
N_DRAWS = 10000
SEED = 12345

# Same acidic threshold d_profile.py uses, so "the sites" means the same
# set of positions in both modules.
MIN_ACIDIC = 2


def bond_region(spec):
    """The flexible region containing the cleavage bond, or None."""
    cut = spec.get("cleavage")
    flex = spec.get("flexible_regions")
    if not cut or not flex:
        return None
    for lo, hi in flex:
        if lo <= cut[0] <= hi:
            return (lo, hi)
    return None


def observed_sites(spec, seq, region):
    """Curated + predicted attachment sites inside `region`.

    Matches d_profile.py's definition of a site, then keeps only those
    sharing the bond's flexible region -- a site on the far side of a
    folded domain has no separation worth testing (GAPS.md G7).
    """
    lo, hi = region
    curated = set(spec.get("curated_cs_sites") or [])
    predicted = {
        c["pos"]
        for c in strong_candidates(
            in_region(find_candidates(seq), spec.get("central_domain")), MIN_ACIDIC
        )
    }
    return sorted(p for p in (curated | predicted) if lo <= p <= hi)


def _nearest(sites, pos):
    return min(abs(s - pos) for s in sites)


def _summarise_draws(draws, observed, n_draws):
    """One-sided Monte Carlo p-value for 'closer than chance'.

    Uses the (count + 1) / (n + 1) estimator, which is the standard
    conservative form for a simulated test: it cannot report p = 0 from a
    finite number of draws, which would overstate what 10,000 samples can
    establish.
    """
    at_least_as_close = sum(1 for d in draws if d <= observed)
    return {
        "observed_d": observed,
        "n_draws": n_draws,
        "n_at_least_as_close": at_least_as_close,
        "p_empirical": round((at_least_as_close + 1) / (n_draws + 1), 4),
        "null_median_d": round(statistics.median(draws), 1),
        "null_mean_d": round(statistics.fmean(draws), 1),
        "null_p05_d": sorted(draws)[int(0.05 * len(draws))],
        "direction": (
            "closer than null median" if observed < statistics.median(draws)
            else "farther than null median"
        ),
    }


def draws_bond_position(sites, region, n_draws=N_DRAWS, seed=SEED):
    """The raw draws behind `null_bond_position`.

    Split out so a figure can show the distribution the p-value is
    computed from, without a second copy of the sampling logic drifting
    away from this one. Same seed, same draws.
    """
    rng = random.Random(seed)
    lo, hi = region
    return [_nearest(sites, rng.randint(lo, hi)) for _ in range(n_draws)]


def null_bond_position(sites, region, observed, n_draws=N_DRAWS, seed=SEED):
    """Randomise the cleavage bond within its own flexible region."""
    draws = draws_bond_position(sites, region, n_draws, seed)
    return _summarise_draws(draws, observed, n_draws)


def draws_site_positions(seq, sites, region, bond_p1,
                         n_draws=N_DRAWS, seed=SEED):
    """The raw draws behind `null_site_positions`. See `draws_bond_position`."""
    lo, hi = region
    eligible = [i + 1 for i in range(lo - 1, min(hi, len(seq))) if seq[i] == "S"]
    k = len(sites)
    if len(eligible) < k:
        return None
    rng = random.Random(seed)
    return [_nearest(rng.sample(eligible, k), bond_p1) for _ in range(n_draws)]


def null_site_positions(seq, sites, region, bond_p1, observed,
                        n_draws=N_DRAWS, seed=SEED):
    """Redraw the same number of attachment sites from serines in the region.

    Eligible positions are every serine in the region, so the null
    inherits the real serine distribution instead of assuming chains can
    attach anywhere.
    """
    draws = draws_site_positions(seq, sites, region, bond_p1, n_draws, seed)
    if draws is None:
        return None
    lo, hi = region
    eligible = [i + 1 for i in range(lo - 1, min(hi, len(seq))) if seq[i] == "S"]
    out = _summarise_draws(draws, observed, n_draws)
    out["n_eligible_serines"] = len(eligible)
    return out


def analyse_target(key, spec, n_draws=N_DRAWS, seed=SEED):
    """Rows for one target: one per null, or one refusal row."""
    region = bond_region(spec)
    if region is None or not spec.get("fasta"):
        return [{
            "target": key, "null": "", "status": "NO_TEST",
            "reason": ("no cleavage bond in any flexible region"
                       if spec.get("fasta") else "no sequence"),
            "n_sites": "", "region_lo": "", "region_hi": "",
            "observed_d": "", "null_median_d": "", "null_mean_d": "",
            "null_p05_d": "", "p_empirical": "", "n_draws": "",
            "n_at_least_as_close": "", "direction": "",
        }]

    _header, seq = read_fasta(os.path.join(ROOT, spec["fasta"]))
    sites = observed_sites(spec, seq, region)
    if not sites:
        return [{
            "target": key, "null": "", "status": "NO_TEST",
            "reason": "no attachment site shares the bond's flexible region",
            "n_sites": 0, "region_lo": region[0], "region_hi": region[1],
            "observed_d": "", "null_median_d": "", "null_mean_d": "",
            "null_p05_d": "", "p_empirical": "", "n_draws": "",
            "n_at_least_as_close": "", "direction": "",
        }]

    bond_p1 = spec["cleavage"][0]
    observed = _nearest(sites, bond_p1)

    results = [
        ("bond_position", null_bond_position(sites, region, observed, n_draws, seed)),
        ("site_positions", null_site_positions(
            seq, sites, region, bond_p1, observed, n_draws, seed)),
    ]

    rows = []
    for name, res in results:
        if res is None:
            continue
        rows.append({
            "target": key, "null": name, "status": "OK", "reason": "",
            "n_sites": len(sites),
            "region_lo": region[0], "region_hi": region[1],
            "observed_d": res["observed_d"],
            "null_median_d": res["null_median_d"],
            "null_mean_d": res["null_mean_d"],
            "null_p05_d": res["null_p05_d"],
            "p_empirical": res["p_empirical"],
            "n_draws": res["n_draws"],
            "n_at_least_as_close": res["n_at_least_as_close"],
            "direction": res["direction"],
        })
    return rows


def build(n_draws=N_DRAWS, seed=SEED):
    rows = []
    for key, spec in TARGETS.items():
        rows.extend(analyse_target(key, spec, n_draws, seed))
    return rows


def main():
    import csv
    rows = build()
    out = os.path.join(ROOT, "results", "null_model.csv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    tested = [r for r in rows if r["status"] == "OK"]
    print(f"{N_DRAWS} draws per null, seed {SEED}\n")
    print(f"{'target':<20}{'null':<16}{'sites':>6}{'obs d':>7}"
          f"{'null med':>10}{'p':>8}")
    for r in rows:
        if r["status"] != "OK":
            print(f"{r['target']:<20}{'NO TEST':<16}{'':>6}{'':>7}{'':>10}{'':>8}"
                  f"   {r['reason']}")
            continue
        print(f"{r['target']:<20}{r['null']:<16}{r['n_sites']:>6}"
              f"{r['observed_d']:>7}{r['null_median_d']:>10}"
              f"{r['p_empirical']:>8}")

    print()
    closer = [r for r in tested if r["p_empirical"] <= 0.05]
    print(f"  {len(closer)} of {len(tested)} tests reach p <= 0.05.")
    if not closer:
        print("  No substrate's separation is closer than its own site density")
        print("  predicts. Per the pre-committed reading in this module's")
        print("  docstring, the proximity is STRUCTURAL, not positioned: it")
        print("  follows from attachment-site density in the GAG domain.")
        print()
        print("  This leaves the reach calculation untouched -- that is a claim")
        print("  about physical distance, and it stands either way. What it")
        print("  removes is any claim that the spacing is specially arranged.")
    print(f"\nwrote {os.path.relpath(out, ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
