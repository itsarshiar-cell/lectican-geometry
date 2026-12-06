"""Offline, deterministic checks on src/null_model.py.

The p-values here are PINNED to seed 12345. That is deliberate: a
Monte Carlo result that moves between runs cannot be asserted, and this
repository's whole test suite is offline and reproducible. If a constant,
the site definition, or the acidic threshold changes, these numbers move
and the test reports it rather than letting the baseline drift unnoticed.

The headline assertion is the uncomfortable one: brevican's d = 18 is
NOT closer than chance (p ~ 0.38). That is the pre-committed outcome
recorded in null_model's docstring and GAPS.md G13, and it is asserted
here so that nobody can later present the separation as a positioned
arrangement without this test failing first.
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "data"))

import null_model
from targets import TARGETS

PASS = []
FAIL = []


def check(label, condition, detail=""):
    (PASS if condition else FAIL).append(label)
    mark = "ok  " if condition else "FAIL"
    print(f"  [{mark}] {label}" + (f"  -- {detail}" if detail else ""))


def rows_by(rows, target, null):
    for r in rows:
        if r["target"] == target and r["null"] == null:
            return r
    return None


def observed_separations(rows):
    """d must agree with what the rest of the project reports."""
    print("\nObserved separations agree with d_profile")
    expected = {
        "brevican_human": 18,
        "versican_v1_human": 66,
        "versican_v0_human": 66,
        "versican_v2_human": 161,
    }
    for target, d in expected.items():
        r = rows_by(rows, target, "bond_position")
        check(f"{target} observed d = {d}",
              r is not None and r["observed_d"] == d,
              f"got {r['observed_d'] if r else 'no row'}")


def pinned_p_values(rows):
    """Exact p-values for seed 12345, both nulls, every tested target."""
    print("\nPinned Monte Carlo p-values (seed 12345, 10000 draws)")
    expected = {
        ("brevican_human", "bond_position"): 0.3798,
        ("brevican_human", "site_positions"): 0.4016,
        ("versican_v1_human", "bond_position"): 0.8420,
        ("versican_v1_human", "site_positions"): 0.7859,
        ("versican_v0_human", "bond_position"): 0.7865,
        ("versican_v0_human", "site_positions"): 0.7684,
        ("versican_v2_human", "bond_position"): 0.9408,
        ("versican_v2_human", "site_positions"): 0.9164,
    }
    for (target, null), p in expected.items():
        r = rows_by(rows, target, null)
        check(f"{target} / {null} p = {p}",
              r is not None and abs(r["p_empirical"] - p) < 1e-9,
              f"got {r['p_empirical'] if r else 'no row'}")


def the_headline(rows):
    """Brevican's separation is not exceptional, and both nulls agree."""
    print("\nThe pre-committed finding (GAPS.md G13)")
    b1 = rows_by(rows, "brevican_human", "bond_position")
    b2 = rows_by(rows, "brevican_human", "site_positions")
    check("brevican is NOT significant under either null",
          b1["p_empirical"] > 0.05 and b2["p_empirical"] > 0.05,
          f"p = {b1['p_empirical']} and {b2['p_empirical']}")
    check("the two independent nulls agree to within 0.05",
          abs(b1["p_empirical"] - b2["p_empirical"]) < 0.05,
          f"difference {abs(b1['p_empirical'] - b2['p_empirical']):.4f}")
    check("brevican is still closer than its own null median",
          b1["observed_d"] < b1["null_median_d"],
          f"18 vs median {b1['null_median_d']}")

    tested = [r for r in rows if r["status"] == "OK"]
    check("no target anywhere reaches p <= 0.05",
          all(r["p_empirical"] > 0.05 for r in tested),
          f"{len(tested)} tests, min p = {min(r['p_empirical'] for r in tested)}")

    print("\n  Versican runs the other way: its nearest site is FARTHER from")
    print("  the bond than random placement gives, because its GAG domain is")
    print("  densely packed with sites. Recorded so it is not mistaken for a")
    print("  weak positive.")
    for t in ("versican_v1_human", "versican_v0_human", "versican_v2_human"):
        r = rows_by(rows, t, "bond_position")
        check(f"{t} observed d exceeds the null median",
              r["observed_d"] > r["null_median_d"],
              f"{r['observed_d']} vs {r['null_median_d']}")


def refusals(rows):
    """The G7 guard applies here exactly as it does everywhere else."""
    print("\nRefusals carry over from GAPS.md G7")
    agg = [r for r in rows if r["target"] == "aggrecan_human"]
    check("aggrecan is refused, not scored",
          len(agg) == 1 and agg[0]["status"] == "NO_TEST",
          agg[0]["reason"] if agg else "no row")
    check("aggrecan's refusal names the folded-domain reason",
          agg and "flexible region" in agg[0]["reason"],
          agg[0]["reason"] if agg else "")

    v3 = [r for r in rows if r["target"] == "versican_v3_human"]
    check("versican V3 is not tested (no cleavage bond)",
          len(v3) == 1 and v3[0]["status"] == "NO_TEST",
          v3[0]["reason"] if v3 else "no row")


def nulls_stay_inside_the_region(rows):
    """The rejected null -- whole-sequence shuffling -- must stay rejected.

    Both nulls resample inside the bond's own flexible region. Asserting
    the recorded bounds equal that region is how this file notices if
    somebody widens the sampling range to the whole protein, which would
    reintroduce the domain-architecture confound.
    """
    print("\nBoth nulls resample within the flexible region only")
    for r in rows:
        if r["status"] != "OK" or r["null"] != "bond_position":
            continue
        spec = TARGETS[r["target"]]
        region = null_model.bond_region(spec)
        check(f"{r['target']} sampled over {region}",
              (r["region_lo"], r["region_hi"]) == region,
              f"recorded ({r['region_lo']}, {r['region_hi']})")


def determinism():
    """Same seed, same answer -- twice, and a different seed moves it."""
    print("\nDeterminism")
    a = null_model.build(n_draws=2000, seed=99)
    b = null_model.build(n_draws=2000, seed=99)
    check("identical seed gives identical rows", a == b)

    c = null_model.build(n_draws=2000, seed=100)
    pa = rows_by(a, "brevican_human", "bond_position")["p_empirical"]
    pc = rows_by(c, "brevican_human", "bond_position")["p_empirical"]
    check("a different seed moves the estimate but not the conclusion",
          pa != pc and pc > 0.05,
          f"seed 99 p = {pa}, seed 100 p = {pc}")


def sanity(rows):
    print("\nSanity")
    for r in rows:
        if r["status"] != "OK":
            continue
        check(f"{r['target']}/{r['null']} p in (0, 1]",
              0 < r["p_empirical"] <= 1.0)
        check(f"{r['target']}/{r['null']} count <= draws",
              0 <= r["n_at_least_as_close"] <= r["n_draws"])


def main():
    print(__doc__.strip().splitlines()[0])
    rows = null_model.build()
    observed_separations(rows)
    pinned_p_values(rows)
    the_headline(rows)
    refusals(rows)
    nulls_stay_inside_the_region(rows)
    determinism()
    sanity(rows)

    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        for f in FAIL:
            print(f"  FAILED: {f}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
