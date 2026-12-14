"""Regression tests for the occupancy/coverage model.

*** The model under test is UNVERIFIED. These tests check that it is
internally consistent and that its qualitative claims survive its own
parameter sweeps. They cannot check it against reality -- nothing in
`coverage.py` is measured. ***

Covers:
  1. blocked_fraction is in [0,1], rises with chain count and with probe
     radius, and is zero at zero chains.
  2. The brevican result is SMALL across the whole probe sweep, and the
     aggrecan result is not -- the chain-count scaling that is the
     module's one qualitative claim.
  3. The extended/coil linker distinction barely moves the answer,
     because the chain reach dwarfs both. This matters: it is the
     distinction `reach.py`'s verdicts hinge on, and it is nearly
     irrelevant here.

    python3 tests/test_coverage.py
"""

import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

import coverage as cov

L_EXTENDED_NM = 6.30
L_COIL_NM = 2.17


def test_monotonic_and_bounded():
    assert cov.blocked_fraction(0, 1.0, L_EXTENDED_NM) == 0.0
    prev = -1.0
    for n in (1, 3, 7, 20, 120):
        v = cov.blocked_fraction(n, 1.0, L_EXTENDED_NM)
        assert 0.0 <= v <= 1.0, "out of range at n=%d: %g" % (n, v)
        assert v > prev, "not increasing in chain count at n=%d" % n
        prev = v
    prev = -1.0
    for a in cov.PROBE_RADIUS_SWEEP_NM:
        v = cov.blocked_fraction(3, a, L_EXTENDED_NM)
        assert v > prev, "not increasing in probe radius at a=%g" % a
        prev = v
    print("  1. bounded in [0,1], increasing in chain count and probe radius")


def test_per_chain_distances_and_aggrecan_refusal():
    """2. The corrected calculation, and the refusal that the old one missed.

    The single-distance form multiplied one gap by a chain count, which
    for aggrecan produced a number this repository elsewhere refuses to
    produce at all (G7). The per-chain form must refuse instead.
    """
    import os, sys
    sys.path.insert(0, os.path.join(ROOT, "data"))
    sys.path.insert(0, ROOT)
    from sequence_tools import read_fasta
    from find_sites import find_candidates, strong_candidates
    from data.targets import TARGETS

    def sites(spec, seq):
        c = strong_candidates(find_candidates(seq), min_acidic=2)
        lo, hi = spec.get("central_domain", (1, len(seq)))
        return sorted(x["pos"] for x in c if lo <= x["pos"] <= hi)

    # brevican: four sites, and they are NOT all at the same distance
    brev = TARGETS["brevican_human"]
    _h, seq = read_fasta(os.path.join(ROOT, brev["fasta"]))
    pos = sites(brev, seq)
    gaps = sorted(abs(p - brev["cleavage"][0]) for p in pos)
    assert gaps == [18, 175, 187, 215], gaps
    assert len(set(gaps)) > 1, "the bug this test exists for: gaps are not all equal"

    vals = []
    for a in cov.PROBE_RADIUS_SWEEP_NM:
        res = cov.coverage_for_target(brev, pos, a)
        assert res["verdict"] == "computed", res
        assert len(res["sites_used"]) == 4 and not res["excluded"]
        vals.append(res["blocked_fraction"])
    assert max(vals) < 0.20, "brevican blocking not small: %r" % vals
    assert vals == sorted(vals), "not increasing in probe radius"

    # aggrecan: must REFUSE, not return a number
    aggr = TARGETS["aggrecan_human"]
    _h2, seq2 = read_fasta(os.path.join(ROOT, aggr["fasta"]))
    res = cov.coverage_for_target(aggr, sites(aggr, seq2), 1.0)
    assert res["verdict"] == "no verdict", (
        "aggrecan returned a number; the single-distance bug is back"
    )
    assert "folded domain" in res["reason"]

    print("  2. brevican gaps %r -> blocked %.4f-%.4f; aggrecan correctly refused"
          % (gaps, min(vals), max(vals)))


def test_linker_bound_barely_matters():
    """3. Extended vs coil moves this far less than it moves reach.py."""
    worst = 0.0
    for n in (1, 3, 7, 20, 120):
        for a in cov.PROBE_RADIUS_SWEEP_NM:
            e = cov.blocked_fraction(n, a, L_EXTENDED_NM)
            c = cov.blocked_fraction(n, a, L_COIL_NM)
            if c > 0:
                worst = max(worst, abs(e - c) / c)
    assert worst < 0.15, "linker bound matters more than expected: %.1f%%" % (100 * worst)
    print("  3. extended vs coil linker changes blocking by at most %.1f%%" % (100 * worst))


if __name__ == "__main__":
    print("coverage (UNVERIFIED model)")
    test_monotonic_and_bounded()
    test_per_chain_distances_and_aggrecan_refusal()
    test_linker_bound_barely_matters()
    print("all passed")
