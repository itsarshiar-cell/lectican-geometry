"""Regression tests for the two-enzyme kinetic model.

`src/kinetics.py` adds the time axis that `reach.py` lacks. Nothing in
it is measured, so these tests cannot check it against reality. What
they can check is that it is internally correct and that the conclusions
drawn from it are the ones that survive the unknown parameters.

Covers:
  1. The three closed forms match RK4 integration, for every hypothesis,
     every r in R_SWEEP and several coupling strengths.
  2. The H0 nesting: at strength 0, H1 and H2 reduce to H0 exactly.
  3. The clearance ceiling 1 - exp(-r) is approached under H2 at a = 1,
     and is NOT a cap for a < 1.
  4. The interval signature stays flat / rising / falling across every
     r in R_SWEEP. If two hypotheses ever share a label the experiment
     cannot discriminate at that r, and this suite fails loudly.
  5. Arm 5 equals arm 3 under all three hypotheses -- the design finding
     recorded in `arm5_is_informative`.
  6. The arm ordering predicted for H1 and H2 runs in opposite
     directions, and H0 is flat across arms.

All offline, deterministic, no dependencies.

    python3 tests/test_kinetics.py
"""

import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

import kinetics as kin


def test_closed_forms_match_integration():
    """1. Closed form vs RK4, over the whole sweep."""
    worst = 0.0
    worst_at = None
    for h in kin.HYPOTHESES:
        for r in kin.R_SWEEP:
            for strength in (0.0, 0.25, 0.5, 1.0):
                for tau in (0.5, 1.0, 3.0, 8.0):
                    closed = kin.core_remaining_closed(tau, r=r, hypothesis=h, strength=strength)
                    num = kin.simulate(tau, r=r, hypothesis=h, strength=strength,
                                       tau_chabc=0.0, tau_adamts=0.0)["p"]
                    err = abs(closed - num)
                    if err > worst:
                        worst, worst_at = err, (h, r, strength, tau)
    assert worst < 1e-8, "closed form and RK4 disagree by %g at %r" % (worst, worst_at)
    print("  1. closed forms match RK4, worst error %.2e at %r" % (worst, worst_at))


def test_h0_nesting():
    """2. strength = 0 collapses H1 and H2 onto H0."""
    for r in kin.R_SWEEP:
        for tau in (1.0, 5.0):
            base = kin.core_remaining_closed(tau, r=r, hypothesis="H0")
            for h in ("H1", "H2"):
                got = kin.core_remaining_closed(tau, r=r, hypothesis=h, strength=0.0)
                assert abs(got - base) < 1e-12, "%s at strength 0 is not H0" % h
    print("  2. H1 and H2 nest onto H0 at strength 0")


def test_clearance_ceiling():
    """3. The ceiling binds at a = 1 and not below it."""
    for r in kin.R_SWEEP:
        ceiling = kin.clearance_ceiling(r)
        # at a = 1, long incubation approaches the ceiling from below
        late = kin.simulate(60.0, r=r, hypothesis="H2", strength=1.0,
                            tau_chabc=0.0, tau_adamts=0.0)["cleared"]
        assert late <= ceiling + 1e-9, "H2 exceeded its own ceiling at r=%g" % r
        assert ceiling - late < 1e-6, "H2 did not approach the ceiling at r=%g" % r
        # at a < 1 there is no cap: clearance passes the ceiling
        partial = kin.simulate(60.0, r=r, hypothesis="H2", strength=0.5,
                               tau_chabc=0.0, tau_adamts=0.0)["cleared"]
        assert partial > ceiling, "a<1 should not be capped (r=%g)" % r
    print("  3. ceiling 1-exp(-r) binds at a=1 only; r=1 gives %.4f" % kin.clearance_ceiling(1.0))


def test_interval_signature_is_distinct():
    """4. flat / rising / falling, at every r."""
    for r in kin.R_SWEEP:
        sig = kin.signature(r=r, strength=1.0)
        assert sig["H0"] == "flat", "H0 not flat at r=%g: %r" % (r, sig)
        assert sig["H1"] == "rising", "H1 not rising at r=%g: %r" % (r, sig)
        assert sig["H2"] == "falling", "H2 not falling at r=%g: %r" % (r, sig)
        assert len(set(sig.values())) == 3, "signatures collapsed at r=%g: %r" % (r, sig)
    print("  4. signatures stay distinct across r in %r" % (kin.R_SWEEP,))


def test_arm5_equals_arm3():
    """5. Arm 5 is arm 3 with extra steps, under every hypothesis."""
    for r in kin.R_SWEEP:
        diffs = kin.arm5_is_informative(r=r, strength=1.0)
        for h, d in diffs.items():
            assert d < 1e-9, "arm5 != arm3 for %s at r=%g (diff %g)" % (h, r, d)
    print("  5. arm 5 == arm 3 for H0, H1 and H2 -- it tests the wash, not the mechanism")


def test_arm_ordering_opposes():
    """6. H1 and H2 order the arms in opposite directions."""
    for r in kin.R_SWEEP:
        arms = kin.arm_predictions(r=r, strength=1.0, gap=2.0)
        h0, h1, h2 = arms["H0"], arms["H1"], arms["H2"]
        assert abs(h0[4] - h0[3]) < 1e-9 and abs(h0[6] - h0[3]) < 1e-9, \
            "H0 arms differ at r=%g" % r
        assert h1[4] > h1[6] > h1[3], "H1 ordering wrong at r=%g: %r" % (r, h1)
        assert h2[4] < h2[6] < h2[3], "H2 ordering wrong at r=%g: %r" % (r, h2)
    print("  6. H1 gives arm4 > arm6 > arm3; H2 gives arm4 < arm6 < arm3; H0 flat")


if __name__ == "__main__":
    print("two-enzyme kinetics")
    test_closed_forms_match_integration()
    test_h0_nesting()
    test_clearance_ceiling()
    test_interval_signature_is_distinct()
    test_arm5_equals_arm3()
    test_arm_ordering_opposes()
    print("all passed")
