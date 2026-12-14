"""What H0, H1 and H2 predict once the enzymes are given in an order.

The geometry in `reach.py` is static: it asks whether a chain can span a
distance. It cannot say what happens when two enzymes act on the same
molecule over time, which is the question the pre-registered panel
actually puts to a bench (PREREGISTRATION.md, HYPOTHESES.md "The
experiment that discriminates H0 / H1 / H2"). This module adds the
missing time axis, and nothing else.

It is deliberately the smallest model that can distinguish the three
hypotheses. Two state variables, one coupling term, no spatial
dimension, no diffusion. HT-d (transport) is NOT modelled here and this
module must not be read as bearing on it.

WHAT IS BEING MODELLED
----------------------
    g  fraction of CS chain material remaining on the substrate
       (1 = natively glycanated, 0 = stripped to the ChABC stub)
    p  fraction of core protein still uncut at the canonical bond
       (1 = intact, 0 = every molecule cleaved)

    dg/dt = -k1 * E_C(t) * g
    dp/dt = -k2 * E_A(t) * f(g) * p

`f(g)` is the whole argument. It is the multiplier on ADAMTS-4's
cleavage rate as a function of how much chain is left, and the three
hypotheses are three forms of it:

    H0  f = 1                  chains irrelevant; order cannot matter
    H1  f = 1 - s*g            chains obstruct; stripping helps     <- demoted, see HYPOTHESES.md
    H2  f = (1 - a) + a*g      chains required; stripping hurts

Both H1 and H2 nest H0 at parameter zero, so the hypotheses are a
one-parameter family rather than three disconnected stories. That is the
point of writing them this way:

  * `s` is shielding strength. It is NOT a pure mechanism parameter --
    it is bounded above by site occupancy, because a molecule carrying
    no chain at Ser418 cannot be shielded. HYPOTHESES.md "Occupancy"
    calls occupancy the ceiling on H1 and the single most valuable
    unknown; here it enters as a ceiling on `s`. Sweeping `s` is the
    same move that file already commits to: treat the unknown as an
    axis.
  * `a` is ADAMTS-4's dependence on chains, the H2 analogue.

NON-DIMENSIONALISATION
----------------------
Time is carried as tau = k1 * t, so the only rate quantity the model
needs is the RATIO

    r = k2 / k1     (core cleavage rate / chain removal rate)

No absolute rate constant appears anywhere in this module. That is not
tidiness -- it is the only reason the module is honest. Neither k1 nor
k2 is known for this system in tissue, so any result quoted at a single
absolute rate would be a result about an invented number. Everything
here is either closed-form in `r` or swept over it.

ON THE CONSTANTS
----------------
Unlike `reach.py`, this module has NO sourced constants, because the
quantities it would need have not been measured for this pair of
enzymes on this substrate. Defaults below are placeholders for sweeping,
flagged as such, and `METHODS.md` deliberately does not record them as
parameters. If any single value here ever gets quoted as a result,
something has gone wrong. The claims this module can support are claims
about SHAPE -- flat versus rising versus falling -- which survive across
the whole plausible range of `r` and are checked to do so in
`tests/test_kinetics.py`.
"""

import math

# --- placeholders, NOT sourced constants -----------------------------
# Every value in this block is a sweep default, not a measurement.
# Named so that a reader cannot mistake one for a parameter of the
# system. See the module docstring.
R_DEFAULT = 1.0              # k2/k1; swept over R_SWEEP everywhere it matters
R_SWEEP = (0.25, 0.5, 1.0, 2.0, 4.0)

# Enzyme activity decay, in units of k1. ChABC is reported to retain
# roughly a third of its activity over 14 days in CNS tissue, which is a
# half-life near 9 days -- but that is an IN VIVO figure for a different
# preparation, and converting it into these units needs k1, which is
# unknown. It is therefore NOT used as a default. Zero decay is the
# default because it is the assumption-free case.
LAMBDA_C_DEFAULT = 0.0       # ChABC activity decay / k1
LAMBDA_A_DEFAULT = 0.0       # ADAMTS-4 activity decay / k1

# Incubation with the second enzyme, in units of 1/k1. Held FIXED across
# arms -- see `arm_predictions` for why that is load-bearing.
T_OBSERVE_DEFAULT = 3.0
# ---------------------------------------------------------------------

HYPOTHESES = ("H0", "H1", "H2")


# --- the coupling function -------------------------------------------

def coupling(g, hypothesis, strength=1.0):
    """Multiplier on the ADAMTS-4 cleavage rate, given chain fraction `g`.

    `strength` is `s` for H1 and `a` for H2; it is ignored for H0. At
    strength 0 all three forms collapse to H0, which is what makes the
    family nested and the comparison meaningful.

    Returns a value in [0, 1]. Note the extremes are extreme on purpose:
    H1 at s=1 says a fully glycanated molecule cannot be cut at all, and
    H2 at a=1 says a fully stripped one cannot be cut at all. Neither is
    likely literally true; they are the ends of the axis.
    """
    if hypothesis == "H0":
        return 1.0
    if hypothesis == "H1":
        return 1.0 - strength * g
    if hypothesis == "H2":
        return (1.0 - strength) + strength * g
    raise ValueError("hypothesis must be one of %r, got %r" % (HYPOTHESES, hypothesis))


# --- closed forms ----------------------------------------------------
# Valid only for the simple case: ChABC present from tau=0, ADAMTS-4
# present from tau=0, no wash, no enzyme decay. They exist to check the
# integrator in `tests/test_kinetics.py`, and because a closed form is
# worth more than a simulation when you can have one.

def chain_fraction_closed(tau):
    """g(tau) with ChABC acting from tau = 0 and not decaying."""
    return math.exp(-tau)


def core_remaining_closed(tau, r=R_DEFAULT, hypothesis="H0", strength=1.0):
    """p(tau) in closed form, for the simultaneous no-wash no-decay case.

        H0   p = exp(-r*tau)
        H1   p = exp(-r*(tau - s*(1 - e^-tau)))
        H2   p = exp(-r*((1-a)*tau + a*(1 - e^-tau)))

    Each is the integral of dp/dt = -r*f(g)*p with g = e^-tau, done by
    hand. `tests/test_kinetics.py` checks all three against RK4.
    """
    decay = 1.0 - math.exp(-tau)
    if hypothesis == "H0":
        exponent = tau
    elif hypothesis == "H1":
        exponent = tau - strength * decay
    elif hypothesis == "H2":
        exponent = (1.0 - strength) * tau + strength * decay
    else:
        raise ValueError("hypothesis must be one of %r, got %r" % (HYPOTHESES, hypothesis))
    return math.exp(-r * exponent)


def clearance_ceiling(r=R_DEFAULT):
    """Maximum fraction of core protein ever cleaved under H2 at a = 1.

        ceiling = 1 - exp(-r)

    This is the one genuinely non-obvious consequence in the module, and
    it is worth stating carefully because it is easy to overclaim.

    Under full chain dependence, ADAMTS-4's rate falls as ChABC strips
    the chains it needs. The two processes race, and the race is decided
    by their ratio alone. The surviving fraction tends to exp(-r) as
    tau -> infinity, so clearance SATURATES: no dose and no incubation
    time clears more than 1 - exp(-r). At r = 1 that is 63%; at r = 0.25
    it is 22%.

    What it is NOT:
      * It is not a prediction about the therapy. It is a property of
        this two-variable model under its most extreme H2 setting.
      * It does not hold for a < 1. The (1-a)*tau term never saturates,
        so partial dependence slows clearance without capping it. The
        hard ceiling is an a = 1 statement only.
      * It says nothing about H1 or H0, under both of which p -> 0.
    """
    return 1.0 - math.exp(-r)


# --- the integrator --------------------------------------------------

def _rhs(g, p, tau, r, hypothesis, strength, e_c, e_a):
    dg = -e_c(tau) * g
    dp = -r * e_a(tau) * coupling(g, hypothesis, strength) * p
    return dg, dp


def _activity(tau, t_on, lam, t_off):
    """Enzyme activity at `tau`: zero before it is added or after a wash.

    Only ever called with `tau` strictly inside a segment on which the
    on/off state is constant, so the comparisons here never land on a
    boundary. See `simulate`.
    """
    if tau < t_on:
        return 0.0
    if t_off is not None and tau > t_off:
        return 0.0
    return math.exp(-lam * (tau - t_on))


def simulate(tau_end, r=R_DEFAULT, hypothesis="H0", strength=1.0,
             tau_chabc=0.0, tau_adamts=0.0, wash=False,
             lambda_c=LAMBDA_C_DEFAULT, lambda_a=LAMBDA_A_DEFAULT,
             steps=4000):
    """Integrate the two-state model with explicit dosing times.

    `tau_chabc` / `tau_adamts` are the times each enzyme is added, in
    units of 1/k1. `wash` removes whichever enzyme was added first at
    the moment the second is added -- HYPOTHESES.md calls the washes
    load-bearing, because without them the sequential arms collapse into
    the simultaneous arm, so the flag is not cosmetic.

    Fixed-step RK4. The right-hand side is smooth except at the dosing
    times, so the step grid is built to land exactly on them; without
    that the integrator smears the discontinuity and the sequential arms
    come out wrong by a few percent.

    Returns {"g", "p", "cleared"} at tau_end.
    """
    t_first, t_second = sorted((tau_chabc, tau_adamts))

    # A wash removes whichever enzyme went in first, at the moment the
    # second goes in. With no wash, neither is ever removed.
    off_c = tau_adamts if (wash and tau_chabc < tau_adamts) else None
    off_a = tau_chabc if (wash and tau_adamts < tau_chabc) else None

    # Break the interval at every dosing time, so that on each segment
    # both enzymes are either wholly present or wholly absent. The
    # activity functions are then smooth across the segment and RK4
    # never evaluates across a discontinuity -- which it otherwise does
    # at the wash instant, costing about 1e-5 in `cleared` and making
    # arm 5 differ spuriously from arm 3.
    knots = sorted({0.0, t_first, t_second, tau_end})
    knots = [k for k in knots if 0.0 <= k <= tau_end]
    if knots[-1] != tau_end:
        knots.append(tau_end)

    g, p = 1.0, 1.0
    for lo, hi in zip(knots, knots[1:]):
        span = hi - lo
        if span <= 0:
            continue
        # On/off is settled once per segment, from a point strictly
        # inside it, and then held fixed for every RK4 evaluation.
        mid = lo + 0.5 * span
        on_c = _activity(mid, tau_chabc, lambda_c, off_c) > 0.0
        on_a = _activity(mid, tau_adamts, lambda_a, off_a) > 0.0
        if on_c:
            e_c = lambda tau: math.exp(-lambda_c * (tau - tau_chabc))
        else:
            e_c = lambda tau: 0.0
        if on_a:
            e_a = lambda tau: math.exp(-lambda_a * (tau - tau_adamts))
        else:
            e_a = lambda tau: 0.0

        n = max(1, int(round(steps * span / tau_end))) if tau_end > 0 else 1
        h = span / n
        tau = lo
        for _ in range(n):
            k1g, k1p = _rhs(g, p, tau, r, hypothesis, strength, e_c, e_a)
            k2g, k2p = _rhs(g + 0.5 * h * k1g, p + 0.5 * h * k1p, tau + 0.5 * h, r, hypothesis, strength, e_c, e_a)
            k3g, k3p = _rhs(g + 0.5 * h * k2g, p + 0.5 * h * k2p, tau + 0.5 * h, r, hypothesis, strength, e_c, e_a)
            k4g, k4p = _rhs(g + h * k3g, p + h * k3p, tau + h, r, hypothesis, strength, e_c, e_a)
            g += (h / 6.0) * (k1g + 2 * k2g + 2 * k3g + k4g)
            p += (h / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p)
            tau += h
    return {"g": g, "p": p, "cleared": 1.0 - p}


# --- the pre-registered panel ----------------------------------------

def arm_predictions(r=R_DEFAULT, strength=1.0, gap=2.0,
                    t_observe=T_OBSERVE_DEFAULT, perfect_wash=True,
                    lambda_c=LAMBDA_C_DEFAULT, lambda_a=LAMBDA_A_DEFAULT):
    """Predicted ADAMTS-4 cleavage for the six registered arms.

    Arms are numbered as in HYPOTHESES.md "The experiment that
    discriminates H0 / H1 / H2". The readout modelled is the one that
    file specifies -- the ADAMTS-4 cleavage product at the canonical
    bond, i.e. `cleared` -- and NOT total degradation, which the same
    section rules out as confounded.

    ADAMTS-4 IS GIVEN THE SAME EXPOSURE IN EVERY ARM THAT CONTAINS IT.
    This is the one design decision in the module that changes the
    answer. If instead every arm were read at a common wall-clock
    endpoint, a later ADAMTS-4 dose would have less time to act, and
    every hypothesis -- H0 included -- would show declining cleavage with
    gap. The order signature would then be an artefact of the readout
    time rather than of the mechanism. Fixing the incubation after the
    second enzyme is what makes H0 flat, and H0 being flat is the whole
    basis of the comparison.

    Returns {arm_number: cleared_fraction} for each hypothesis, as
    {hypothesis: {arm: value}}.
    """
    out = {}
    for h in HYPOTHESES:
        kw = dict(r=r, hypothesis=h, strength=strength,
                  lambda_c=lambda_c, lambda_a=lambda_a)
        # 1 vehicle: nothing is added, so nothing is cut, under every hypothesis
        arm1 = 0.0
        # 2 ChABC alone: no ADAMTS-4, so no cleavage at the bond at all.
        #   The arm is not pointless at a bench -- it is what shows the
        #   chains were removed -- but this readout cannot see it.
        arm2 = 0.0
        # 3 ADAMTS-4 alone, on fully glycanated substrate
        arm3 = simulate(t_observe, tau_chabc=t_observe * 10, tau_adamts=0.0, **kw)["cleared"]
        # 4 ChABC -> wash -> ADAMTS-4
        arm4 = simulate(gap + t_observe, tau_chabc=0.0, tau_adamts=gap,
                        wash=perfect_wash, **kw)["cleared"]
        # 5 ADAMTS-4 -> wash -> ChABC. ADAMTS-4 gets the SAME t_observe
        #   as arm 3, on native substrate, and is then washed out; the
        #   ChABC that follows lands at t_observe. Giving it only `gap`
        #   of exposure instead -- which an earlier version of this
        #   function did -- makes arm 5 differ from arm 3 purely because
        #   ADAMTS-4 had less time, which is the readout-time artefact
        #   this function's docstring warns about.
        arm5 = simulate(t_observe + gap, tau_chabc=t_observe, tau_adamts=0.0,
                        wash=perfect_wash, **kw)["cleared"]
        # 6 simultaneous
        arm6 = simulate(t_observe, tau_chabc=0.0, tau_adamts=0.0, **kw)["cleared"]
        out[h] = {1: arm1, 2: arm2, 3: arm3, 4: arm4, 5: arm5, 6: arm6}
    return out


def arm5_is_informative(r=R_DEFAULT, strength=1.0, gap=2.0,
                        t_observe=T_OBSERVE_DEFAULT, tol=1e-6):
    """Does arm 5 carry information beyond arm 3, given a perfect wash?

    HYPOTHESES.md reads H1 off "arm 4 > arm 5, arm 5 = arm 3". This
    function exists because the second half of that rule appears to be
    true BY CONSTRUCTION rather than as a prediction: if ADAMTS-4 acts
    on native substrate and is then washed out, no later ChABC can
    change how much bond was already cut, so arm 5 equals arm 3 under
    H0, H1 and H2 alike.

    If that is right, arm 5 does not discriminate between the
    hypotheses. What it does instead is test the WASH -- an imperfect
    wash lets arm 5 drift toward arm 6, so the arm 5 / arm 3 difference
    measures carryover. That is worth running and worth registering, but
    it is a different claim from the one currently written down, and
    PREREGISTRATION.md 6 should say which it is.

    Returns {hypothesis: |arm5 - arm3|}. Values at tolerance mean
    uninformative.
    """
    arms = arm_predictions(r=r, strength=strength, gap=gap, t_observe=t_observe)
    return {h: abs(a[5] - a[3]) for h, a in arms.items()}


def interval_sweep(gaps, r=R_DEFAULT, strength=1.0,
                   t_observe=T_OBSERVE_DEFAULT, perfect_wash=True,
                   lambda_c=LAMBDA_C_DEFAULT, lambda_a=LAMBDA_A_DEFAULT):
    """Arm-4 cleavage as a function of the gap between the two enzymes.

    This is the continuous version of the order question, and the shape
    is the result -- not any single value:

        H0  flat     cleavage does not depend on the gap
        H1  rising   a longer gap strips more chain, so more is cut
        H2  falling  a longer gap destroys what ADAMTS-4 needs

    Flat / rising / falling is a qualitative signature, and it does not
    depend on r, which is why it is the thing worth measuring. Only
    negative gaps are excluded: with a perfect wash, ADAMTS-4-first is
    arm 5, which is flat under every hypothesis (see
    `arm5_is_informative`).

    Returns {hypothesis: [(gap, cleared), ...]}.
    """
    out = {}
    for h in HYPOTHESES:
        row = []
        for gap in gaps:
            res = simulate(gap + t_observe, r=r, hypothesis=h, strength=strength,
                           tau_chabc=0.0, tau_adamts=gap, wash=perfect_wash,
                           lambda_c=lambda_c, lambda_a=lambda_a)
            row.append((gap, res["cleared"]))
        out[h] = row
    return out


def signature(gaps=(0.0, 0.5, 1.0, 2.0, 4.0), r=R_DEFAULT, strength=1.0,
              t_observe=T_OBSERVE_DEFAULT, tol=1e-4):
    """Classify each hypothesis's interval curve as flat, rising or falling.

    Used by the test suite to assert that the three signatures stay
    distinct across every r in R_SWEEP. If any two ever collapse onto
    the same label, the experiment cannot discriminate at that r and the
    test says so loudly -- that is a result about the DESIGN, and it is
    better found here than after the assay.
    """
    out = {}
    for h, row in interval_sweep(gaps, r=r, strength=strength, t_observe=t_observe).items():
        span = row[-1][1] - row[0][1]
        if abs(span) <= tol:
            out[h] = "flat"
        else:
            out[h] = "rising" if span > 0 else "falling"
    return out
