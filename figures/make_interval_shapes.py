"""Draw figures/interval_shapes.png -- the three interval signatures.

Standalone: plain matplotlib, no plugin helpers, so it runs anywhere
with matplotlib installed.

    python3 figures/make_interval_shapes.py

*** THE FIGURE IS MODEL OUTPUT, NOT MEASUREMENT. ***
The claim is the SHAPE -- flat, rising, falling -- which survives not
knowing how fast either enzyme works, PROVIDED the measurement is taken
where the three predictions are far enough apart to tell apart. Panel b
is the evidence, and it is drawn with that limit marked.

TWO EARLIER DESCRIPTIONS OF THIS FIGURE WERE WRONG, IN OPPOSITE WAYS.
The first claimed the bands never touch. The second claimed that below
about 29% stripped the H1 and H2 bands overlap and the experiment
cannot tell them apart. Neither survives the model's own output:

  * The H1 and H2 bands never intersect at any point of the sweep. At
    9.5% stripped H1 is 0.34-0.43 and H2 is 1.06-1.24 -- about as far
    apart as they ever get. What happens near 29% is that both bands
    CROSS THROUGH 1 and swap order, so the sign of the H1-H2 difference
    reverses on either side of it. 29% was pointing at the crossing,
    not at an overlap.
  * The pair that actually becomes unreadable in the middle is H2
    against H0, not H1 against H2: at 18% stripped H2 predicts 1.037
    against H0's flat 1.000, a difference no assay will see.

So the limit is a WINDOW, not a floor, and it is computed from the
three-way margin: the smallest separation between ANY two bands, in
units of the reference arm. At the model's reference settings every
pair stays at least 10% apart past about 46% stripped and at least 20%
apart past 58%, while somewhere between roughly 15% and 37% some pair
sits within 5%. Hence the registered instruction to measure past 50%.

That window MOVES with two unmeasured things, and the move is large:
later sampling (t_observe 1.5) flattens every curve and no stripping
level discriminates at all, and at quarter coupling strength no
stripping level separates the hypotheses by even 5%. Both are run in
`python3 figures/make_interval_shapes.py --sweep`.

TWO THINGS THE FIGURE MARKS BECAUSE THEY WOULD OTHERWISE MISLEAD
----------------------------------------------------------------
1. The 0% point is a DIFFERENT EXPERIMENT. It is the simultaneous arm,
   which by definition has no rinse, so ChABC keeps working while
   ADAMTS-4 does. Every other point has ChABC rinsed out and the chain
   level frozen. It is drawn as a detached open marker in BOTH panels,
   never joined to a curve, because joining them produced a kink that
   looked like a feature of the mechanism and is not.
   Panel b divides by this arm -- that is the comparison an experimenter
   actually makes -- so it sits at 1 there by construction and belongs
   to no hypothesis. Drawing it detached in panel b too keeps the two
   panels on one convention; an earlier version detached it in panel a
   while leaving it inside panel b's bands, which was inconsistent.
2. The blind window -- where some pair of bands sits within 5% of the
   reference arm -- is shaded on panel b. Measurements taken inside it
   cannot discriminate all three hypotheses. Measurements outside it
   can, in both directions: below the window the hypotheses are
   separated with the sign REVERSED (H1 below the reference, H2 above),
   which is why the register says to measure past 50% rather than
   relying on a reading whose direction flips.

ON THE X-AXIS
-------------
It is NOT time. An earlier version used model time units, which nobody
could read: "a gap of 2" meant nothing without knowing a rate constant
that has never been measured.

It is now **the percentage of chain material already stripped when
ADAMTS-4 is added**, which is the same information reparameterised
(fraction removed = 1 - exp(-gap)) and has three advantages: it needs no
rate constant, it reads directly, and it is MEASURABLE -- stub
antibodies against the ChABC neoepitope report exactly this quantity
over a digestion time course. So the x-axis of the prediction and the
x-axis of the experiment are the same axis.
"""

import math
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import kinetics as kin

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "figures" / "interval_shapes.png"

# t_observe chosen so the null arm sits near half cleaved at r = 1.
# Larger values saturate every curve near 1.0 and the shapes vanish.
T_OBS, STRENGTH, R_SHOWN = 0.7, 1.0, 1.0
GAPS = [i * 0.02 for i in range(0, 301)]


def stripped_pct(gap):
    """Percentage of chain material removed by the time ADAMTS-4 goes in.

    The model strips chains by first-order decay, so after a gap of
    `gap` (in units of the chain-removal rate) the fraction remaining is
    exp(-gap). This is the x-axis: same information as the gap, but
    readable and measurable.
    """
    return 100.0 * (1.0 - math.exp(-gap))


PCT = [stripped_pct(g) for g in GAPS]

STYLE = {"H0": {"color": "#5B6B69", "ls": "-",  "marker": "o"},
         "H1": {"color": "#E2574C", "ls": "--", "marker": "s"},
         "H2": {"color": "#0B4F4A", "ls": "-.", "marker": "^"}}
LABEL = {"H0": "H0  flat", "H1": "H1  rising", "H2": "H2  falling"}


MARGIN_TOL = 0.05   # two bands closer than this are one measurement


def _band(norm, h, i):
    col = [row[i] for row in norm[h]]
    return min(col), max(col)


def pair_margin(norm, i, a, b):
    """Gap between two hypotheses' bands at point i, 0 if they intersect.

    In units of the reference arm, because panel b divides by it -- so
    this is directly comparable to the precision of the assay, once
    somebody writes that precision down (nobody has).
    """
    a_lo, a_hi = _band(norm, a, i)
    b_lo, b_hi = _band(norm, b, i)
    if a_lo > b_hi:
        return a_lo - b_hi
    if b_lo > a_hi:
        return b_lo - a_hi
    return 0.0


def min_margin(norm, i):
    """The three-way margin: the closest any two of the three bands get.

    The binding pair is NOT always H1 against H2. In the middle of the
    range it is H2 against H0, which is why an H1-vs-H2 test reported
    the limit in the wrong place.
    """
    return min(pair_margin(norm, i, "H0", "H1"),
               pair_margin(norm, i, "H0", "H2"),
               pair_margin(norm, i, "H1", "H2"))


def blind_window(norm, tol=MARGIN_TOL):
    """(low, high) stripping percentages where some pair is within tol.

    Returns None if no such point exists. The 0% point is excluded: it
    is the simultaneous arm, a different experiment, and sits at 1 by
    construction.
    """
    hit = [i for i in range(1, len(GAPS)) if min_margin(norm, i) < tol]
    if not hit:
        return None
    return PCT[min(hit)], PCT[max(hit)]


def margin_from(norm, tol):
    """Stripping percentage above which every pair STAYS tol apart.

    Scans from the right so a dip anywhere below disqualifies the whole
    region, which is the conservative reading an experimenter needs.
    """
    for i in range(len(GAPS) - 1, 0, -1):
        if min_margin(norm, i) < tol:
            return PCT[i + 1] if i + 1 < len(PCT) else None
    return PCT[1]


def compute():
    a = kin.interval_sweep(GAPS, r=R_SHOWN, strength=STRENGTH, t_observe=T_OBS)
    norm = {h: [] for h in kin.HYPOTHESES}
    for r in kin.R_SWEEP:
        s = kin.interval_sweep(GAPS, r=r, strength=STRENGTH, t_observe=T_OBS)
        for h in kin.HYPOTHESES:
            base = s[h][0][1]
            norm[h].append([v / base for _, v in s[h]])
    return a, norm


def draw(a, norm, out, window, m10):
    plt.rcParams.update({
        "font.size": 30, "axes.labelsize": 30, "axes.titlesize": 30,
        "legend.fontsize": 26, "xtick.labelsize": 24, "ytick.labelsize": 24,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "normal",
        "xtick.direction": "out", "ytick.direction": "out",
        "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(18.0, 7.4))

    # Methods: interval_shapes.png
    # 1. Two-state model from src/kinetics.py: ChABC removes chain
    #    material, ADAMTS-4 cuts the core at a rate multiplied by
    #    f(chain fraction).
    # 2. f is H0 (no dependence), H1 (chains obstruct) or H2 (chains
    #    assist), each at full coupling strength.
    # 3. ChABC added first; ADAMTS-4 added once the x-axis percentage of
    #    chain material has been stripped, with a perfect wash; ADAMTS-4
    #    then incubated for the same fixed time in every condition, so
    #    the null arm does not vary along the x-axis.
    # 4. The gap-zero point is the simultaneous arm, which by definition
    #    has no wash, so ChABC keeps acting while ADAMTS-4 works. Every
    #    gap above zero has ChABC washed out. That step is why the
    #    curves turn sharply near zero rather than leaving it smoothly.
    # 5. Left: fraction of molecules cut, at one rate ratio. Right: the
    #    same curves divided by their own zero-gap value, drawn for every
    #    rate ratio in the model's sweep, as a band per hypothesis.
    # 6. The x-axis is how much chain is gone, not elapsed time, so the
    #    figure needs no measured rate constant. Stub antibodies against
    #    the ChABC neoepitope measure this same quantity at a bench.
    #    Only the shapes are predictions, not any single value.

    marker_at = [20, 40, 60, 80, 95]
    idx = [min(range(len(PCT)), key=lambda i: abs(PCT[i] - t)) for t in marker_at]
    for h in kin.HYPOTHESES:
        xs = [stripped_pct(g) for g, _ in a[h]]
        ys = [v for _, v in a[h]]
        st = STYLE[h]
        # from the second point on: the 0% point is the simultaneous arm,
        # a different experiment, and is drawn detached below
        ax1.plot(xs[1:], ys[1:], color=st["color"], ls=st["ls"], lw=3.2, zorder=3)
        ax1.plot([xs[i] for i in idx], [ys[i] for i in idx], color=st["color"],
                 ls="none", marker=st["marker"], ms=13, zorder=4)
        ax1.plot([xs[0]], [ys[0]], color=st["color"], ls="none",
                 marker=st["marker"], ms=15, mfc="white", mew=3.0, zorder=5)
    # stacked under the direction cue, in the clear band above H0
    ax1.set_ylabel("Fraction cut")
    ax1.set_title("Three different shapes", x=0.0, pad=16)
    ax1.set_ylim(-0.03, 0.60)
    ax1.set_xlim(-4, 104)
    ax1.text(-0.155, 1.015, "a", transform=ax1.transAxes,
             fontsize=31, fontweight="bold", va="bottom")

    for h in kin.HYPOTHESES:
        lo = [min(row[i] for row in norm[h]) for i in range(len(GAPS))]
        hi = [max(row[i] for row in norm[h]) for i in range(len(GAPS))]
        st = STYLE[h]
        # from the second point on, as in panel a: the 0% arm is the
        # simultaneous one, and it is this panel's reference point, so it
        # is drawn detached below rather than as the left end of a band
        ax2.fill_between(PCT[1:], lo[1:], hi[1:], color=st["color"],
                         alpha=0.28, lw=0, zorder=2)
        ax2.plot(PCT[1:], hi[1:], color=st["color"], ls=st["ls"], lw=3.2, zorder=3)
        ax2.plot(PCT[1:], lo[1:], color=st["color"], ls=st["ls"], lw=3.2, zorder=3)
    # the reference: every curve in this panel is divided by this arm, so
    # it sits at 1 by construction and belongs to no hypothesis
    ax2.plot([0], [1.0], color="#5B6B69", ls="none", marker="o", ms=15,
             mfc="white", mew=3.0, zorder=5)
    if window is not None:
        lo_pct, hi_pct = window
        ax2.axvspan(lo_pct, hi_pct, color="#9CC3BD", alpha=0.34, lw=0, zorder=0)
        ax2.text((lo_pct + hi_pct) / 2.0, 0.0042,
                 "some pair within 5%:\ncan't tell all three apart",
                 fontsize=20, color="#10211F", va="bottom", ha="center")
    ax2.axhline(1.0, color="#8CA09D", lw=1.8, ls=":", zorder=1)
    ax2.set_yscale("log")
    ax2.set_ylim(2e-3, 6.0)
    ax2.set_xlim(-4, 104)
    ax2.set_yticks([0.01, 0.1, 1.0])
    ax2.set_yticklabels(["0.01", "0.1", "1"])
    ax2.set_ylabel("Cut \u00f7 both at once")
    ax2.set_title("All three 10%% apart past %d%% stripped" % round(m10), x=0.0, pad=16)
    ax2.text(-0.115, 1.015, "b", transform=ax2.transAxes,
             fontsize=31, fontweight="bold", va="bottom")

    handles = [Line2D([], [], color=STYLE[h]["color"], ls=STYLE[h]["ls"], lw=3.2,
                      marker=STYLE[h]["marker"], ms=12, label=LABEL[h])
               for h in kin.HYPOTHESES]
    # one convention for both panels: open symbols are the simultaneous
    # arm, which has no rinse and is therefore a different experiment
    handles.append(Line2D([], [], color="#5B6B69", ls="none", marker="o",
                          ms=13, mfc="white", mew=2.5,
                          label="open = both at once, no rinse"))
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 0.995), columnspacing=2.4, handlelength=2.8,
               fontsize=25)
    for ax in (ax1, ax2):
        ax.set_xlabel("Chains stripped before ADAMTS-4 is added (%)", fontsize=27)
    fig.tight_layout(rect=(0, 0.0, 1, 0.905), w_pad=5.5)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out)
    plt.close(fig)
    return out


def sweep_report():
    """How far the blind window moves with the two chosen constants.

    Neither t_observe nor the coupling strength has been measured, and
    both change the answer more than the rate ratio does. Printed, not
    drawn, because it is a caveat on the figure rather than a result.
    """
    print("three-way margin, swept over the two unmeasured constants")
    print("%-9s %-9s %-22s %s" % ("t_observe", "strength", "blind window", ">=10% apart from"))
    for t_obs, strength in [(0.3, 1.0), (0.5, 1.0), (0.7, 1.0), (1.0, 1.0),
                            (1.5, 1.0), (0.7, 0.5), (0.7, 0.25)]:
        n = {h: [] for h in kin.HYPOTHESES}
        for r in kin.R_SWEEP:
            s = kin.interval_sweep(GAPS, r=r, strength=strength, t_observe=t_obs)
            for h in kin.HYPOTHESES:
                n[h].append([v / s[h][0][1] for _, v in s[h]])
        win = blind_window(n)
        m10 = margin_from(n, 0.10)
        print("%-9.2f %-9.2f %-22s %s"
              % (t_obs, strength,
                 "none" if win is None else "%.1f%% to %.1f%%" % win,
                 "never" if m10 is None else "%.1f%%" % m10))


if __name__ == "__main__":
    if "--sweep" in sys.argv[1:]:
        sweep_report()
        sys.exit(0)
    a, norm = compute()
    for h in kin.HYPOTHESES:
        ends = [row[-1] for row in norm[h]]
        print("%s  panel a %.3f -> %.3f   panel b end %.3f to %.3f"
              % (h, a[h][0][1], a[h][-1][1], min(ends), max(ends)))
    window = blind_window(norm)
    m05, m10, m20 = (margin_from(norm, t) for t in (0.05, 0.10, 0.20))
    if window is not None:
        print("blind window (some pair within %d%%): %.1f%% to %.1f%% stripped"
              % (MARGIN_TOL * 100, window[0], window[1]))
    for tol, val in ((5, m05), (10, m10), (20, m20)):
        print("every pair stays %d%% apart from %s stripped"
              % (tol, "never" if val is None else "%.1f%%" % val))
    print("binding pair in the middle of the range: H2 against H0, not H1 against H2")
    print("wrote", draw(a, norm, OUT, window, m10))
