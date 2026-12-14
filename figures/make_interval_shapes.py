"""Draw figures/interval_shapes.png -- the three interval signatures.

Standalone: plain matplotlib, no plugin helpers, so it runs anywhere
with matplotlib installed.

    python3 figures/make_interval_shapes.py

*** THE FIGURE IS MODEL OUTPUT, NOT MEASUREMENT. ***
The claim is the SHAPE -- flat, rising, falling -- which survives not
knowing how fast either enzyme works, PROVIDED enough chain has been
stripped. Panel b is the evidence, and it is drawn with its own limit
marked: below about 29% stripped the H1 and H2 bands overlap and the
experiment cannot tell them apart. An earlier description of this
figure claimed the bands never touch. They do, at low stripping.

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
2. The region below ~29% stripped is shaded on panel b. Measurements
   taken there cannot discriminate H1 from H2.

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

STYLE = {"H0": {"color": "#6B6B6B", "ls": "-",  "marker": "o"},
         "H1": {"color": "#1F6FB4", "ls": "--", "marker": "s"},
         "H2": {"color": "#C8651B", "ls": "-.", "marker": "^"}}
LABEL = {"H0": "H0  flat", "H1": "H1  rising", "H2": "H2  falling"}


def separation_pct(norm):
    """Stripping percentage above which the H1 and H2 bands stay apart.

    Scans from the right and returns the first point past the last
    overlap. Below this the experiment cannot discriminate H1 from H2,
    whatever the rate ratio, so measurements taken there are wasted.
    Computed rather than assumed, and redrawn whenever the model changes.
    """
    for i in range(len(GAPS) - 1, 0, -1):
        if min(row[i] for row in norm["H1"]) <= max(row[i] for row in norm["H2"]):
            return PCT[i + 1]
    return 0.0


def compute():
    a = kin.interval_sweep(GAPS, r=R_SHOWN, strength=STRENGTH, t_observe=T_OBS)
    norm = {h: [] for h in kin.HYPOTHESES}
    for r in kin.R_SWEEP:
        s = kin.interval_sweep(GAPS, r=r, strength=STRENGTH, t_observe=T_OBS)
        for h in kin.HYPOTHESES:
            base = s[h][0][1]
            norm[h].append([v / base for _, v in s[h]])
    return a, norm


def draw(a, norm, out, sep_pct):
    plt.rcParams.update({
        "font.size": 30, "axes.labelsize": 30, "axes.titlesize": 30,
        "legend.fontsize": 26, "xtick.labelsize": 24, "ytick.labelsize": 24,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "normal",
        "xtick.direction": "out", "ytick.direction": "out",
        "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(18.0, 6.2))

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
    ax1.set_title("Three different shapes", x=0.0)
    ax1.set_ylim(-0.04, 0.70)
    ax1.set_xlim(-4, 104)
    ax1.text(-0.155, 1.13, "a", transform=ax1.transAxes,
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
    ax2.plot([0], [1.0], color="#6B6B6B", ls="none", marker="o", ms=15,
             mfc="white", mew=3.0, zorder=5)
    ax2.axvspan(-4, sep_pct, color="#9A9A9A", alpha=0.17, lw=0, zorder=0)
    ax2.text(2.0, 0.0026, "overlap:\ncan't tell apart",
             fontsize=22, color="#4A4A4A", va="bottom")
    ax2.axhline(1.0, color="#B0B0B0", lw=1.8, ls=":", zorder=1)
    ax2.set_yscale("log")
    ax2.set_ylim(2e-3, 6.0)
    ax2.set_xlim(-4, 104)
    ax2.set_yticks([0.01, 0.1, 1.0])
    ax2.set_yticklabels(["0.01", "0.1", "1"])
    ax2.set_ylabel("Cut \u00f7 both at once")
    ax2.set_title("Separated past %d%% stripped" % round(sep_pct), x=0.0)
    ax2.text(-0.075, 1.13, "b", transform=ax2.transAxes,
             fontsize=31, fontweight="bold", va="bottom")

    handles = [Line2D([], [], color=STYLE[h]["color"], ls=STYLE[h]["ls"], lw=3.2,
                      marker=STYLE[h]["marker"], ms=12, label=LABEL[h])
               for h in kin.HYPOTHESES]
    # one convention for both panels: open symbols are the simultaneous
    # arm, which has no rinse and is therefore a different experiment
    handles.append(Line2D([], [], color="#6B6B6B", ls="none", marker="o",
                          ms=13, mfc="white", mew=2.5,
                          label="open = both at once, no rinse"))
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 1.0), columnspacing=1.8, handlelength=2.6,
               fontsize=24)
    fig.supxlabel("Chains stripped before ADAMTS-4 is added (%)", fontsize=30, y=0.02)
    fig.tight_layout(rect=(0, 0.065, 1, 0.90), w_pad=4.0)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out)
    plt.close(fig)
    return out


if __name__ == "__main__":
    a, norm = compute()
    for h in kin.HYPOTHESES:
        ends = [row[-1] for row in norm[h]]
        print("%s  panel a %.3f -> %.3f   panel b end %.3f to %.3f"
              % (h, a[h][0][1], a[h][-1][1], min(ends), max(ends)))
    sep = separation_pct(norm)
    print("H1/H2 bands separate for good from %.1f%% stripped" % sep)
    print("wrote", draw(a, norm, OUT, sep))
