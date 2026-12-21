"""Draw figures/evidence_base.png -- how much the geometry actually shows.

Standalone: plain matplotlib, no plugin helpers.

    python3 figures/make_evidence_base.py

WHAT THIS FIGURE IS FOR, AND WHAT IT IS NOT
-------------------------------------------
Both panels measure **H1's requirement only.** H1 needs a CS chain to
reach the cleavage bond, and that is what `d_profile.py` computes. H2
needs a chain to reach ADAMTS-4's *spacer* exosites instead, 290-370
residues from the catalytic site, and that distance is unpublished
(GAPS.md G9) -- so nothing in this repository computes H2's geometry at
all.

That asymmetry is the reason this figure exists in this form. Read
together the two panels say:

    H1 is not ruled out by distance, but distance does not argue for it
    either -- and the conservative evidence is one site.

Which is a weak claim, correctly stated. Anyone presenting the geometry
as support for H1 without panel b is overstating it.

Left panel: every attachment-site/cleavage-bond pair in the panel, by
how far apart they are and how strong a verdict that pair supports.
Right panel: brevican's observed separation against the two null
distributions, which is where p ~ 0.38 comes from.
"""

import csv
import os
import random
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "data"))
sys.path.insert(0, str(ROOT))

import null_model as nm
from sequence_tools import read_fasta
from data.targets import TARGETS

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "figures" / "evidence_base.png"
PROFILE = ROOT / "results" / "d_profile.csv"

ORDER = ["brevican_human", "versican_v1_human", "versican_v0_human",
         "versican_v2_human", "aggrecan_human"]
NICE = {"brevican_human": "Brevican", "versican_v1_human": "Versican V1",
        "versican_v0_human": "Versican V0", "versican_v2_human": "Versican V2",
        "aggrecan_human": "Aggrecan"}

REGIME = {
    "extended":   {"label": "conservative", "color": "#0B4F4A",
                   "marker": "o", "ms": 17, "mfc": "#0B4F4A", "z": 5},
    "coil":       {"label": "model-dependent", "color": "#E2574C",
                   "marker": "o", "ms": 11, "mfc": "none", "z": 4},
    "NO_VERDICT": {"label": "no verdict", "color": "#9CC3BD",
                   "marker": "x", "ms": 9, "mfc": "none", "z": 3},
}

JITTER_SEED = 7


def load_profile():
    with open(PROFILE) as fh:
        return [r for r in csv.DictReader(fh)]


def brevican_nulls():
    spec = TARGETS["brevican_human"]
    _h, seq = read_fasta(os.path.join(ROOT, spec["fasta"]))
    region = nm.bond_region(spec)
    sites = nm.observed_sites(spec, seq, region)
    bond = spec["cleavage"][0]
    observed = min(abs(s - bond) for s in sites)
    return {
        "observed": observed,
        "bond": nm.draws_bond_position(sites, region),
        "sites": nm.draws_site_positions(seq, sites, region, bond),
        "summary_bond": nm.null_bond_position(sites, region, observed),
        "summary_sites": nm.null_site_positions(seq, sites, region, bond, observed),
    }


def draw(rows, nulls, out):
    plt.rcParams.update({
        "font.size": 30, "axes.labelsize": 30, "axes.titlesize": 30,
        "legend.fontsize": 25, "xtick.labelsize": 24, "ytick.labelsize": 24,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "normal",
        "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(19.0, 7.2))

    # Methods: evidence_base.png
    # 1. Left: every attachment-site/cleavage-bond pair produced by
    #    src/d_profile.py, read from results/d_profile.csv -- 193 pairs
    #    across five substrates, not only the nearest site per bond.
    # 2. Each pair is placed by its residue separation and marked by the
    #    strength of verdict it supports: conservative (holds whatever
    #    the chain is doing), model-dependent (rests on the worm-like
    #    chain estimate), or no verdict (a folded domain lies between the
    #    bond and the site, so the polymer model does not apply).
    # 3. Vertical scatter within each row is cosmetic jitter, seeded, so
    #    that overlapping pairs stay countable. It carries no meaning.
    # 4. Right: brevican's observed separation against both null
    #    distributions from src/null_model.py, 10,000 draws each, seed
    #    12345. Both nulls resample inside the bond's own flexible
    #    region, so domain architecture is held fixed.
    # 5. Both panels bear on H1 only. H2 needs the chain to reach
    #    ADAMTS-4's spacer exosites, a distance that is unpublished, so
    #    H2's geometry is not computed anywhere in this repository.

    rng = random.Random(JITTER_SEED)
    for i, key in enumerate(ORDER):
        y0 = len(ORDER) - 1 - i
        for r in [x for x in rows if x["target"] == key]:
            st = REGIME[r["regime"]]
            ax1.plot([int(r["d"])], [y0 + rng.uniform(-0.26, 0.26)],
                     marker=st["marker"], ms=st["ms"], color=st["color"],
                     mfc=st["mfc"], mew=2.4, ls="none", zorder=st["z"])
    ax1.set_yticks(range(len(ORDER)))
    ax1.set_yticklabels([NICE[k] for k in reversed(ORDER)])
    ax1.set_xscale("log")
    ax1.set_xlim(11, 3200)
    ax1.set_ylim(-0.7, len(ORDER) + 1.15)
    ax1.set_xticks([20, 100, 1000])
    ax1.set_xticklabels(["20", "100", "1000"])
    ax1.set_xlabel("Residues between site and cut")
    ax1.set_title("Three conservative pairs, one curated", x=0.0)
    ax1.annotate("Ser418\nd = 18", xy=(18, len(ORDER) - 1.32),
                 xytext=(12.8, 1.35), fontsize=23, color="#0B4F4A", ha="left",
                 arrowprops=dict(arrowstyle="->", color="#0B4F4A", lw=2.2))
    handles = [Line2D([], [], ls="none", marker=v["marker"], ms=min(v["ms"], 13),
                      color=v["color"], mfc=v["mfc"], mew=2.4,
                      label="%s (%d)" % (v["label"],
                                         sum(1 for r in rows if r["regime"] == k)))
               for k, v in REGIME.items()]
    ax1.legend(handles=handles, loc="upper center", ncol=3, frameon=False,
               handletextpad=0.35, borderpad=0.15, columnspacing=1.3,
               fontsize=21, bbox_to_anchor=(0.5, 1.015))

    bins = range(0, 150, 4)
    ax2.hist(nulls["bond"], bins=bins, color="#CFE3DF", alpha=0.55,
             label="random bond position", zorder=2)
    ax2.hist(nulls["sites"], bins=bins, histtype="step", lw=3.0,
             color="#10211F", label="random site positions", zorder=3)
    ax2.axvline(nulls["observed"], color="#0B4F4A", lw=4.0, zorder=5)
    ax2.set_xlabel("Residues between site and cut")
    ax2.set_ylabel("Random draws")
    ax2.set_title("Brevican's 18 is not unusual", x=0.0)
    ax2.set_xlim(0, 148)
    ax2.annotate("observed d = 18", xy=(19, 1000), xytext=(31, 1340),
                 fontsize=24, color="#0B4F4A",
                 arrowprops=dict(arrowstyle="->", color="#0B4F4A", lw=2.2))
    ax2.text(0.97, 0.46,
             "p = %.2f and %.2f\nacross the two nulls"
             % (nulls["summary_bond"]["p_empirical"],
                nulls["summary_sites"]["p_empirical"]),
             transform=ax2.transAxes, fontsize=25, color="#10211F",
             ha="right", va="top")
    ax2.legend(loc="upper right", frameon=False, handletextpad=0.5,
               borderpad=0.2, fontsize=23)

    ax1.text(-0.21, 1.10, "a", transform=ax1.transAxes,
             fontsize=31, fontweight="bold", va="bottom")
    ax2.text(-0.17, 1.10, "b", transform=ax2.transAxes,
             fontsize=31, fontweight="bold", va="bottom")
    fig.tight_layout(w_pad=4.0)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out)
    plt.close(fig)
    return out


if __name__ == "__main__":
    rows = load_profile()
    nulls = brevican_nulls()
    import collections
    print("pairs by regime:", dict(collections.Counter(r["regime"] for r in rows)))
    print("brevican observed d =", nulls["observed"],
          "| p bond %.4f | p sites %.4f"
          % (nulls["summary_bond"]["p_empirical"],
             nulls["summary_sites"]["p_empirical"]))
    print("wrote", draw(rows, nulls, OUT))
