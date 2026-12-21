"""Draw figures/brush.png -- what a lectican bristle brush actually looks like.

    python3 figures/make_brush.py

*** THIS IS A DRAWING, NOT A STRUCTURE. ***
Every chain in this figure is a random sample from the SAME worm-like
chain model that produces the reach number in `src/reach.py`, evaluated
with the SAME published constants (persistence length 10.3 nm, contour
rise 0.93 nm per disaccharide, METHODS.md section 5). Nothing here is
predicted structure, and nothing here came from AlphaFold, molecular
dynamics or docking -- none of which can place a glycan anyway.

Read it as: "if the polymer model is right about chain size, this is
roughly how much space the chains occupy." That is a cartoon with
sourced dimensions, which is a different and more modest thing than a
structure prediction. The figure is labelled so on the poster.

WHY TWO MOLECULES
-----------------
The comparison is the argument. Aggrecan carries ~100 CS chains and its
ADAMTS-4 bond in the CS-2 domain sits *inside* that dense region -- and
Miwa et al. 2006 report that removing the chains makes ADAMTS-4 cleave
it LESS efficiently. Dense chains do not obstruct at a bond surrounded
by them. Brevican's Glu400-Ser401 bond sits next to three. If a hundred
chains assist, three obstructing is hard to motivate.

Both panels show the SAME 120 nm window of core protein at the SAME
scale, so what is being compared is chain density, not molecule length.
"""

import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.join(os.path.dirname(__file__), os.pardir, "src"))

from reach import (  # noqa: E402
    CS_CONTOUR_PER_DISACCHARIDE_NM,
    CS_PERSISTENCE_NM,
    EXTENDED_PEPTIDE_NM_PER_RESIDUE,
    cs_chain_reach,
)

# --- what is drawn ----------------------------------------------------
N_DISACCHARIDES = 44          # the figure quoted everywhere else in this repo
WINDOW_NM = 120.0             # length of core protein shown, both panels
STEP_NM = 0.45                # integration step along a chain

# Brevican Q96GW7: one curated site (Ser418) plus two that the motif scan
# recovers and Yamada et al. 1994 reported (575, 587). The ADAMTS-4 bond
# is Glu400-Ser401. Positions are converted to nanometres with the
# fully-extended backbone rise, and the core is DRAWN STRAIGHT -- both of
# which overstate the spacing, i.e. they favour the sparse reading and
# work against the argument this figure is making.
BREVICAN_SITES_AA = (418, 575, 587)
BREVICAN_CUT_AA = 400

# Aggrecan P16112: ~100 CS chains across the CS-2 domain. Spacing is set
# from that count over the attachment region rather than from curated
# positions, which UniProt does not enumerate for all 100.
AGGRECAN_N_CHAINS = 100
AGGRECAN_REGION_AA = 1100

INK = "#10211F"
CORE = "#0B4F4A"
CHAIN = "#19736B"
CUT = "#E2574C"
MUTED = "#5B6B69"


def sample_wlc(n_steps, step_nm, persistence_nm, rng, root, outward):
    """One worm-like chain, as a correlated 3D random walk.

    The direction decorrelates over `persistence_nm`: at each step the
    tangent is nudged by a Gaussian of variance 2*ds/lp and renormalised.
    In the continuum limit that reproduces <t(0).t(s)> = exp(-s/lp),
    which is the same correlation the closed-form Ree in reach.py
    integrates. So this samples the model; it does not replace it.
    """
    sigma = np.sqrt(2.0 * step_nm / persistence_nm)
    tangent = np.array(outward, dtype=float)
    tangent /= np.linalg.norm(tangent)

    points = np.empty((n_steps + 1, 3))
    points[0] = root
    for i in range(1, n_steps + 1):
        tangent = tangent + sigma * rng.normal(size=3)
        tangent /= np.linalg.norm(tangent)
        points[i] = points[i - 1] + step_nm * tangent
    return points


def draw_molecule(ax, site_positions_nm, cut_nm, rng, label_cut):
    contour_nm = N_DISACCHARIDES * CS_CONTOUR_PER_DISACCHARIDE_NM
    n_steps = int(round(contour_nm / STEP_NM))

    for x in site_positions_nm:
        # Chains leave the backbone upward, with a random lateral tilt, so
        # the brush splays the way a real one does instead of lying flat.
        theta = rng.uniform(0.0, 2.0 * np.pi)
        outward = (0.35 * np.cos(theta), 0.35 * np.sin(theta), 1.0)
        pts = sample_wlc(n_steps, STEP_NM, CS_PERSISTENCE_NM, rng, (x, 0.0, 0.0), outward)

        # floor shadow first, as a depth cue
        ax.plot(pts[:, 0], pts[:, 1], np.full(len(pts), -14.0),
                color="#C9D8D5", linewidth=1.0, zorder=1)
        ax.plot(pts[:, 0], pts[:, 1], pts[:, 2],
                color=CHAIN, linewidth=1.7, alpha=0.9, solid_capstyle="round", zorder=3)
        ax.scatter([x], [0.0], [0.0], s=26, color=CORE, depthshade=False, zorder=4)

    # the core protein, drawn straight
    ax.plot([0, WINDOW_NM], [0, 0], [0, 0], color=CORE, linewidth=9,
            solid_capstyle="round", zorder=5)

    # the ADAMTS-4 bond
    ax.plot([cut_nm, cut_nm], [0, 0], [-9, 9], color=CUT, linewidth=5,
            solid_capstyle="butt", zorder=7)
    ax.text(cut_nm, 0, -11.5, label_cut, color=CUT, fontsize=9,
            ha="center", va="top", zorder=7)


def style(ax, title, subtitle):
    ax.set_xlim(-4, WINDOW_NM + 4)
    ax.set_ylim(-26, 26)
    ax.set_zlim(-14, 31)
    ax.set_box_aspect((WINDOW_NM + 8, 50, 42), zoom=1.76)
    ax.view_init(elev=13, azim=-76)
    ax.set_axis_off()
    ax.text2D(0.012, 0.985, title, transform=ax.transAxes,
              fontsize=13, color=INK, ha="left", va="top")
    ax.text2D(0.012, 0.895, subtitle, transform=ax.transAxes,
              fontsize=9.5, color=MUTED, ha="left", va="top")


def _trim(path, margin=24):
    """Crop the white border matplotlib's 3D projection leaves behind.

    A 3D axes reserves room for the whole bounding cube, most of which
    these flat, wide molecules never occupy. Cropping after the fact is
    simpler than fighting the projection.
    """
    try:
        from PIL import Image, ImageChops
    except ImportError:
        return
    img = Image.open(path).convert("RGB")
    bg = Image.new("RGB", img.size, (255, 255, 255))
    box = ImageChops.difference(img, bg).getbbox()
    if box is None:
        return
    left, top, right, bottom = box
    left = max(0, left - margin)
    top = max(0, top - margin)
    right = min(img.width, right + margin)
    bottom = min(img.height, bottom + margin)
    img.crop((left, top, right, bottom)).save(path)


def main():
    rng = np.random.default_rng(7)

    reach_nm = cs_chain_reach(N_DISACCHARIDES)
    contour_nm = N_DISACCHARIDES * CS_CONTOUR_PER_DISACCHARIDE_NM

    # brevican: place the window so the three sites and the cut fall in it
    first_aa = BREVICAN_CUT_AA - 60
    brev_sites = [(aa - first_aa) * EXTENDED_PEPTIDE_NM_PER_RESIDUE
                  for aa in BREVICAN_SITES_AA]
    brev_cut = (BREVICAN_CUT_AA - first_aa) * EXTENDED_PEPTIDE_NM_PER_RESIDUE

    # aggrecan: uniform spacing from the chain count over the region
    spacing_nm = (AGGRECAN_REGION_AA / AGGRECAN_N_CHAINS) * EXTENDED_PEPTIDE_NM_PER_RESIDUE
    n_in_window = int(WINDOW_NM / spacing_nm)
    agg_sites = [2.0 + i * spacing_nm for i in range(n_in_window)]
    agg_cut = agg_sites[len(agg_sites) // 2] + spacing_nm / 2.0

    fig = plt.figure(figsize=(11.6, 6.9), dpi=220)
    fig.patch.set_facecolor("white")

    ax1 = fig.add_subplot(2, 1, 1, projection="3d", computed_zorder=False)
    ax1.set_facecolor("white")
    draw_molecule(ax1, brev_sites, brev_cut, rng, "Glu400–Ser401")
    style(ax1,
          "a   Brevican — 3 chains in this window",
          "Sites Ser418, Ser575, Ser587. No chain-removal experiment has ever been run on it.")

    ax2 = fig.add_subplot(2, 1, 2, projection="3d", computed_zorder=False)
    ax2.set_facecolor("white")
    draw_molecule(ax2, agg_sites, agg_cut, rng, "CS-2 bond")
    style(ax2,
          f"b   Aggrecan — {n_in_window} chains in the same window",
          "Miwa et al. 2006: removing these chains makes ADAMTS-4 cleave the CS-2 bond LESS efficiently.")

    handles = [
        Line2D([0], [0], color=CORE, lw=5, label="core protein, drawn straight"),
        Line2D([0], [0], color=CHAIN, lw=2,
               label=f"CS chain, {N_DISACCHARIDES} disaccharides "
                     f"({contour_nm:.1f} nm contour, {reach_nm:.2f} nm RMS reach)"),
        Line2D([0], [0], color=CUT, lw=3, label="ADAMTS-4 cleavage bond"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=1, frameon=False,
               fontsize=9.5, bbox_to_anchor=(0.5, 0.082), labelcolor=INK)

    fig.text(0.5, 0.014,
             "Same 120 nm window of core protein in both panels, same scale, same model. "
             "Chains are random samples from the\nworm-like chain model in src/reach.py "
             "(persistence length 10.3 nm, 0.93 nm per disaccharide) — not predicted structure.",
             ha="center", fontsize=9, color=MUTED, linespacing=1.5)

    fig.subplots_adjust(left=0.005, right=0.995, top=1.0, bottom=0.195, hspace=0.0)

    out = os.path.join(os.path.dirname(__file__), "brush.png")
    fig.savefig(out, facecolor="white")
    _trim(out, margin=26)
    print(f"wrote {out}")
    print(f"  reach {reach_nm:.2f} nm, contour {contour_nm:.2f} nm")
    print(f"  brevican chains in window: {len(brev_sites)}")
    print(f"  aggrecan chains in window: {n_in_window} (spacing {spacing_nm:.2f} nm)")


if __name__ == "__main__":
    main()
