"""Every attachment site against every cleavage bond, not just the nearest.

WHY THIS EXISTS
---------------
`run_all.py` reports the NEAREST site, because that is what sets the
headline `d`. That hides two things.

First, the nearest site is a single point estimate of a quantity known to
be uncertain from both directions: the nearest PREDICTED site may be a
false positive (GAPS.md G3), and the nearest CURATED site may not be the
true nearest because curated lists are incomplete (G8). Reporting the
whole distribution makes the uncertainty visible instead of collapsing it.

Second, and more usefully: **H1 and H2 predict different SHAPES, not
different nearest-site answers.** H1 (steric shielding) says any chain
that reaches obstructs, so the relationship with `d` is monotonic -- the
closer the chain, the more shielding. H2 (chain-assisted docking) says
cleavage is best at some intermediate `d`, because the protease must grip
a chain with its ancillary domain while its catalytic site sits on the
bond. Distinguishing those needs the reach profile across a RANGE of
separations, which is what this module produces.

WHAT IT DOES NOT DO
-------------------
It does not test the shape. It cannot: the shape is a claim about
cleavage EFFICIENCY at each `d`, and nothing here measures cleavage. This
module supplies the x-axis -- the geometry at every site -- and the
y-axis has to come from a bench (HYPOTHESES.md H2, GAPS.md G9).

It also inherits every caveat of `run_all.py`: a row whose cleavage bond
and site sit in different flexible regions is marked and given no
verdict, because a worm-like chain cannot cross a folded domain
(GAPS.md G7).
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "data"))

import reach
from sequence_tools import read_fasta
from find_sites import find_candidates, strong_candidates, in_region
from targets import TARGETS

# Chain size used for the per-row verdict. The sweep over 20/60 lives in
# run_all.py; here one representative value keeps the table readable.
PROFILE_CHAIN_SIZE = 44


def _flexible_region_index(spec, pos):
    flex = spec.get("flexible_regions")
    if flex is None:
        return "unknown"
    for i, (lo, hi) in enumerate(flex):
        if lo <= pos <= hi:
            return i
    return None


def profile_target(key, spec):
    """One row per attachment site, curated or predicted, for one target."""
    cut = spec.get("cleavage")
    if not cut or not spec.get("fasta"):
        return []

    _header, seq = read_fasta(os.path.join(ROOT, spec["fasta"]))
    region = spec.get("central_domain")
    curated = set(spec.get("curated_cs_sites") or [])
    predicted = {
        c["pos"]
        for c in strong_candidates(in_region(find_candidates(seq), region), 2)
    }

    cut_region = _flexible_region_index(spec, cut[0])
    rows = []
    for pos in sorted(curated | predicted):
        d = abs(pos - cut[0])
        site_region = _flexible_region_index(spec, pos)
        same_region = (
            "unknown" if cut_region == "unknown" or site_region == "unknown"
            else (cut_region is not None and cut_region == site_region)
        )

        if pos in curated and pos in predicted:
            source = "curated+predicted"
        elif pos in curated:
            source = "curated_only"
        else:
            source = "predicted_only"

        row = {
            "target": key,
            "cleavage_p1": cut[0],
            "site": pos,
            "site_source": source,
            "signed_offset": pos - cut[0],
            "d": d,
            "same_flexible_region": same_region,
        }

        if same_region is False:
            # GAPS.md G7: no worm-like chain connects these, and the naive
            # calculation would come out falsely positive. Refuse, loudly.
            row.update({
                "linker_extended_nm": "", "linker_coil_nm": "",
                "chain_reach_nm": "", "regime": "NO_VERDICT",
                "verdict_strength": "folded domain between cut and site",
                "ratio": "", "covers_site": "",
            })
        else:
            v = reach.shielding_verdict(d, PROFILE_CHAIN_SIZE)
            extended = v["regime"] == "extended"
            row.update({
                "linker_extended_nm": round(v["linker_extended_nm"], 2),
                "linker_coil_nm": round(v["linker_coil_nm"], 2),
                "chain_reach_nm": round(v["chain_reach_nm"], 2),
                "regime": v["regime"],
                "verdict_strength": v["verdict_strength"],
                "ratio": round(
                    v["ratio_vs_extended"] if extended else v["ratio_vs_coil"], 2
                ),
                "covers_site": v["covers_site"],
            })
        rows.append(row)
    return rows


def build():
    rows = []
    for key, spec in TARGETS.items():
        rows.extend(profile_target(key, spec))
    return rows


def summarise(rows):
    """Per-target summary, with curated and predicted kept apart."""
    out = {}
    for r in rows:
        t = out.setdefault(r["target"], {
            "n_sites": 0, "n_curated": 0, "d_values": [], "curated_d": [],
            "no_verdict": 0, "coil_regime": 0,
        })
        t["n_sites"] += 1
        if r["site_source"].startswith("curated"):
            t["n_curated"] += 1
            t["curated_d"].append(r["d"])
        t["d_values"].append(r["d"])
        if r["regime"] == "NO_VERDICT":
            t["no_verdict"] += 1
        elif r["regime"] == "coil":
            t["coil_regime"] += 1
    return out


def main():
    import csv
    rows = build()
    out = os.path.join(ROOT, "results", "d_profile.csv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    print(f"{len(rows)} site/bond pairs across {len({r['target'] for r in rows})} targets")
    print()
    print(f"{'target':<20}{'sites':>6}{'curated':>8}{'d min':>7}{'d max':>7}"
          f"{'curated d min':>15}{'coil':>6}{'none':>6}")
    for t, s in summarise(rows).items():
        cd = f"{min(s['curated_d'])}" if s["curated_d"] else "-"
        print(f"{t:<20}{s['n_sites']:>6}{s['n_curated']:>8}"
              f"{min(s['d_values']):>7}{max(s['d_values']):>7}{cd:>15}"
              f"{s['coil_regime']:>6}{s['no_verdict']:>6}")
    print()
    print("  coil = rows where the conservative extended bound no longer applies")
    print("  none = rows refused because a folded domain lies between (GAPS.md G7)")

    # The headline the per-nearest-site view hides.
    ext = [r for r in rows if r["regime"] == "extended"]
    ext_curated = [r for r in ext if r["site_source"].startswith("curated")]
    verdicts = [r for r in rows if r["covers_site"] != ""]
    print()
    print(f"  {len(verdicts)} of {len(rows)} pairs got a verdict; "
          f"{sum(1 for r in verdicts if r['covers_site'] is True)} say covers=True")
    print(f"  but only {len(ext)} are in the CONSERVATIVE regime, and only "
          f"{len(ext_curated)} of those is a curated site:")
    for r in ext_curated:
        print(f"    {r['target']} Ser{r['site']}, d={r['d']}, ratio {r['ratio']}x")
    print("  Everything else is model-dependent or refused. That is the honest")
    print("  summary of this project's evidential base.")
    print(f"\nwrote {os.path.relpath(out, ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
