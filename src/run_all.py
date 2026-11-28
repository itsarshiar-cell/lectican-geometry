"""Run the analysis for every target that has a sequence, write CSVs.

    python3 src/run_all.py

Prints a readable report and writes results/<target>_sites.csv.
Targets without a FASTA are listed as skipped, not silently dropped.
"""

import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "data"))

from sequence_tools import read_fasta, check_cleavage_site, window
from find_sites import (find_candidates, strong_candidates, nearest_to, in_region,
                        SMALL_RESIDUES)
import reach
from reach import shielding_verdict
from targets import TARGETS

# Chain sizes to test, in disaccharides. ~44 corresponds to the 22 kDa
# chains reported for brevican. See METHODS.md before quoting these.
CHAIN_SIZES = (20, 44, 60)


def analyse(key, spec):
    print("=" * 70)
    print(spec["name"], f"({spec['accession']})")
    print("=" * 70)

    path = os.path.join(ROOT, spec["fasta"])
    header, seq = read_fasta(path)
    print(f"sequence length: {len(seq)}")

    cut = spec["cleavage"]
    if cut and spec["cleavage_expect"]:
        check_cleavage_site(seq, cut[0], cut[1], spec["cleavage_expect"])
        lo, hi, ctx = window(seq, cut[0])
        print(f"cleavage {cut[0]}-{cut[1]} verified as {spec['cleavage_expect']}")
        print(f"context {lo}..{hi}: {ctx}")
    elif cut:
        print(f"cleavage {cut[0]}-{cut[1]} NOT verified (expected pair unknown)")

    all_cands = find_candidates(seq)
    region = spec.get("central_domain")
    cands = in_region(all_cands, region)
    strong = strong_candidates(cands)
    print(f"\n{len(all_cands)} Ser-Gly/Gly-Ser candidates in the whole protein")
    if region:
        print(f"{len(cands)} of them inside the central domain {region[0]}-{region[1]}")
    for label, thresh in (("acidic >=2", 2), ("acidic >=3", 3)):
        hits = [c["pos"] for c in strong_candidates(cands, thresh)]
        print(f"  {label}: {hits}")

    rows = []
    for c in cands:
        offset = c["pos"] - cut[0] if cut else None
        rows.append({**c, "offset_from_cleavage": offset,
                     "strong": c in strong})

    curated = spec.get("curated_cs_sites")
    if curated is not None:
        print(f"\n{len(curated)} UniProt-curated CS attachment site(s): {curated}")
        called = {c["pos"] for c in strong_candidates(cands, 2)}
        found = [a for a in curated if a in called]
        missed = [a for a in curated if a not in called]
        if curated:
            print(f"  recovered by the scan: {len(found)}/{len(curated)} {found}")
            if missed:
                print(f"  MISSED by the scan: {missed}  (see GAPS.md G2/G3)")

    # The polymer model describes a flexible chain. If the cleavage bond
    # and the attachment site are not in the SAME continuously disordered
    # span, no worm-like chain connects them and a reach number is
    # meaningless. Aggrecan is the case that proves this matters: d = 1138
    # across the folded G2 domain, where a naive coil calculation happily
    # returns "covers = True". GAPS.md G7.
    flex = spec.get("flexible_regions")
    if cut and flex is not None:
        def _span(pos):
            for i, (lo, hi) in enumerate(flex):
                if lo <= pos <= hi:
                    return i
            return None
        cut_span = _span(cut[0])
        site_spans = {s for s in (_span(a) for a in (curated or [])) if s is not None}
        if cut_span is None or (site_spans and cut_span not in site_spans):
            print("\n" + "!" * 68)
            print("NO REACH VERDICT FOR THIS TARGET.")
            print("The cleavage bond and the curated CS sites are in DIFFERENT")
            print("flexible regions, separated by at least one folded domain.")
            print(f"  cleavage {cut[0]} -> flexible region "
                  f"{flex[cut_span] if cut_span is not None else 'NONE'}")
            for a in (curated or []):
                sp = _span(a)
                print(f"  CS site {a} -> flexible region "
                      f"{flex[sp] if sp is not None else 'NONE'}")
            print("A worm-like chain cannot model a path through a folded,")
            print("disulfide-bonded domain, so any reach number here would be")
            print("meaningless -- and would come out FALSELY POSITIVE, because")
            print("the coil estimate grows only as sqrt(length). See GAPS.md G7.")
            print("!" * 68)
            _write_sites_csv(key, rows)
            return

    if cut:
        best, offset = nearest_to(strong_candidates(cands, 2), cut[0])
        print(f"\nnearest STRONG candidate: Ser{best['pos']} "
              f"({best['motif']}), offset {offset:+d}")
        d = abs(offset)

        # Report d a second way, against experimentally-backed sites only.
        # The predicted nearest site can be closer than the nearest curated
        # one, which shrinks d and makes shielding look MORE likely --
        # over-calling biases this project toward its own hypothesis.
        # GAPS.md G3. Quoting both bounds the answer honestly.
        # d under the higher-recall rule too. It can be SMALLER, because a
        # looser motif admits nearer candidates -- on versican V0 it drops
        # d from 66 to 18. Printing all three makes the range visible
        # instead of letting one rule's number stand in for the answer.
        ext = strong_candidates(
            in_region(find_candidates(seq, neighbours=SMALL_RESIDUES), region), 2)
        if ext:
            ext_near = min((c["pos"] for c in ext), key=lambda p: abs(p - cut[0]))
            if abs(ext_near - cut[0]) != d:
                print(f"nearest under the Ser+small rule: Ser{ext_near}, "
                      f"d={abs(ext_near - cut[0])}  "
                      f"({'curated' if ext_near in (curated or []) else 'NOT curated'})")

        d_curated = None
        if curated:
            nearest_curated = min(curated, key=lambda a: abs(a - cut[0]))
            d_curated = abs(nearest_curated - cut[0])
            print(f"nearest CURATED site: Ser{nearest_curated}, "
                  f"offset {nearest_curated - cut[0]:+d}")
            if d_curated != d:
                print(f"  NOTE: predicted d={d} but curated d={d_curated}. "
                      f"Ser{best['pos']} is "
                      f"{'' if best['pos'] in curated else 'NOT '}curated.")
                if d < d_curated:
                    print("  The predicted site is CLOSER, so the predicted d is")
                    print("  the optimistic one. Treat d as a range, not a point.")
        print(f"\nseparation d = {d} residues")
        print(f"  linker fully extended:    {reach.peptide_extended_reach(d):.1f} nm")
        print(f"  linker as worm-like coil: {reach.peptide_coil_reach(d):.1f} nm")
        print(f"{'chain (disacch)':>17}{'chain nm':>10}{'regime':>10}"
              f"{'vs linker':>11}{'ratio':>8}{'covers?':>9}")
        regimes = set()
        for n in CHAIN_SIZES:
            v = shielding_verdict(d, n)
            regimes.add(v["regime"])
            extended = v["regime"] == "extended"
            vs = v["linker_extended_nm"] if extended else v["linker_coil_nm"]
            ratio = v["ratio_vs_extended"] if extended else v["ratio_vs_coil"]
            print(f"{n:>17}{v['chain_reach_nm']:>10.1f}{v['regime']:>10}"
                  f"{vs:>11.1f}{ratio:>8.1f}"
                  f"{'yes' if v['covers_site'] else 'no':>9}")

        # State plainly what the verdict rests on. A coil-regime verdict is
        # weaker in kind than an extended-regime one, not just in margin.
        if regimes == {"extended"}:
            print("\n  verdict basis: CONSERVATIVE -- the chain clears a fully")
            print("  extended linker, so it clears every backbone arrangement.")
        elif regimes == {"coil"}:
            print("\n  verdict basis: MODEL-DEPENDENT -- d is past the crossover, so")
            print("  a fully extended linker exceeds the chain's reach and is no")
            print("  longer an informative bound (a linker this long is never")
            print("  straight). The verdict uses the worm-like coil estimate and")
            print("  depends on the 0.4 nm peptide persistence length. GAPS.md G6.")
        else:
            print("\n  verdict basis: MIXED across chain sizes -- conservative for the")
            print("  larger chains, model-dependent for the smaller. Read the regime")
            print("  column per row. GAPS.md G6.")

        # Same comparison at the curated separation, so the conclusion can
        # be read without relying on an uncurated prediction at all.
        if d_curated is not None and d_curated != d:
            print(f"\n  at the CURATED separation d = {d_curated}:")
            for n in CHAIN_SIZES:
                vc = shielding_verdict(d_curated, n)
                ext = vc["regime"] == "extended"
                ratio = vc["ratio_vs_extended"] if ext else vc["ratio_vs_coil"]
                print(f"    n={n:<3} {vc['regime']:>8}  ratio {ratio:>5.1f}  "
                      f"covers: {'yes' if vc['covers_site'] else 'no'}")

    _write_sites_csv(key, rows)

    if cut:
        _write_reach_csv(key, d)


def _write_sites_csv(key, rows):
    out = os.path.join(ROOT, "results", f"{key}_sites.csv")
    _write_csv(out, rows)
    print(f"\nwrote {os.path.relpath(out, ROOT)}")


def _write_reach_csv(key, d):
    """Persist the reach comparison, including the pessimistic corner.

    The sites CSV records what the scan found; this records what the
    polymer arithmetic concluded from it. Worth a file of its own because
    these are the numbers that move when a constant is re-sourced -- the
    44-disaccharide reach went 17.9 -> 25.2 nm when the persistence
    length was corrected. A committed snapshot makes that a visible diff
    instead of a silent change.
    """
    reach_rows = []
    for n in CHAIN_SIZES:
        v = shielding_verdict(d, n)
        reach_rows.append({
            "case": f"n={n}",
            "separation_residues": d,
            "n_disaccharides": n,
            "persistence_nm": reach.CS_PERSISTENCE_NM,
            "contour_per_disaccharide_nm": reach.CS_CONTOUR_PER_DISACCHARIDE_NM,
            "chain_reach_nm": round(v["chain_reach_nm"], 2),
            "linker_extended_nm": round(v["linker_extended_nm"], 2),
            "linker_coil_nm": round(v["linker_coil_nm"], 2),
            "regime": v["regime"],
            "verdict_strength": v["verdict_strength"],
            "ratio_vs_extended": round(v["ratio_vs_extended"], 2),
            "ratio_vs_coil": round(v["ratio_vs_coil"], 2),
            "covers_site": v["covers_site"],
            "covers_site_vs_extended": v["covers_site_vs_extended"],
            "covers_site_vs_coil": v["covers_site_vs_coil"],
        })

    worst = reach.sensitivity_sweep(d, n_disaccharides_range=CHAIN_SIZES)
    _coil = reach.peptide_coil_reach(d)
    _ext_ok = worst["linker_extended_nm"] < worst["chain_reach_nm"]
    reach_rows.append({
        "case": "worst_corner_of_sourced_ranges",
        "separation_residues": d,
        "n_disaccharides": worst["n_disaccharides"],
        "persistence_nm": worst["persistence_nm"],
        "contour_per_disaccharide_nm": worst["contour_per_disaccharide_nm"],
        "chain_reach_nm": round(worst["chain_reach_nm"], 2),
        "linker_extended_nm": round(worst["linker_extended_nm"], 2),
        "linker_coil_nm": round(_coil, 2),
        "regime": "extended" if _ext_ok else "coil",
        "verdict_strength": "conservative" if _ext_ok else "model-dependent",
        "ratio_vs_extended": round(worst["ratio_vs_extended"], 2),
        "ratio_vs_coil": round(worst["chain_reach_nm"] / _coil, 2),
        "covers_site": (worst["covers_site"] if _ext_ok
                        else worst["chain_reach_nm"] > _coil),
        "covers_site_vs_extended": worst["covers_site"],
        "covers_site_vs_coil": worst["chain_reach_nm"] > _coil,
    })

    out = os.path.join(ROOT, "results", f"{key}_reach.csv")
    _write_csv(out, reach_rows)
    print(f"wrote {os.path.relpath(out, ROOT)}")


def _write_csv(path, rows):
    """Write a CSV with LF endings on every platform.

    `csv` defaults to the excel dialect, whose lineterminator is CRLF
    regardless of OS. These files are committed snapshots and CI asserts
    that regenerating them leaves `git diff results/` empty, so the bytes
    have to be identical whether the analysis ran on Windows or Linux.
    Hence an explicit lineterminator rather than the default.
    """
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    skipped = []
    for key, spec in TARGETS.items():
        if not spec["fasta"]:
            skipped.append(spec["name"])
            continue
        analyse(key, spec)
        print()
    if skipped:
        print("=" * 70)
        print("skipped, no sequence file yet:")
        for s in skipped:
            print("  -", s)
        print("\nTo add one: download the isoform FASTA from UniProt,")
        print("save it under data/sequences/, and set 'fasta' in data/targets.py.")


if __name__ == "__main__":
    main()
