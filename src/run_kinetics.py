"""Emit the kinetics and coverage result tables.

*** EVERY CSV THIS WRITES IS UNVERIFIED AND PROVISIONAL. ***
No constant in `kinetics.py` is measured and the `coverage.py` model is
crude by its own docstring. These files exist so the numbers are on disk
and versioned, not because they are trustworthy.

    python3 src/run_kinetics.py
"""

import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ROOT = os.path.dirname(HERE)
RESULTS = os.path.join(ROOT, "results")

import kinetics as kin
import coverage as cov

L_EXTENDED_NM = 6.30
BANNER = "UNVERIFIED -- provisional model output, no measured constants"


def write_arms():
    path = os.path.join(RESULTS, "kinetics_arms.csv")
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["# " + BANNER])
        w.writerow(["r", "strength", "gap", "hypothesis", "arm", "cleared_fraction"])
        for r in kin.R_SWEEP:
            for gap in (0.0, 1.0, 2.0, 4.0):
                arms = kin.arm_predictions(r=r, strength=1.0, gap=gap)
                for h, by_arm in arms.items():
                    for arm in sorted(by_arm):
                        w.writerow([r, 1.0, gap, h, arm, "%.6f" % by_arm[arm]])
    return path


def write_interval():
    path = os.path.join(RESULTS, "kinetics_interval.csv")
    gaps = [i * 0.25 for i in range(0, 33)]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["# " + BANNER])
        w.writerow(["r", "strength", "hypothesis", "gap_tau", "cleared_fraction"])
        for r in kin.R_SWEEP:
            for strength in (0.5, 1.0):
                for h, row in kin.interval_sweep(gaps, r=r, strength=strength).items():
                    for gap, cleared in row:
                        w.writerow([r, strength, h, "%.2f" % gap, "%.6f" % cleared])
    return path


def write_ceiling():
    path = os.path.join(RESULTS, "kinetics_ceiling.csv")
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["# " + BANNER + "; binds at a=1 only"])
        w.writerow(["r", "max_cleared_fraction"])
        r = 0.05
        while r <= 8.0001:
            w.writerow(["%.4f" % r, "%.6f" % kin.clearance_ceiling(r)])
            r *= 1.15
    return path


def write_coverage():
    """Per-chain coverage, per target. Targets whose sites sit across a
    folded domain from the bond are written as a refusal, not a number."""
    sys.path.insert(0, os.path.join(ROOT, "data"))
    sys.path.insert(0, ROOT)
    from sequence_tools import read_fasta
    from find_sites import find_candidates, strong_candidates
    from data.targets import TARGETS

    path = os.path.join(RESULTS, "coverage.csv")
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["# " + BANNER + "; probe radius is UNSOURCED, swept"])
        w.writerow(["target", "linker", "probe_radius_nm", "sites_used",
                    "sites_excluded", "blocked_fraction", "verdict"])
        for key, spec in sorted(TARGETS.items()):
            if not spec.get("fasta") or not spec.get("cleavage"):
                continue
            fasta = os.path.join(ROOT, spec["fasta"])
            if not os.path.exists(fasta):
                continue
            _h, seq = read_fasta(fasta)
            c = strong_candidates(find_candidates(seq), min_acidic=2)
            lo, hi = spec.get("central_domain", (1, len(seq)))
            pos = sorted(x["pos"] for x in c if lo <= x["pos"] <= hi)
            for linker in ("coil", "extended"):
                for a in cov.PROBE_RADIUS_SWEEP_NM:
                    r = cov.coverage_for_target(spec, pos, a, linker=linker)
                    if r["verdict"] != "computed":
                        w.writerow([key, linker, "%.1f" % a, 0,
                                    len(r.get("excluded", [])), "", "no verdict"])
                    else:
                        w.writerow([key, linker, "%.1f" % a,
                                    len(r["sites_used"]), len(r["excluded"]),
                                    "%.6f" % r["blocked_fraction"], "computed"])
    return path


if __name__ == "__main__":
    for fn in (write_arms, write_interval, write_ceiling, write_coverage):
        print("wrote", os.path.relpath(fn(), ROOT))
