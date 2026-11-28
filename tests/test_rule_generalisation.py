"""Does the acidic threshold work on data it was NOT tuned on?

THE PROBLEM THIS TEST EXISTS FOR
--------------------------------
The site rule has two parts. The motif -- serine adjacent to glycine,
either order -- came from Seidenbecher et al. The acidic-flank
requirement came from Yamada et al., and the THRESHOLD VALUE was chosen
by this project: `min_acidic=3` missed Yamada's Ser575, `min_acidic=2`
recovered all three of their sites, so 2 was adopted.

That makes Yamada's sites training data. `test_known_sites.py` shows the
rule reproduces them, which is not evidence the rule works -- it is
evidence the threshold was fitted to them. METHODS.md 4 says so.

An independent test set exists. Seidenbecher et al. identified rat
brevican sites using the MOTIF ALONE, with no acidic criterion, in a
different species, published by a different group. Their sites are
therefore blind to the threshold. Running the fitted threshold on rat
and asking whether it recovers them is a genuine out-of-sample test.

Strictly this is an independent test set rather than a "held-out" one --
nobody deliberately withheld it; it is independent by history. The
inferential value is the same: the threshold cannot have been tuned on
data that was chosen without reference to it.

WHAT IT FOUND (2026-11-28)
--------------------------
  motif only, whole sequence : 13 candidates
      -- Seidenbecher et al. independently report 13 Ser-Gly/Gly-Ser
         dipeptides in rat brevican. Exact agreement on the count.
  central domain, acidic>=2  : 4/4 of their sites, over-calls 3
  central domain, acidic>=3  : 2/4 -- loses Ser546 and Ser550

So min_acidic=2 GENERALISES: it recovers every site in a dataset it was
not fitted to, and the choice of 2 over 3 is now independently supported
rather than merely fitted. But precision degrades -- 4 real of 7 called
in rat (57%) against 3 of 4 in human (75%) -- so on an untested protein
expect over-calling, and treat the output as a screen.

    python3 tests/test_rule_generalisation.py
"""

import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "data"))

from sequence_tools import read_fasta
from find_sites import find_candidates, strong_candidates, in_region

RAT_FASTA = "data/sequences/P55068_brevican_rat.fasta"
RAT_LENGTH = 883

# Seidenbecher et al. report rat sites in MATURE numbering (Ser-391,
# Ser-524, Ser-528, Ser-539). Converted to precursor numbering by adding
# the 22-residue signal peptide -- see METHODS.md 6.
SEIDENBECHER_PRECURSOR = [413, 546, 550, 561]

# Their motif-only count over the whole sequence.
SEIDENBECHER_MOTIF_COUNT = 13

# Rat central domain: UniProt P55068 has Link 2 ending at 353 and
# EGF-like starting at 622.
RAT_CENTRAL = (354, 621)

# The threshold under test, fitted on human/bovine brevican.
FITTED_THRESHOLD = 2


def main():
    fails = []
    _header, rat = read_fasta(os.path.join(ROOT, RAT_FASTA))

    if len(rat) != RAT_LENGTH:
        fails.append(f"rat length {len(rat)}, expected {RAT_LENGTH}")

    # --- 1. motif-only count matches Seidenbecher's independently -----
    allc = find_candidates(rat)
    if len(allc) != SEIDENBECHER_MOTIF_COUNT:
        fails.append(
            f"motif-only scan found {len(allc)} candidates in rat, "
            f"Seidenbecher et al. report {SEIDENBECHER_MOTIF_COUNT}"
        )

    # --- 2. the fitted threshold recovers ALL their sites ------------
    inr = in_region(allc, RAT_CENTRAL)
    got = sorted(c["pos"] for c in strong_candidates(inr, min_acidic=FITTED_THRESHOLD))
    missed = [p for p in SEIDENBECHER_PRECURSOR if p not in got]
    if missed:
        fails.append(
            f"acidic>={FITTED_THRESHOLD} missed {missed} -- the threshold does "
            "NOT generalise out of sample, and must not be carried to a new protein"
        )

    # --- 3. the stricter threshold demonstrably fails ----------------
    # This is what makes the choice of 2 independently supported rather
    # than merely fitted: 3 fails on data neither value was tuned on.
    got3 = sorted(c["pos"] for c in strong_candidates(inr, min_acidic=3))
    missed3 = [p for p in SEIDENBECHER_PRECURSOR if p not in got3]
    if not missed3:
        fails.append(
            "acidic>=3 now recovers all rat sites too -- the argument for "
            "preferring 2 has changed and METHODS.md 4 needs rewriting"
        )

    # --- 4. record the precision cost, do not hide it ----------------
    over = [p for p in got if p not in SEIDENBECHER_PRECURSOR]
    if len(over) < 3:
        fails.append(
            f"rat over-call count dropped to {len(over)} (was 3). Better "
            "behaviour than recorded -- update the docstring and METHODS.md 4."
        )

    vfails, vinfo = versican_check()
    fails.extend(vfails)

    if fails:
        print("FAIL")
        for f in fails:
            print("  -", f)
        return 1

    print("PASS")
    print(f"  motif-only: {len(allc)} candidates in rat == Seidenbecher's {SEIDENBECHER_MOTIF_COUNT}")
    print(f"  acidic>={FITTED_THRESHOLD}: {got}")
    print(f"    recovered 4/4 {SEIDENBECHER_PRECURSOR}, over-called {over}")
    print(f"  acidic>=3: {got3} -- misses {missed3}, so 2 is the right choice")
    print(f"  precision: 4 of {len(got)} called in rat vs 3 of 4 in human")
    print("  -> threshold generalises out of sample; expect over-calling")
    print()
    print(f"  versican V0, curated sites: recovered {len(vinfo['recovered'])}/7 "
          f"{vinfo['recovered']}")
    print(f"    missed {vinfo['missed']} -- 1631 has acidic=1, 2247 has NO "
          f"adjacent glycine (GAPS.md G2)")
    print(f"    {vinfo['called']} called for 7 known -> heavy over-call (GAPS.md G3)")
    print(f"    nearest predicted d={vinfo['pred_d']} vs nearest curated "
          f"d={vinfo['curated_d']} -- over-calling shrinks d")
    return 0




# ---------------------------------------------------------------------
# Second independent test set: UniProt's curated CS sites on versican.
# Different protein, different literature, and in no way used to choose
# the threshold. Locks in the two failure modes found on 2026-11-28.
# ---------------------------------------------------------------------

VERSICAN_V0_FASTA = "data/sequences/P13611-1_versican_v0_human.fasta"
VERSICAN_GAG_SPAN = (348, 3089)
# UniProt P13611 CARBOHYD "O-linked (Xyl...) (chondroitin sulfate) serine"
VERSICAN_CURATED = [659, 1548, 1631, 1935, 1959, 2247, 2254]
VERSICAN_CLEAVAGE_V0 = 1428


def versican_check():
    """Recall against curated versican sites, and the known misses."""
    fails = []
    _h, v0 = read_fasta(os.path.join(ROOT, VERSICAN_V0_FASTA))
    allc = find_candidates(v0)
    motif_positions = {c["pos"] for c in allc}
    inr = in_region(allc, VERSICAN_GAG_SPAN)
    called = {c["pos"] for c in strong_candidates(inr, FITTED_THRESHOLD)}

    recovered = [a for a in VERSICAN_CURATED if a in called]
    missed = [a for a in VERSICAN_CURATED if a not in called]

    if sorted(missed) != [1631, 2247]:
        fails.append(
            f"versican misses changed: now {missed}, recorded [1631, 2247]. "
            "GAPS.md G2/G3 describe the recorded behaviour and need updating."
        )

    # G2: Ser2247 is a curated CS site with NO adjacent glycine. The motif
    # scan cannot reach it at any threshold. This is a false-negative mode
    # no parameter change can fix -- assert it stays visible.
    if 2247 in motif_positions:
        fails.append(
            "Ser2247 now matches the motif scan. If find_sites.py gained a "
            "motif-independent path, GAPS.md G2 is stale -- rewrite it."
        )

    # G3: the nearest PREDICTED site is closer than the nearest CURATED
    # one, which shrinks d and biases toward shielding. Assert the gap.
    pred_near = min((p for p in called if p > VERSICAN_CLEAVAGE_V0),
                    key=lambda p: p - VERSICAN_CLEAVAGE_V0)
    curated_near = min((a for a in VERSICAN_CURATED if a > VERSICAN_CLEAVAGE_V0),
                       key=lambda a: a - VERSICAN_CLEAVAGE_V0)
    if pred_near in VERSICAN_CURATED:
        fails.append(
            f"nearest predicted site {pred_near} is now curated -- the "
            "d=66 vs d=120 discrepancy in GAPS.md G3 has resolved"
        )
    if curated_near - VERSICAN_CLEAVAGE_V0 != 120:
        fails.append(f"curated d is now {curated_near - VERSICAN_CLEAVAGE_V0}, recorded 120")

    if fails:
        return fails, None
    return [], {
        "recovered": recovered, "missed": missed, "called": len(called),
        "pred_d": pred_near - VERSICAN_CLEAVAGE_V0,
        "curated_d": curated_near - VERSICAN_CLEAVAGE_V0,
    }


if __name__ == "__main__":
    sys.exit(main())
