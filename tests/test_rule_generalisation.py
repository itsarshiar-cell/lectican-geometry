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
    return 0


if __name__ == "__main__":
    sys.exit(main())
