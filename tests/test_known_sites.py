"""Does the scan recover a published assignment it was not fitted to?

Yamada et al. (1994) nominated Ser-418, Ser-576 and Ser-588 in BOVINE
brevican as GAG attachment sites. The orthologous human positions are
418, 575, 587.

What the scan actually does, and the honest version of it:

  * Over the whole protein it finds 11 Ser-Gly/Gly-Ser candidates.
  * Restricted to the central domain (where lecticans carry their
    chains) at an acidic threshold of >=2, it returns 418, 575, 587, 615
    -- all three published sites, plus one extra.
  * At the stricter threshold of >=3 it returns only 418 and 587. Ser575
    has just two acidic residues nearby and drops out.

So the rule recovers the published assignment, but only with the domain
filter applied and at the looser threshold, and it over-calls by one.
It is a screen, not an oracle. An earlier write-up of this analysis
claimed a clean 3-for-3 match at threshold 3; that was wrong, and this
test exists so the claim cannot drift again.

    python3 tests/test_known_sites.py
"""

import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from sequence_tools import read_fasta, check_cleavage_site
from find_sites import find_candidates, strong_candidates, nearest_to, in_region

FASTA = os.path.join(ROOT, "data/sequences/Q96GW7_brevican_human.fasta")
CENTRAL = (353, 645)
CLEAVAGE = (400, 401)

EXPECTED_TOTAL = 11
EXPECTED_CENTRAL_ACIDIC2 = [418, 575, 587, 615]
EXPECTED_CENTRAL_ACIDIC3 = [418, 587]
YAMADA_HUMAN_EQUIVALENTS = [418, 575, 587]


def run():
    _, seq = read_fasta(FASTA)
    fails = []

    if len(seq) != 911:
        fails.append(f"length {len(seq)}, expected 911")

    try:
        check_cleavage_site(seq, *CLEAVAGE, "ES")
    except AssertionError as exc:
        fails.append(str(exc))

    allc = find_candidates(seq)
    if len(allc) != EXPECTED_TOTAL:
        fails.append(f"{len(allc)} candidates, expected {EXPECTED_TOTAL}")

    central = in_region(allc, CENTRAL)
    got2 = [c["pos"] for c in strong_candidates(central, 2)]
    got3 = [c["pos"] for c in strong_candidates(central, 3)]

    if got2 != EXPECTED_CENTRAL_ACIDIC2:
        fails.append(f"central acidic>=2 gave {got2}, expected {EXPECTED_CENTRAL_ACIDIC2}")
    if got3 != EXPECTED_CENTRAL_ACIDIC3:
        fails.append(f"central acidic>=3 gave {got3}, expected {EXPECTED_CENTRAL_ACIDIC3}")

    missed = [p for p in YAMADA_HUMAN_EQUIVALENTS if p not in got2]
    if missed:
        fails.append(f"published sites missed at acidic>=2: {missed}")

    best, offset = nearest_to(strong_candidates(central, 2), CLEAVAGE[0])
    if offset != 18:
        fails.append(f"nearest candidate offset {offset}, expected +18")

    if fails:
        print("FAIL")
        for f in fails:
            print("  -", f)
        return 1

    extra = [p for p in got2 if p not in YAMADA_HUMAN_EQUIVALENTS]
    print("PASS")
    print(f"  11 candidates in the full sequence")
    print(f"  central domain, acidic>=2: {got2}")
    print(f"    recovers all of Yamada's {YAMADA_HUMAN_EQUIVALENTS}, over-calls {extra}")
    print(f"  central domain, acidic>=3: {got3}  (Ser575 drops out at this threshold)")
    print(f"  nearest candidate to Glu400 is Ser418, +18 residues")
    return 0


if __name__ == "__main__":
    sys.exit(run())
