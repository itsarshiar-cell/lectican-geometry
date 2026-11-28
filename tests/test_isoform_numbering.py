"""Does the isoform conversion reproduce the published equivalences?

The one published cross-check available: the ADAMTS cleavage bond in
versican is reported as Glu441-Ala442 in V1 enumeration and
Glu1428-Ala1429 in V0 enumeration. Same bond, two conventions. If the
conversion cannot reproduce that, it is wrong.

This test also pins the off-by-one that the UniProt REGION annotation
invites. GAG-alpha is annotated as REGION 348..1335 -- 988 residues --
but the splice removes only 349..1335 (987) and substitutes 348. Using
988 as the offset yields 1429, which is Ala442 rather than Glu441: a
wrong answer that looks entirely reasonable. The assertion below fails
if anyone "fixes" the spec to use the region length.

Verified against UniProt isoform FASTAs on 2026-11-28: V0 3396 aa,
V1 2409, V2 1642, V3 655 -- all matching the VAR_SEQ arithmetic.

    python3 tests/test_isoform_numbering.py
"""

import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "data"))

from isoforms import (
    to_canonical, from_canonical, convert, is_substituted,
    splice_junctions, get_spec,
)

PROTEIN = "versican_human"

# Published equivalence: V1 Glu441-Ala442 == V0 Glu1428-Ala1429
V1_CLEAVAGE = 441
V0_CLEAVAGE = 1428

EXPECTED_LENGTHS = {"V0": 3396, "V1": 2409, "V2": 1642, "V3": 655}


def main():
    fails = []

    # --- 1. the published equivalence, both directions ------------------
    got = to_canonical(PROTEIN, "V1", V1_CLEAVAGE)
    if got != V0_CLEAVAGE:
        fails.append(
            f"V1 {V1_CLEAVAGE} -> V0 gave {got}, expected {V0_CLEAVAGE}. "
            "An offset of 988 (the REGION length) gives 1429 -- that is the "
            "off-by-one this test exists to catch."
        )
    back = from_canonical(PROTEIN, "V1", V0_CLEAVAGE)
    if back != V1_CLEAVAGE:
        fails.append(f"V0 {V0_CLEAVAGE} -> V1 gave {back}, expected {V1_CLEAVAGE}")

    # P1' must convert consistently too, or the bond is split across isoforms
    if to_canonical(PROTEIN, "V1", 442) != 1429:
        fails.append("V1 442 does not map to V0 1429")

    # --- 2. round trips are lossless where the residue exists ----------
    for iso in ("V0", "V1", "V2", "V3"):
        length = get_spec(PROTEIN, iso)["length"]
        for pos in (1, 2, 100, 348, length // 2, length - 1, length):
            if not 1 <= pos <= length:
                continue
            canon = to_canonical(PROTEIN, iso, pos)
            if from_canonical(PROTEIN, iso, canon) != pos:
                fails.append(f"{iso} {pos} -> canonical {canon} -> did not round trip")

    # --- 3. spliced-out positions return None, not a number ------------
    # V0 700 is inside GAG-alpha (349..1335), absent from V1 and V3.
    for iso in ("V1", "V3"):
        if from_canonical(PROTEIN, iso, 700) is not None:
            fails.append(f"{iso}: V0 700 is spliced out but did not return None")
    # V0 2000 is inside GAG-beta (1336..3089), absent from V2 and V3.
    for iso in ("V2", "V3"):
        if from_canonical(PROTEIN, iso, 2000) is not None:
            fails.append(f"{iso}: V0 2000 is spliced out but did not return None")
    # The V1 cleavage site does NOT exist in V2 or V3.
    for iso in ("V2", "V3"):
        if convert(PROTEIN, "V1", iso, V1_CLEAVAGE) is not None:
            fails.append(f"{iso} should not contain the V1 cleavage bond")

    # --- 4. V2 and V0 coincide below the GAG-beta boundary -------------
    # This is why the GAG-alpha site at 405 is quoted as "V2/V0 enumeration".
    for pos in (405, 1000, 1335):
        if to_canonical(PROTEIN, "V2", pos) != pos:
            fails.append(f"V2 {pos} should equal V0 {pos}")

    # --- 5. lengths match the isoform FASTAs ---------------------------
    for iso, expected in EXPECTED_LENGTHS.items():
        got_len = get_spec(PROTEIN, iso)["length"]
        if got_len != expected:
            fails.append(f"{iso} length {got_len}, expected {expected}")
        # The last residue of an isoform must map inside the canonical.
        if to_canonical(PROTEIN, iso, got_len) > EXPECTED_LENGTHS["V0"]:
            fails.append(f"{iso} last residue maps beyond the canonical sequence")

    # --- 6. the substituted residue is flagged -------------------------
    for iso in ("V1", "V3"):
        if not is_substituted(PROTEIN, iso, 348):
            fails.append(f"{iso} position 348 is P->R substituted but not flagged")
    for iso in ("V0", "V2"):
        if is_substituted(PROTEIN, iso, 348):
            fails.append(f"{iso} position 348 should not be flagged as substituted")

    # --- 7. splice junctions are reported ------------------------------
    for iso in ("V1", "V2", "V3"):
        js = splice_junctions(PROTEIN, iso)
        if not js:
            fails.append(f"{iso} has deletions but reported no splice junction")
    v1j = splice_junctions(PROTEIN, "V1")[0]
    if v1j["residues_removed"] != 987:
        fails.append(f"V1 junction removes {v1j['residues_removed']}, expected 987")

    if fails:
        print("FAIL")
        for f in fails:
            print("  -", f)
        return 1

    print("PASS")
    print(f"  V1 {V1_CLEAVAGE} <-> V0 {V0_CLEAVAGE} (offset 987, not the REGION's 988)")
    print("  round trips lossless for V0/V1/V2/V3")
    print("  spliced-out positions return None, not a plausible wrong number")
    print("  V2 coincides with V0 below 1336, so site 405 is unambiguous")
    print(f"  lengths verified: {EXPECTED_LENGTHS}")
    print("  P348->R flagged in V1 and V3; splice junctions reported")
    return 0


if __name__ == "__main__":
    sys.exit(main())
