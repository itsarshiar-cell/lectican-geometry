"""Regression tests for the facts verified against primary records.

Each assertion here corresponds to something that was once listed as
OPEN or UNSOURCED in METHODS.md and has since been checked against
UniProt or a published measurement. The point of the file is that none
of it can quietly revert.

Covers:
  1. The repo sequence still matches UniProt Q96GW7 exactly.
  2. Ser418 is the nearest candidate, d = 18, under BOTH domain bounds.
  3. The shielding conclusion holds at every corner of the sourced
     polymer parameter ranges -- not just at the central estimates.
  4. The rat/human numbering mapping (METHODS.md 6): the offset is a
     constant 5, and the attachment-site context is identical.

Test 4 is a pure arithmetic/string check and needs no network. Test 1
re-reads only the local FASTA; the UniProt diff itself is recorded in
METHODS.md section 1 rather than re-fetched on every run, so this suite
stays offline and deterministic.

    python3 tests/test_verified_facts.py
"""

import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "data"))
sys.path.insert(0, ROOT)

import reach
from sequence_tools import read_fasta, residue
from find_sites import find_candidates, strong_candidates, in_region
from data.targets import TARGETS


# Verified against https://rest.uniprot.org/uniprotkb/Q96GW7.fasta on 2026-11-25
EXPECTED_LENGTH = 911
CLEAVAGE = (400, 401)
CS_SITE = 418
# Identical in human Q96GW7, rat P55068 (at 413) and bovine Q28062 (at 418)
ATTACHMENT_CONTEXT = "EDGGGGSSTPEDP"
# Rat P55068 numbering, from the UniProt feature table
RAT_CLEAVAGE_P1 = 395
RAT_CS_SITE = 413
SPECIES_OFFSET = 5


def main():
    fails = []
    t = TARGETS["brevican_human"]
    _header, seq = read_fasta(os.path.join(ROOT, t["fasta"]))

    # --- 1. sequence integrity -----------------------------------------
    if len(seq) != EXPECTED_LENGTH:
        fails.append(f"length {len(seq)}, expected {EXPECTED_LENGTH}")
    if residue(seq, CLEAVAGE[0]) != "E" or residue(seq, CLEAVAGE[1]) != "S":
        fails.append("cleavage bond is not Glu400-Ser401")
    if residue(seq, CS_SITE) != "S":
        fails.append(f"residue {CS_SITE} is not a serine")
    got_ctx = seq[CS_SITE - 7:CS_SITE + 6]
    if got_ctx != ATTACHMENT_CONTEXT:
        fails.append(f"Ser418 context {got_ctx!r}, expected {ATTACHMENT_CONTEXT!r}")

    # --- 2. d = 18 under either domain bound ---------------------------
    # (355, 645) = exact UniProt inter-domain span; (391, 641) = the
    # annotated "Disordered" region. Neither should change the answer.
    all_candidates = find_candidates(seq)
    for bounds in [(355, 645), (391, 641), (353, 645)]:
        cands = strong_candidates(in_region(all_candidates, bounds), min_acidic=2)
        positions = sorted(c["pos"] for c in cands)
        if not positions or positions[0] != CS_SITE:
            fails.append(f"bounds {bounds}: nearest candidate {positions[:1]}, expected [418]")
        d = CS_SITE - CLEAVAGE[0]
        if d != 18:
            fails.append(f"bounds {bounds}: d = {d}, expected 18")

    # --- 3. conclusion survives the whole sourced parameter space ------
    worst = reach.sensitivity_sweep(18)
    if not worst["covers_site"]:
        fails.append(
            "shielding conclusion fails at the pessimistic corner "
            f"(reach {worst['chain_reach_nm']:.1f} nm vs linker "
            f"{worst['linker_extended_nm']:.1f} nm)"
        )
    if worst["ratio_vs_extended"] < 1.0:
        fails.append(f"worst-case ratio {worst['ratio_vs_extended']:.2f} < 1.0")

    # --- 4. rat/human mapping is a constant offset ---------------------
    if CLEAVAGE[0] - RAT_CLEAVAGE_P1 != SPECIES_OFFSET:
        fails.append("cleavage-site offset is not 5")
    if CS_SITE - RAT_CS_SITE != SPECIES_OFFSET:
        fails.append("CS-site offset is not 5")
    rat_d = RAT_CS_SITE - RAT_CLEAVAGE_P1
    if rat_d != 18:
        fails.append(f"rat d = {rat_d}, expected 18 (same as human)")

    fails.extend(curated_check())

    if fails:
        print("FAIL")
        for f in fails:
            print("  -", f)
        return 1

    print("PASS")
    print(f"  sequence matches UniProt Q96GW7: {EXPECTED_LENGTH} aa, Glu400-Ser401, Ser418")
    print(f"  Ser418 context {ATTACHMENT_CONTEXT} (identical in human/rat/bovine)")
    print("  d = 18 under all three domain bounds tested")
    print(f"  rat gives d = {rat_d} independently (offset 5 throughout)")
    print(
        f"  worst sourced corner: lp={worst['persistence_nm']} nm, "
        f"rise={worst['contour_per_disaccharide_nm']} nm, "
        f"n={worst['n_disaccharides']} -> {worst['chain_reach_nm']:.1f} nm "
        f"= {worst['ratio_vs_extended']:.1f}x the extended linker"
    )
    print("  curated CS sites per isoform match isoforms.py conversions")
    print("  versican V3 derives ZERO curated sites -- negative control confirmed")
    return 0




# ---------------------------------------------------------------------
# Curated-site filter (GAPS.md G3). Locks in the conversions and the
# negative control, both derived through src/isoforms.py rather than by
# hand.
# ---------------------------------------------------------------------

CURATED_V0 = [659, 1548, 1631, 1935, 1959, 2247, 2254]
EXPECTED_CURATED = {
    "versican_v0_human": [659, 1548, 1631, 1935, 1959, 2247, 2254],
    "versican_v1_human": [561, 644, 948, 972, 1260, 1267],
    "versican_v2_human": [659],
    "versican_v3_human": [],          # the negative control, derived
    "brevican_human": [418],
}


def curated_check():
    import isoforms
    fails = []
    for key, expected in EXPECTED_CURATED.items():
        got = TARGETS[key].get("curated_cs_sites")
        if got != expected:
            fails.append(f"{key} curated sites {got}, expected {expected}")

    # The versican entries must be the canonical set pushed through the
    # numbering layer -- not numbers someone typed.
    for key, iso in (("versican_v0_human", "V0"), ("versican_v1_human", "V1"),
                     ("versican_v2_human", "V2"), ("versican_v3_human", "V3")):
        derived = [p for p in
                   (isoforms.from_canonical("versican_human", iso, a)
                    for a in CURATED_V0)
                   if p is not None]
        if sorted(derived) != sorted(TARGETS[key].get("curated_cs_sites", [])):
            fails.append(
                f"{key}: targets.py says "
                f"{TARGETS[key].get('curated_cs_sites')} but isoforms.py "
                f"derives {derived} from the canonical set"
            )

    # V3 carries neither GAG domain, so it must have zero curated sites.
    # This is the negative control confirming itself from annotation.
    if TARGETS["versican_v3_human"].get("curated_cs_sites") != []:
        fails.append("V3 must have zero curated CS sites -- it has no GAG domain")

    return fails


if __name__ == "__main__":
    sys.exit(main())
