"""Regression tests for the ADAMTS-4 cleavage-motif scanner.

*** The point of this suite is to establish that the scanner is NOT
trustworthy as a negative. Test 3 is the one that matters. ***

Covers:
  1. The regex implements the motif the paper states -- synthetic
     positives and negatives for each component class.
  2. Overlapping matches are all found, and region bounds are honoured.
  3. Recall on the bonds this repository has actually mapped. Brevican's
     Glu400-Ser401 is pinned as a MISS, because serine is not in the
     P1' class. That is the fact that makes an absence of hits in NG2
     uninformative, and it is asserted so it cannot be forgotten.

    python3 tests/test_cleavage_motif.py
"""

import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "data"))
sys.path.insert(0, ROOT)

import cleavage_motif as cm
from sequence_tools import read_fasta
from data.targets import TARGETS


def test_regex_implements_the_motif():
    """1. Each component class, positively and negatively."""
    # shortest legal form: E, A, (0 gap), R, 2 gap, S, V
    assert cm.MOTIF_PATTERN.match("EARxxSV"), "shortest legal form rejected"
    # longest legal form: E, A, 1 gap, R, 3 gap, S, V
    assert cm.MOTIF_PATTERN.match("EAxRxxxSV"), "longest legal form rejected"
    assert cm.MIN_LEN == 7 and cm.MAX_LEN == 9, (cm.MIN_LEN, cm.MAX_LEN)
    # P1 must be E
    assert not cm.MOTIF_PATTERN.match("DARxxSV"), "accepted non-Glu P1"
    # P1' must be in AFVLMY -- serine must NOT be accepted
    assert not cm.MOTIF_PATTERN.match("ESRxxSV"), "accepted Ser at P1'"
    # basic position must be R or K
    assert not cm.MOTIF_PATTERN.match("EAQxxSV"), "accepted non-basic"
    # hydroxyl position must be S or T
    assert not cm.MOTIF_PATTERN.match("EARxxAV"), "accepted non-S/T"
    # final position class
    assert not cm.MOTIF_PATTERN.match("EARxxSP"), "accepted Pro at final"
    # gap too long
    assert not cm.MOTIF_PATTERN.match("EAxxRxxxSV"), "accepted oversized gap 1"
    print("  1. regex matches the stated motif; Ser at P1' correctly rejected")


def test_papers_own_positive_controls():
    """1b. The two peptides Hills 2007 validated as ADAMTS-4 substrates.

    These are the paper's own positives. If the regex missed them the
    implementation would be wrong rather than the motif unhelpful, and
    test 3's conclusion would be unsupported. They are here so that
    test 3 cannot be read as a coding error.
    """
    for peptide in ("DVQEFRGVTAVIR", "HNEFRQRETYMVF"):
        hits = cm.find_motif_sites(peptide)
        assert hits, "paper's validated substrate %s does not match" % peptide
        print("     %s -> hit at P1=%d (%s)"
              % (peptide, hits[0]["p1"], hits[0]["match"]))
    print("  1b. both validated peptides from Hills 2007 match")


def test_overlaps_and_regions():
    """2. Overlapping hits are not skipped; region bounds hold."""
    seq = "EARqqSV" + "EARqqSV"
    hits = cm.find_motif_sites(seq)
    assert len(hits) == 2, "expected 2 hits, got %d" % len(hits)
    assert [h["p1"] for h in hits] == [1, 8], [h["p1"] for h in hits]
    assert all(h["status"].startswith("PREDICTION") for h in hits)
    # a region that cannot contain a whole match yields nothing
    assert cm.find_motif_sites(seq, region=(1, 5)) == []
    # region clipping: second hit only
    only = cm.find_motif_sites(seq, region=(8, 14))
    assert len(only) == 1 and only[0]["p1"] == 8, only
    print("  2. overlapping matches found; region bounds honoured")


def test_recall_on_mapped_bonds_is_poor():
    """3. THE IMPORTANT ONE. Brevican's real site is a motif miss."""
    brev = TARGETS["brevican_human"]
    _header, seq = read_fasta(os.path.join(ROOT, brev["fasta"]))
    res = cm.bond_matches_motif(seq, brev["cleavage"][0])
    assert res["matches"] is False, (
        "brevican Glu400-Ser401 unexpectedly MATCHES the motif -- if this "
        "ever fires, the docstring's central caveat is wrong and every "
        "inference drawn from this scanner must be revisited"
    )
    rec = cm.recall_on_known_bonds(TARGETS, read_fasta, root=ROOT)
    summary = rec.pop("_summary")
    for key, r in sorted(rec.items()):
        print("     %-22s P1=%-5d %s   %s"
              % (key, r["p1"], "HIT " if r["matches"] else "MISS", r["context"][:14]))
    assert summary["hit"] + summary["miss"] > 0, "no mapped bonds were tested"
    print("  3. recall on mapped bonds: %d hit / %d miss"
          % (summary["hit"], summary["miss"]))
    print("     -> a motif MISS is not evidence of non-cleavage (G14)")


if __name__ == "__main__":
    print("ADAMTS-4 cleavage motif scanner (SCANNER, NOT A RESULT)")
    test_regex_implements_the_motif()
    test_papers_own_positive_controls()
    test_overlaps_and_regions()
    test_recall_on_mapped_bonds_is_poor()
    print("all passed")
