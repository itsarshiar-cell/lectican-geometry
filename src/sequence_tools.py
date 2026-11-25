"""Reading and inspecting protein sequences.

Deliberately plain: no Biopython, no external libraries. A FASTA file is
just a header line starting with '>' followed by sequence lines, so
parsing it is five lines of code and you can see exactly what happens.

Residue numbering throughout this repo is 1-based, matching UniProt and
the papers. Python strings are 0-based, so every lookup does `pos - 1`.
Getting this wrong by one is the single easiest way to publish a wrong
number, so it is done in one place only: `residue()`.
"""


def read_fasta(path):
    """Return (header, sequence) from a single-record FASTA file."""
    header = None
    lines = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    raise ValueError(f"{path} holds more than one record")
                header = line[1:]
            else:
                lines.append(line)
    if header is None:
        raise ValueError(f"{path} has no '>' header line")
    return header, "".join(lines)


def residue(seq, pos):
    """The amino acid at 1-based position `pos`."""
    if not 1 <= pos <= len(seq):
        raise IndexError(f"position {pos} outside 1..{len(seq)}")
    return seq[pos - 1]


def window(seq, centre, flank=12):
    """A slice of sequence around a 1-based position, for eyeballing."""
    lo = max(1, centre - flank)
    hi = min(len(seq), centre + flank)
    return lo, hi, seq[lo - 1:hi]


def check_cleavage_site(seq, p1, p1_prime, expect):
    """Verify that positions p1/p1_prime really are the expected pair.

    `expect` is a two-letter string such as 'ES' for Glu-Ser. Returns True
    or raises. This is the guard against trusting a residue number copied
    out of a paper that used different numbering.
    """
    got = residue(seq, p1) + residue(seq, p1_prime)
    if got != expect:
        raise AssertionError(
            f"expected {expect} at {p1}-{p1_prime}, found {got}. "
            "The numbering in your target definition does not match this sequence."
        )
    return True
