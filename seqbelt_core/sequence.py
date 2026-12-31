"""Nucleotide sequence manipulation helpers."""


def revcomp(seq, upper=False):
    """Return the reverse complement of a nucleotide sequence.

    Non-ACGT characters are preserved as-is.
    """
    if upper:
        seq = seq.upper()
    table = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(table)[::-1]
