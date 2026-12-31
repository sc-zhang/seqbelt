"""File input/output helpers."""
import gzip


def open_text(path, mode="r"):
    """Open a text file, transparently handling gzip-compressed files."""
    if str(path).lower().endswith(".gz"):
        if "t" not in mode:
            mode += "t"
        return gzip.open(path, mode)
    return open(path, mode)


def read_fasta(path, header="full", upper=False):
    """Read FASTA records in input order and return a list of (id, seq) tuples.

    header="full" keeps the complete header text after '>';
    header="first" keeps only the first whitespace-delimited token.
    """
    records = []
    rid = None
    chunks = []
    with open_text(path, "r") as fin:
        for line in fin:
            if line[:1] == ">":
                if rid is not None:
                    records.append((rid, "".join(chunks)))
                raw = line.strip()[1:]
                rid = raw if header == "full" else raw.split()[0]
                chunks = []
            elif rid is not None:
                seq = line.strip()
                if upper:
                    seq = seq.upper()
                chunks.append(seq)
    if rid is not None:
        records.append((rid, "".join(chunks)))
    return records
