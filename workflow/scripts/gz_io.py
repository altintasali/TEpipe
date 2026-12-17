"""Gzip-aware file helpers (plus TSV and int parsing) for TEpipe scripts.

Pipeline text outputs use .gz extensions to save disk space.  These helpers
let every script transparently read and write compressed files without
scattering ``gzip.open`` conditionals throughout the codebase.
"""
import gzip


def open_read(path):
    """Open *path* for reading, transparently decompressing if it ends in .gz."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def open_write(path):
    """Open *path* for writing, transparently compressing if it ends in .gz."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "wt")
    return open(path, "w")


def to_int(value):
    """int of a table cell ("12", "12.0"); 0 for blank, "." or "NA"."""
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return 0


def read_tsv(path):
    """Rows of a TSV as dicts keyed by its header line; blank lines skipped.
    (Not csv.DictReader: that caps fields at 131072 characters.)"""
    with open_read(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if line.strip():
                yield dict(zip(header, line.rstrip("\n").split("\t")))
