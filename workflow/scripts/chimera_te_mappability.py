#!/usr/bin/env python3
"""How uniquely reads can place on each TE copy the chimera screens named.

Reads from a TE copy with near-identical paralogs map to several places, and
a chimera called on such a copy may belong to another one: on simulated data
(TEpipe_benchmark) calls on repetitive copies were right 0.47 of the time vs
0.90 on unique ones, mostly assembly-only calls on paralogous genes. This
measures it per copy, from the reference alone:

  te_mappability   the fraction of the copy's 50-mers (step 10, plus the last
                   one) that STAR places exactly once in the genome (end to
                   end, unspliced, no mismatch); a k-mer with more than
                   --max-hits placements counts as not unique
  te_mappability_bin  unique (>= 0.8), moderate (>= 0.2), repetitive (< 0.2)

Only the copies the screens report are measured (thousands, not the whole
TE annotation), using the run's own STAR index -- sequence is read from the
index's Genome file, so no FASTA is needed.

Two steps around one STAR call (the rule chimera_te_mappability):
  kmers  --tables T... --te te.bed --star-index DIR --fasta-out kmers.fa
         --regions-out regions.tsv
  score  --regions regions.tsv --sam Aligned.out.sam --out te_mappability.tsv.gz

Standard library only (runs in the STAR environment).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gz_io import open_read, open_write  # noqa: E402

UNIQUE, MODERATE = 0.8, 0.2
BASES = "ACGTN"


def te_ids_in(paths):
    ids = set()
    for p in paths:
        with open_read(p) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            if "te_id" not in header:
                continue
            c = header.index("te_id")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if c < len(f):
                    ids.update(x for x in f[c].split(",") if x not in ("", "."))
    return ids


class StarGenome:
    """Sequence from a STAR index's Genome file: one byte per base (0-3 =
    ACGT, 4 = N), each chromosome starting at its chrStart.txt offset."""

    def __init__(self, idx):
        names = open(os.path.join(idx, "chrName.txt")).read().split()
        starts = [int(x) for x in open(os.path.join(idx, "chrStart.txt")).read().split()]
        lengths = [int(x) for x in open(os.path.join(idx, "chrLength.txt")).read().split()]
        self.off = {n: (s, L) for n, s, L in zip(names, starts, lengths)}
        self.fh = open(os.path.join(idx, "Genome"), "rb")

    def fetch(self, chrom, start, end):
        s0, length = self.off[chrom]
        end = min(end, length)
        self.fh.seek(s0 + start)
        return "".join(BASES[b] if b < 5 else "N" for b in self.fh.read(end - start))


def cmd_kmers(a):
    want = te_ids_in(a.tables)
    g = StarGenome(a.star_index)
    n_reg = n_k = 0
    with open_read(a.te) as fh, open(a.fasta_out, "w") as fa, open(a.regions_out, "w") as rg:
        rg.write("te_id\tn_kmers\n")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4 or f[3] not in want or f[0] not in g.off:
                continue
            te, s, e = f[3], int(f[1]), int(f[2])
            want.discard(te)
            k = min(a.k, e - s)
            starts = list(range(s, e - k + 1, a.step))
            if starts[-1] != e - k:
                starts.append(e - k)
            for i, x in enumerate(starts):
                fa.write(f">{te}|{i}\n{g.fetch(f[0], x, x + k)}\n")
            rg.write(f"{te}\t{len(starts)}\n")
            n_reg += 1
            n_k += len(starts)
    print(f"te mappability: {n_reg} TE copies, {n_k} k-mers"
          f"{f'; {len(want)} te_id(s) not in te.bed' if want else ''}")


def cmd_score(a):
    unique = {}
    with open(a.sam) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            if int(f[1]) & 0x900:
                continue
            if "NH:i:1" in f[11:]:
                te = f[0].rsplit("|", 1)[0]
                unique[te] = unique.get(te, 0) + 1
    bins = {}
    with open(a.regions) as fh, open_write(a.out) as out:
        fh.readline()
        out.write("te_id\tn_kmers\tn_unique\tte_mappability\tte_mappability_bin\n")
        for line in fh:
            te, n = line.rstrip("\n").split("\t")
            n = int(n)
            m = unique.get(te, 0) / n
            b = "unique" if m >= UNIQUE else ("moderate" if m >= MODERATE else "repetitive")
            bins[b] = bins.get(b, 0) + 1
            out.write(f"{te}\t{n}\t{unique.get(te, 0)}\t{m:.3f}\t{b}\n")
    print("te mappability: " + ", ".join(f"{b}: {n}" for b, n in sorted(bins.items())) + f" -> {a.out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    k = sub.add_parser("kmers")
    k.add_argument("--tables", nargs="+", required=True, help="screen tables with a te_id column")
    k.add_argument("--te", required=True, help="results/reference/te.bed")
    k.add_argument("--star-index", required=True)
    k.add_argument("--k", type=int, default=50)
    k.add_argument("--step", type=int, default=10)
    k.add_argument("--fasta-out", required=True)
    k.add_argument("--regions-out", required=True)
    s = sub.add_parser("score")
    s.add_argument("--regions", required=True)
    s.add_argument("--sam", required=True)
    s.add_argument("--out", required=True)
    a = ap.parse_args()
    cmd_kmers(a) if a.cmd == "kmers" else cmd_score(a)


if __name__ == "__main__":
    main()
