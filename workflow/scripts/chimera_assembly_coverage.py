#!/usr/bin/env python3
"""Read coverage behind the assembly screen's rows.

StringTie builds a transcript from coverage, so an assembled exon can come
from pre-mRNA (reads across a whole intron). One number per row, measured on
the screen's own BAMs, helps tell this apart from a real TE exon:

  te_cov_vs_intron  depth over the TE part of the exon / depth over the
                    gene's nearby intronic sequence (its pre-mRNA level).
                    A TE exon in mature mRNA sits far above that background;
                    pre-mRNA puts the TE level with it (ratio near 1).

Depth is mean per-base depth from `samtools depth` (reads that cover the
base; a spliced read does not count over the intron it skips), on both
strands. One streaming pass per sample over the merged regions: bedcov's
per-region fetch re-reads every spliced read crossing a region, hours on a
deep library. Each row reports the sample with the most reads over its TE part.
Intronic background: up to 20 kb of the gene's intronic sequence (not in any
annotated exon), nearest to the TE exon first.

  regions  transcripts.tsv.gz + reference BEDs -> regions BED (name = row:kind)
           and --merged (the same, merged, for samtools depth -b)
  sum      `samtools depth -a -b merged` on stdin -> per-region depth sums
           (chrom, start, end, name, sum: samtools bedcov's layout)
  combine  regions BED + per-sample sums -> per-row column
"""
import argparse
import array
import bisect
import collections
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gz_io import open_read, open_write

STATUSES = ("novel", "extended", "antisense")
BG_BP = 20_000   # intronic background per row, nearest first
MIN_TE_BP = 20   # TE part shorter than this: no te_cov_vs_intron
BG_FLOOR = 0.1   # depth floor for the background (no intronic reads)
KEY = ("transcript_id", "te_id", "chimera_type", "chimera_status",
       "te_exon_start", "te_exon_end")


def rows(path):
    with open_read(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(head, line.rstrip("\n").split("\t")))


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def intronic_background(gs, ge, chrom_exons, starts, xs, xe):
    """Gene [gs, ge) minus every annotated exon and the TE exon, nearest to
    [xs, xe) first, up to BG_BP."""
    # exons sorted by start; one starting up to 200 kb before the gene can
    # still reach into it
    cuts = [(xs, xe)]
    for s, e in chrom_exons[bisect.bisect_left(starts, gs - 200_000):]:
        if s >= ge:
            break
        if e > gs:
            cuts.append((s, e))
    free, pos = [], gs
    for s, e in merge(cuts):
        if s > pos:
            free.append((pos, min(s, ge)))
        pos = max(pos, e)
        if pos >= ge:
            break
    if pos < ge:
        free.append((pos, ge))
    free = [(s, e) for s, e in free if e > s]
    def dist(iv):
        return 0 if iv[0] < xe and iv[1] > xs else min(abs(iv[0] - xe), abs(xs - iv[1]))
    out, left = [], BG_BP
    for s, e in sorted(free, key=dist):
        if left <= 0:
            break
        if e - s > left:  # keep the end nearest the TE exon
            s, e = (s, s + left) if s >= xe else (e - left, e)
        out.append((s, e))
        left -= e - s
    return out


def regions(args):
    genes, chrom_exons = {}, collections.defaultdict(list)
    for line in open_read(args.genes):
        c, s, e, g = line.split("\t")[:4]
        genes[g] = (c, int(s), int(e))
    for line in open_read(args.exons):
        c, s, e, g = line.split("\t")[:4]
        chrom_exons[c].append((int(s), int(e)))
    for c in chrom_exons:
        chrom_exons[c].sort()
    starts = {c: [s for s, _ in v] for c, v in chrom_exons.items()}
    te = {}
    for line in open_read(args.te):
        f = line.split("\t")
        te[f[3]] = (int(f[1]), int(f[2]))

    spans = collections.defaultdict(list)
    with open_write(args.out) as out:
        for i, r in enumerate(rows(args.transcripts)):
            g = r.get("matched_gene_id", ".")
            if r.get("chimera_status") not in STATUSES or g not in genes or r["te_id"] not in te:
                continue
            c, gs, ge = genes[g]
            if c != r["chrom"]:
                continue
            xs, xe = int(r["te_exon_start"]), int(r["te_exon_end"])
            # te_exon_start is 1-based (GTF); BED below is 0-based half-open
            xs -= 1
            ts, tend = te[r["te_id"]]
            reg = []
            s, e = max(xs, ts), min(xe, tend)
            if e - s >= MIN_TE_BP:
                reg.append(("te", s, e))
                for bs, be in intronic_background(gs, ge, chrom_exons[c], starts[c], xs, xe):
                    reg.append(("bg", bs, be))
            for kind, s, e in reg:
                if e > s:
                    out.write(f"{c}\t{s}\t{e}\t{i}:{kind}\n")
                    spans[c].append((s, e))
    with open_write(args.merged) as out:
        for c in sorted(spans):
            for s, e in merge(spans[c]):
                out.write(f"{c}\t{s}\t{e}\n")


def depth_sums(args):
    by_chrom = collections.defaultdict(list)
    with open_read(args.regions) as fh:
        for line in fh:
            c, s, e, name = line.rstrip("\n").split("\t")[:4]
            by_chrom[c].append((int(s), int(e), name))
    out = sys.stdout

    def flush(c, pos, cum):
        # pos: 1-based positions in order; cum[i]: depth summed over pos[:i]
        for s, e, name in by_chrom.pop(c, ()):
            # 0-based [s, e) -> 1-based positions s+1 .. e
            i, j = bisect.bisect_left(pos, s + 1), bisect.bisect_right(pos, e)
            out.write(f"{c}\t{s}\t{e}\t{name}\t{cum[j] - cum[i]}\n")

    chrom, pos, cum = None, array.array("l"), array.array("q", [0])
    for line in sys.stdin:
        c, p, d = line.split("\t")[:3]
        if c != chrom:
            if chrom is not None:
                flush(chrom, pos, cum)
            chrom, pos, cum = c, array.array("l"), array.array("q", [0])
        pos.append(int(p))
        cum.append(cum[-1] + int(d))
    if chrom is not None:
        flush(chrom, pos, cum)
    for c in list(by_chrom):  # no line at all for these (not in the BAM)
        flush(c, array.array("l"), array.array("q", [0]))


def combine(args):
    # per-sample mean depth per (row, kind)
    per = []
    for path in args.bedcov:
        tot, ln = collections.defaultdict(float), collections.defaultdict(int)
        with open_read(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                tot[f[3]] += float(f[4])
                ln[f[3]] += int(f[2]) - int(f[1])
        per.append({k: tot[k] / ln[k] for k in tot if ln[k]})
    ids = set()
    with open_read(args.regions) as fh:
        for line in fh:
            ids.add(int(line.split("\t")[3].split(":")[0]))

    with open_write(args.out) as out:
        out.write("\t".join(KEY + ("te_depth", "intron_depth", "te_cov_vs_intron")) + "\n")
        for i, r in enumerate(rows(args.transcripts)):
            if i not in ids:
                continue
            k = f"{i}:"
            best = max(per, key=lambda d: d.get(k + "te", -1), default={})
            t, bg = best.get(k + "te"), best.get(k + "bg")
            ratio = "." if t is None or bg is None else round(t / max(bg, BG_FLOOR), 1)
            def fmt(x):
                return "." if x is None else round(x, 2)
            out.write("\t".join([r[c] for c in KEY] + [str(fmt(t)), str(fmt(bg)),
                                                      str(ratio)]) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("regions")
    a.add_argument("--transcripts", required=True)
    a.add_argument("--genes", required=True)
    a.add_argument("--exons", required=True)
    a.add_argument("--te", required=True)
    a.add_argument("--out", required=True)
    a.add_argument("--merged", required=True)
    d = sub.add_parser("sum")
    d.add_argument("--regions", required=True)
    b = sub.add_parser("combine")
    b.add_argument("--transcripts", required=True)
    b.add_argument("--regions", required=True)
    b.add_argument("--bedcov", nargs="+", required=True)
    b.add_argument("--out", required=True)
    args = ap.parse_args()
    {"regions": regions, "sum": depth_sums, "combine": combine}[args.cmd](args)


if __name__ == "__main__":
    main()
