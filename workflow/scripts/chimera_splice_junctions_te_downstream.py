#!/usr/bin/env python3
"""Name the TE behind a junction that splices just past it -- the
splice-junction screen's second route to te_terminated (--route downstream)
and to te_initiated (--route upstream).

A gene -> TE junction (the SJ screen's ordinary route) needs the acceptor on
the TE itself, a TE -> gene junction the donor on it. Many transcripts
instead splice at a new exon a few hundred bp from the TE:

  downstream  a new last exon whose acceptor lies just upstream of a TE that
              supplies the 3' end: classified gene_to_other (acceptor on no
              annotated exon and no TE), typed te_terminated here
  upstream    a new first exon that starts in a TE and splices out at a
              donor a few hundred bp past it: classified other_to_gene
              (donor on no annotated exon and no TE), typed te_initiated

so no TE is named. This script names it:

  1. junctions with that direction, not an annotated intron, not
     direction-ambiguous, with >= --min-reads unique reads summed over the
     samples;
  2. the nearest TE copy wholly beyond the new splice site (downstream of
     the acceptor / upstream of the donor, in transcript direction, either
     TE strand) within --max-distance bp;
  3. read coverage, pooled over the samples' coordinate-sorted BAMs, must
     show one transcript running between the splice site and the TE: no
     position between them below --min-gap-depth, and the TE's mean depth
     at least --min-te-exon-ratio x the mean depth of the 50 bp of the new
     exon next to the splice site.

Step 3 is what makes the route specific: TEs are dense enough that most
novel splice sites have one within 2 kb, so distance alone says little;
reads running between the exon and the TE say the transcript continues there.

Output (one row per passing junction): event_id, te_id, te_subfamily,
te_family, te_class, te_<route>_distance_bp, exon_depth, gap_min_depth,
te_depth. chimera_splice_junctions_counts.py --te-downstream / --te-upstream
merges it into all_events / te-gene-junctions (direction
gene_to_te_downstream / te_upstream_to_gene), so the counts matrices and
candidates.tsv.gz carry these calls like any other junction.

Usage:
  chimera_splice_junctions_te_downstream.py --route downstream \\
      --tables per_sample/*_junctions.tsv.gz \\
      --te-bed results/reference/te.bed --bams results/star/*_Aligned.sortedByCoord.out.bam \\
      --max-distance 2000 --min-reads 5 --min-te-exon-ratio 0.5 --min-gap-depth 1 \\
      --out results/chimera/splice_junctions/te_downstream_events.tsv.gz
"""
import argparse
import bisect
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gz_io import open_read, open_write  # noqa: E402

EXON_WINDOW = 50
DIRECTION = {"downstream": "gene_to_other", "upstream": "other_to_gene"}


def load_candidates(tables, min_reads, route="downstream"):
    """Unannotated, unambiguous junctions of the route's direction with >=
    min_reads unique reads summed over samples: {event_id: (chrom, strand,
    site)}. site is 1-based: downstream, the acceptor (the first (+) or last
    (-) base of the new exon); upstream, the donor (the last (+) or first (-)
    base of the new exon)."""
    reads = defaultdict(int)
    info = {}
    for path in tables:
        with open_read(path) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(header, line.rstrip("\n").split("\t")))
                # gtf_annotated_intron is NA when the classifier had no intron list
                if (r.get("direction") != DIRECTION[route] or r.get("gtf_annotated_intron") == "yes"
                        or r.get("direction_ambiguous") != "no"):
                    continue
                eid = r["event_id"]
                reads[eid] += int(r.get("unique_reads") or 0)
                if eid not in info:
                    strand = r.get("transcript_strand")
                    if strand not in ("+", "-"):
                        strand = r.get("strand")
                    if strand not in ("+", "-"):
                        continue
                    s, e = int(r["intron_start"]), int(r["intron_end"])
                    if route == "downstream":
                        info[eid] = (r["chrom"], strand, e + 1 if strand == "+" else s - 1)
                    else:
                        info[eid] = (r["chrom"], strand, s - 1 if strand == "+" else e + 1)
    return {eid: v for eid, v in info.items() if reads[eid] >= min_reads}


def load_te_index(path):
    """Per chrom: TE copies (1-based start, end, te_id, subfamily, family,
    class) sorted by start, and the same sorted by end."""
    by_chrom = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or line.startswith(("#", "track")):
                continue
            # te.bed: chrom, start (0-based), end, te_id, score, strand,
            # family, class, subfamily
            by_chrom[f[0]].append((int(f[1]) + 1, int(f[2]), f[3], f[8], f[6], f[7]))
    idx = {}
    for c, v in by_chrom.items():
        s = sorted(v)
        e = sorted(v, key=lambda x: x[1])
        idx[c] = (s, [x[0] for x in s], e, [x[1] for x in e])
    return idx


def nearest_downstream(idx, chrom, strand, acc, max_distance):
    """(te, distance) for the nearest TE wholly downstream of acc, or None."""
    if chrom not in idx:
        return None
    s, starts, e, ends = idx[chrom]
    if strand == "+":
        i = bisect.bisect_right(starts, acc)
        if i < len(s) and s[i][0] - acc <= max_distance:
            return s[i], s[i][0] - acc
    else:
        i = bisect.bisect_left(ends, acc) - 1
        if i >= 0 and acc - e[i][1] <= max_distance:
            return e[i], acc - e[i][1]
    return None


def nearest_upstream(idx, chrom, strand, donor, max_distance):
    """(te, distance) for the nearest TE wholly upstream of donor, or None."""
    if chrom not in idx:
        return None
    s, starts, e, ends = idx[chrom]
    if strand == "+":
        i = bisect.bisect_left(ends, donor) - 1
        if i >= 0 and donor - e[i][1] <= max_distance:
            return e[i], donor - e[i][1]
    else:
        i = bisect.bisect_right(starts, donor)
        if i < len(s) and s[i][0] - donor <= max_distance:
            return s[i], s[i][0] - donor
    return None


def make_depth(bams):
    import numpy as np  # imported here: the module stays importable without them
    import pysam
    handles = [pysam.AlignmentFile(p) for p in bams]

    def keep(read):
        return not (read.is_secondary or read.is_supplementary or read.is_unmapped
                    or read.is_duplicate or read.is_qcfail)

    def depth(chrom, start1, end1):
        """Per-base depth over [start1, end1] (1-based, inclusive), pooled."""
        n = end1 - start1 + 1
        d = np.zeros(max(n, 0), dtype=np.int64)
        if n <= 0:
            return d
        for h in handles:
            if chrom not in h.references:
                continue
            cov = h.count_coverage(chrom, start1 - 1, end1, quality_threshold=0, read_callback=keep)
            d += np.asarray(cov, dtype=np.int64).sum(axis=0)[:n]
        return d
    return depth


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--route", choices=("downstream", "upstream"), default="downstream")
    ap.add_argument("--tables", required=True, nargs="+", help="per-sample *_junctions.tsv.gz")
    ap.add_argument("--te-bed", required=True)
    ap.add_argument("--bams", required=True, nargs="+", help="coordinate-sorted, indexed")
    ap.add_argument("--max-distance", type=int, default=2000)
    ap.add_argument("--min-reads", type=int, default=5)
    ap.add_argument("--min-te-exon-ratio", type=float, default=0.5)
    ap.add_argument("--min-gap-depth", type=float, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    cands = load_candidates(a.tables, a.min_reads, a.route)
    down = a.route == "downstream"
    nearest = nearest_downstream if down else nearest_upstream
    tes = load_te_index(a.te_bed)
    depth = make_depth(a.bams) if cands else None
    n_te = 0
    rows = []
    for eid in sorted(cands):
        chrom, strand, site = cands[eid]
        hit = nearest(tes, chrom, strand, site, a.max_distance)
        if not hit:
            continue
        n_te += 1
        (ts, te_end, te_id, subfamily, family, te_class), dist = hit
        # the new exon's 50 bp next to the splice site, and the stretch
        # between that site and the TE
        if down and strand == "+":
            exon, gap = depth(chrom, site, site + EXON_WINDOW - 1), depth(chrom, site, ts - 1)
        elif down:
            exon, gap = depth(chrom, site - EXON_WINDOW + 1, site), depth(chrom, te_end + 1, site)
        elif strand == "+":
            exon, gap = depth(chrom, site - EXON_WINDOW + 1, site), depth(chrom, te_end + 1, site)
        else:
            exon, gap = depth(chrom, site, site + EXON_WINDOW - 1), depth(chrom, site, ts - 1)
        te = depth(chrom, ts, te_end)
        exon_d = float(exon.mean()) if len(exon) else 0.0
        gap_min = float(gap.min()) if len(gap) else float(exon.min()) if len(exon) else 0.0
        te_d = float(te.mean()) if len(te) else 0.0
        if gap_min >= a.min_gap_depth and te_d >= a.min_te_exon_ratio * exon_d and te_d > 0:
            rows.append([eid, te_id, subfamily, family, te_class, dist,
                         f"{exon_d:.1f}", f"{gap_min:.0f}", f"{te_d:.1f}"])

    with open_write(a.out) as fh:
        fh.write("\t".join(["event_id", "te_id", "te_subfamily", "te_family", "te_class",
                             f"te_{a.route}_distance_bp", "exon_depth", "gap_min_depth",
                             "te_depth"]) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print(f"{len(cands)} {DIRECTION[a.route]} junctions with >= {a.min_reads} reads; {n_te} with a TE "
          f"within {a.max_distance} bp {a.route}; {len(rows)} with coverage running to it -> {a.out}")


if __name__ == "__main__":
    main()
