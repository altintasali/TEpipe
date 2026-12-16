#!/usr/bin/env python3
"""Reads on what is new in each chimera row (rules/count_matrix.smk).

A chimera row of the count matrix is salmon's estimate for a transcript model
that is mostly the gene's own exons. Its count therefore moves with the gene
as well as with the chimera. This counts, per chimera row and sample, only
the fragments that touch the model's new part (count_matrix_reference.py
novel_parts.tsv): an aligned base on a stretch off the gene's annotated exons
(the TE exon, an extension, a retained intron), or a splice no GENCODE
transcript of the gene has. Such a fragment cannot be the gene's annotated
transcript.

From the sample's coordinate-sorted genome BAM (results/star): primary
alignments only (each fragment at its primary locus), not QC-failed; a
fragment is counted once per row however many of its reads or the row's
models it touches. Stranded libraries (--library forward | reverse): only
fragments on the model's strand; "no": either strand.

Writes --out: feature, fragments, splice_fragments (every chimera /
TE-transcript feature of --targets, 0 included). splice_fragments counts only
the fragments with a read spliced across one of the model's new junctions:
those only chimeras with that junction can produce, unlike a fragment that merely overlaps a
new stretch (pre-mRNA running into an intron, the TE copy's own
transcription, an annotated isoform's end running past its exon). A model
with no new junction (an extension, a retained intron) gets 0 there.
"""
import argparse
import collections
import os
import sys

import pandas as pd
import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def parse(field):
    if field in (".", ""):
        return []
    return [tuple(int(v) for v in x.split("-")) for x in field.split(",")]


def introns(read):
    out, pos = [], read.reference_start
    for op, n in read.cigartuples:
        if op == 3:  # N
            out.append((pos, pos + n))
        if op in (0, 2, 3, 7, 8):  # M D N = X consume the reference
            pos += n
    return out


def strand_of(read, library):
    s = "-" if read.is_reverse else "+"
    if read.is_read2:
        s = "+" if s == "-" else "-"
    if library == "reverse":
        s = "+" if s == "-" else "-"
    return s


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--parts", required=True, help="count_matrix_reference.py novel_parts.tsv")
    ap.add_argument("--targets", required=True, help="count_matrix_reference.py targets.tsv")
    ap.add_argument("--library", default="no", choices=["no", "forward", "reverse"])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    t2f = pd.read_csv(a.targets, sep="\t", dtype=str)
    t2f = t2f[t2f.kind.isin(["chimera", "te_transcript"])]
    features = list(dict.fromkeys(t2f.feature))
    feats_of = t2f.groupby("target_id").feature.agg(list).to_dict()
    parts = pd.read_csv(a.parts, sep="\t", dtype=str)

    frags = collections.defaultdict(set)
    spliced = collections.defaultdict(set)
    bam = pysam.AlignmentFile(a.bam)
    chroms = set(bam.references)

    def keep(read, strand):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail:
            return False
        return a.library == "no" or strand_of(read, a.library) == strand

    for r in parts.itertuples():
        fs = feats_of.get(r.model_id)
        if not fs or r.chrom not in chroms:
            continue
        hit, jhit = set(), set()
        for s, e in parse(r.segments):
            for read in bam.fetch(r.chrom, s, e):
                if keep(read, r.strand) and any(bs < e and be > s for bs, be in read.get_blocks()):
                    hit.add(read.query_name)
        for js, je in parse(r.junctions):
            for read in bam.fetch(r.chrom, js - 1, js):
                if keep(read, r.strand) and (js, je) in introns(read):
                    jhit.add(read.query_name)
        hit |= jhit
        for f in fs:
            frags[f] |= hit
            spliced[f] |= jhit

    with open(a.out, "w") as out:
        out.write("feature\tfragments\tsplice_fragments\n")
        for f in features:
            out.write(f"{f}\t{len(frags.get(f, ()))}\t{len(spliced.get(f, ()))}\n")


if __name__ == "__main__":
    main()
