#!/usr/bin/env python3
"""Classify StringTie-assembled transcripts as gene-TE chimera candidates,
using assembly structure rather than STAR chimeric-junction reads.

Complements chimera_chimeric_reads.smk's read-level chimera screen: STAR only
flags a junction as "chimeric" when a read can't be explained by one linear
(possibly spliced) alignment. A TE sitting just upstream of a gene that
splices into it via an ordinary, canonical, nearby intron aligns as a normal
spliced read and never reaches Chimeric.out.junction -- this script catches
that case instead, using StringTie's assembled transcript structure.

Method: for every multi-exon transcript in the merged StringTie GTF, exons
are ordered 5'->3' by the transcript's own strand, and every exon that holds
a TE is its own event (one output row each), typed by where it sits:
  1. the transcript's TSS falls inside a TE overlapping the first exon (see
     --require-tss-in-te below), and the first exon also overlaps an
     ANNOTATED transcript's first exon (--first-exons) -> a TE promoter the
     annotation already has: a chimera, but a known one, not a new
     TE-driven transcript -> annotated_promoter_embedded_te
  2. TSS-in-TE as above, a downstream exon overlaps an annotated gene exon,
     no annotated-first-exon match -> te_initiated; but if the first exon
     leaves at an annotated splice donor (same strand, +/- tolerance) ->
     the annotation's own splicing with only the 5' end in the TE (a
     5'-truncated assembly starting in an annotated exon that holds a TE,
     or an exon extended upstream into one) ->
     annotated_exon_extended_into_te. A TE-initiated transcript's junction
     out of the TE is new; leaving at an annotated donor made false
     te_initiated calls in testing.
  3. TSS-in-TE as above, no downstream exon matches any annotated gene ->
     te_initiated_intergenic (a fully novel, TE-driven transcript)
  4. last exon overlaps a TE, an earlier exon matches an annotated
     gene -> te_terminated (TE-overlapping last exon with no matching gene
     is not a real chimera -- nothing to terminate -- and is skipped);
     but if the TE (its part inside that last exon) lies inside an
     ANNOTATED transcript's last exon on the same strand (--last-exons) ->
     the gene's ordinary 3' end with a TE in its UTR ->
     annotated_terminal_exon_embedded_te (the 3' counterpart of 1.).
     Otherwise, if that last exon is entered at an annotated splice
     acceptor (same strand, +/- tolerance) -> the annotation's own splicing
     with only the 3' end running on into the TE (read-through past the
     gene end, intron retention, a longer 3' UTR) ->
     annotated_exon_extended_into_te. te_terminated needs the splice into
     the last exon to be new: annotated-acceptor extensions made most of
     the assembly screen's false te_terminated calls in testing.
     A last exon entered at an annotated splice is split in two
     (last_exon_parts): TEs that are annotated exon sequence (a TE in the
     annotated 3' UTR, named nearest the acceptor) and TEs with new sequence
     past the annotated end (named nearest the transcript's 3' end, the TE
     that supplies the new end) -- each part its own row.
  5. each internal exon (not first, not last) that overlaps a TE with bases
     that are not annotated exon sequence on the transcript's strand, and
     some other exon matches an annotated gene -> te_exonized (or
     te_intron_retained, below); an internal exon whose TE is all inside
     annotated exons (an ordinary annotated exon that contains a TE) ->
     annotated_internal_exon_embedded_te, the internal counterpart of 1. and 4.
  Last and internal exons must overlap the TE itself: the breakpoint
  tolerance applies to the TSS (first exon) only. With +/- tolerance an
  exon ending a few bp before a TE counted as TE-derived; that, and
  annotated internal exons containing a TE, made most of the assembly
  screen's false te_exonized calls in testing.
A transcript can so give several rows (one per TE-carrying exon or
last-exon part); downstream they are grouped by gene, TE and shape like any
other event. Earlier versions kept one event per transcript, checking the
first exon, then the last, then the internal ones: on a simulation a TE in
the 3' UTR then hid 42 of 100 retained introns holding a TE. Within one exon
(or part) one TE is named (order_te_hits); the rest are in te_hits_all.

--require-tss-in-te (config chimera.assembly.require_tss_in_te, default
true): by default, a first-exon TE overlap only counts toward
te_initiated/te_initiated_intergenic/annotated_promoter_embedded_te when the
transcript's own TSS (not just any part of its first exon) falls inside the
TE interval, +/- --breakpoint-tolerance. Without this, an ordinary gene with
a TE anywhere in its 5' UTR is indistinguishable from a real TE-driven
promoter. When a first-exon TE hit exists but fails the TSS gate, it is
treated exactly as if the first exon had no TE hit at all. Pass --no flag (omit the flag) to
restore the looser any-overlap behavior.

TE orientation: every classified row reports te_strand and
te_orientation_match (transcript strand vs. TE strand, "yes"/"no"/"NA") --
orientation matters for LTR-promoter chimeras, where the promoter only
drives transcription in the LTR's own orientation.

Single-exon transcripts overlapping a TE have no splice evidence to confirm
they connect to anything -> te_only, reported separately at lower
confidence rather than classified.

Reported classification (chimera_exon_context.shape and friends): the step
labels above say how a transcript was classified; the table reports them as
  chimera_type         te_initiated (steps 1-3; an annotated_exon_extended_
                       into_te or antisense call by the TE exon: the first
                       exon), te_terminated (step 4, or the TE in the last
                       exon), te_exonized (step 5, or an internal exon),
                       te_intron_retained (an internal TE exon whose status
                       question 2 below is no and that spans a whole
                       annotated intron the TE lies in), te_only (single
                       exon)
  chimera_status       for a sense call with a gene, te_exon_status() on the
                       TE exon (--annotated-introns): annotated when every
                       splice joining it to its neighbours is an annotated
                       intron AND its TE sequence is annotated exon
                       sequence; novel on a new splice; with known splices
                       but new TE sequence, novel for an internal exon and
                       extended for the first or last exon (its free end
                       runs past the annotated one into the TE).
                       te_initiated_intergenic is novel, the strand rule
                       antisense; "." for te_only
  replaces_gene_exons  yes when the matched gene has an exon wholly upstream
                       of the acceptor after the TE exon (te_initiated),
                       wholly downstream of the donor before it
                       (te_terminated) or inside an intron around the TE
                       exon (te_exonized, te_intron_retained); "." with no matched gene (the
                       intergenic te_initiated calls) or for antisense
  splice_site          "." (no junction is measured here; see
                       te_acceptor_distance_bp for a last-exon TE)

Reuses the same reference tracks the junction screen already builds
(results/reference/genes.bed, exons.bed, te.bed from annotation_to_bed.py),
plus first_exons.bed (also from annotation_to_bed.py) -- no new reference
files needed.

Ambiguity: like classify_chimera_chimeric_reads.py, the reported te_id/
matched_gene_id at a multi-copy/nested locus use the first hit -- the full
overlap set is preserved in te_hits_all/gene_hits_all for inspection.

Output columns (results/chimera/assembly/transcripts.tsv):
    transcript_id, gtf_gene_id, chrom, strand, n_exons,
    transcript_start, transcript_end (the whole assembled transcript's span),
    te_exon_start, te_exon_end (the SPECIFIC exon that overlaps the TE --
        not always the first exon; use this, not transcript_start/end, to
        jump straight to the breakpoint e.g. for an IGV track),
    te_id, te_subfamily, te_family, te_class, te_strand, te_overlap_exon_rank,
    te_hits_all, te_orientation_match (transcript strand vs. TE strand),
    matched_gene_id, matched_gene_strand, gene_hits_all, strand_match,
    chimera_type, chimera_status, replaces_gene_exons, splice_site,
    splice_site_distance_bp, te_acceptor_distance_bp

This step is ANNOTATE-ONLY like classify_chimera_chimeric_reads.py: nothing is
filtered here except -m/-c thresholds already applied by StringTie itself.
Apply your own per-sample expression / replicate-support filter downstream
(see quantify_chimera_assembly.py).

Usage:
  classify_chimera_assembly.py --gtf stringtie_merge.gtf \\
      --genes genes.bed --exons exons.bed --first-exons first_exons.bed \\
      --te te.bed \\
      --breakpoint-tolerance 5 --out candidates.tsv.gz
"""
import argparse
import bisect
import gzip
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chimera_exon_context import (
    ANNOTATED_EXON_EXTENSION,
    ANNOTATED_INTERNAL_EXON,
    ANNOTATED_PROMOTER,
    ANNOTATED_TERMINAL_EXON,
    ANTISENSE_TO_GENE,
    SHAPE_COLUMNS,
    load_gene_exon_positions,
    replaces_gene_exons_transcript,
    role_from_exon_rank,
    shape,
)
from gz_io import open_read, open_write

ATTR_RE = re.compile(r'(\w+) "([^"]*)"')


def parse_attrs(field):
    return dict(ATTR_RE.findall(field))


def load_bed(path, n_extra=0):
    """{chrom: (feats_sorted_by_start, running_max_end)} -- same interval
    index as classify_chimera_chimeric_reads.py's load_bed."""
    raw = {}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 6:
                continue
            chrom, start, end = cols[0], int(cols[1]), int(cols[2])
            extras = tuple(cols[3 : 6 + n_extra])
            raw.setdefault(chrom, []).append((start, end, extras))
    tracks = {}
    for chrom, feats in raw.items():
        feats.sort()
        running = float("-inf")
        max_end = []
        for _, e, _ in feats:
            running = max(running, e)
            max_end.append(running)
        tracks[chrom] = (feats, max_end)
    return tracks


def overlapping(track, chrom, start0, end0):
    if chrom not in track:
        return []
    feats, max_end = track[chrom]
    lo = bisect.bisect_right(max_end, start0)
    hits = []
    for i in range(lo, len(feats)):
        s, e, extras = feats[i]
        if s >= end0:
            break
        if e > start0:
            hits.append((s, e, extras))
    return hits


def load_transcripts(gtf_path):
    """{transcript_id: {"chrom", "strand", "gene_id", "exons": [(s, e), ...]}}
    Exons are returned in transcription order (5' -> 3'), using strand."""
    transcripts = {}
    opener = gzip.open if gtf_path.endswith(".gz") else open
    with opener(gtf_path, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "exon":
                continue
            chrom, start, end, strand = cols[0], int(cols[3]) - 1, int(cols[4]), cols[6]
            attrs = parse_attrs(cols[8])
            tid = attrs.get("transcript_id")
            if not tid:
                continue
            t = transcripts.setdefault(
                tid, {"chrom": chrom, "strand": strand,
                      "gene_id": attrs.get("gene_id", "."), "exons": []}
            )
            t["exons"].append((start, end))
    for t in transcripts.values():
        t["exons"].sort()
        if t["strand"] == "-":
            t["exons"].reverse()
    return transcripts


def orientation_match(transcript_strand, te_strand):
    """"yes"/"no" when both strands are known, else "NA" -- used for
    te_orientation_match, the LTR-promoter-relevant signal that compares the
    assembled transcript's strand to the TE's own strand (not the matched
    gene's, which strand_match already covers)."""
    if transcript_strand not in ("+", "-") or te_strand not in ("+", "-"):
        return "NA"
    return "yes" if transcript_strand == te_strand else "no"


def order_te_hits(hits, exon_s, exon_e, strand, anchor=None, tol=0,
                  by_distance=False):
    """TE hits for one exon, the one to NAME first, by `anchor`: the
    transcript's TSS for a first exon, the last exon's splice acceptor
    (its 5' boundary) for a last exon, None for an internal exon.

    First exon: a TE containing the TSS (+/- tol), then the most bases
    inside the exon, then on the transcript's own strand, then by
    coordinate. Last exon (by_distance): the TE nearest the acceptor, then
    the same tie-breaks. Internal exon: the most bases inside the exon.

    Hits are found with +/- breakpoint tolerance, so a transcript starting
    where two TEs meet hits both -- one running through the exon and one
    lying just outside it. Taking hits[0] (lowest coordinate) named the
    outside one on "+" transcripts: on a real 84-sample run 1,250 of 2,911
    multi-TE initiation calls named a different TE than this order does,
    969 of them a TE with <= 5 bp in the first exon (e.g. an L1 ending at
    an MT2_Mm LTR promoter's TSS named instead of the MT2_Mm).

    A last exon is often a long 3' UTR holding several TEs. What makes a
    transcript TE-terminated is the gene splicing INTO a TE-derived last
    exon, so the TE nearest the splice acceptor is named -- the one the
    junction-based screens see. On the same run, renamed terminal calls
    were found by the chimeric-reads or SJ screen 41-46% of the time with
    this pick, 6-19% with the lowest coordinate, and 7-15% with the TE at
    the transcript's 3' end."""
    def at_anchor(h):
        return anchor is not None and h[0] - tol <= anchor <= h[1] + tol
    def key(h):
        inside = max(0, min(h[1], exon_e) - max(h[0], exon_s))
        if by_distance:
            dist = 0 if at_anchor(h) else min(abs(anchor - h[0]), abs(anchor - h[1]))
            return (dist, -inside, h[2][2] != strand, h[0], h[1])
        return (not at_anchor(h), -inside, h[2][2] != strand, h[0], h[1])
    return sorted(hits, key=key)


def novel_te_bases(te_s, te_e, exon_s, exon_e, exons_track, chrom, strand):
    """Bases of the TE inside this exon that are not annotated exon sequence
    of a gene on `strand` (exons.bed): 0 when the TE part of the exon is
    already in the annotation."""
    s, e = max(te_s, exon_s), min(te_e, exon_e)
    if e <= s:
        return 0
    covered, pos = 0, s
    for a, b, ex in sorted(overlapping(exons_track, chrom, s, e)):
        if ex[2] != strand:
            continue
        a, b = max(a, pos), min(b, e)
        if b > a:
            covered += b - a
            pos = b
    return (e - s) - covered


def annotated_splice_site(exon_s, exon_e, strand, exons_track, chrom, tol,
                          side):
    """True if the exon's splice site on `side` -- "acceptor" (its 5'
    boundary: start on "+", end on "-") or "donor" (its 3' boundary: end on
    "+", start on "-") -- is the same boundary of an annotated exon on the
    same strand, +/- tol."""
    use_start = (side == "acceptor") == (strand == "+")
    pos = exon_s if use_start else exon_e
    for s, e, extra in overlapping(exons_track, chrom, pos - tol - 1, pos + tol + 1):
        if extra[2] == strand and abs((s if use_start else e) - pos) <= tol:
            return True
    return False


def load_introns(path):
    """{chrom: sorted [(start0, end0)]} of annotated GTF introns
    (annotated_introns.tsv.gz: 1-based inclusive intron_start/intron_end),
    as 0-based half-open intervals."""
    out = {}
    with open_read(path) as fh:
        next(fh, None)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3:
                out.setdefault(f[0], []).append((int(f[1]) - 1, int(f[2])))
    for v in out.values():
        v.sort()
    return out


def splices_annotated(ex, k, chrom, introns, tol, skip=()):
    """True when every splice joining exon ex[k] (transcript order) to its
    neighbours is an annotated GTF intron, +/- tol on both ends (assembled
    exon ends can differ from the annotated ones by a few bp). Splices to
    the neighbours whose indices are in `skip` are not asked about."""
    chrom_introns = introns.get(chrom, [])

    def annotated_intron(i_s, i_e):
        i = bisect.bisect_left(chrom_introns, (i_s - tol,))
        while i < len(chrom_introns) and chrom_introns[i][0] <= i_s + tol:
            if abs(chrom_introns[i][1] - i_e) <= tol:
                return True
            i += 1
        return False

    for j in (k - 1, k + 1):
        if 0 <= j < len(ex) and j not in skip:
            a, b = sorted([ex[j], ex[k]])
            if not annotated_intron(a[1], b[0]):
                return False
    return True


def last_exon_parts(hits, ex, chrom, strand, gene_strand, exons_track, introns,
                    tol):
    """The last exon's TE hits (ordered nearest the splice acceptor first)
    split into the parts that each name one TE.

    A last exon entered at a NEW splice is one part: the gene splicing into
    a TE, named by the TE nearest the acceptor. A last exon entered at an
    annotated splice (sense to the gene) is the gene's own last exon with
    possibly a longer 3' end, and has up to two parts:
      annotated part  TEs that are all annotated exon sequence (a TE in the
                      annotated 3' UTR), nearest the acceptor first
                      -> te_terminated annotated
      new part        TEs with new sequence past the annotated end, the TE
                      nearest the transcript's 3' end first: the TE that
                      supplies the new end -> te_terminated extended
    Naming only the TE nearest the acceptor hid the extension: on a
    simulation, 87 of 100 read-through extensions into a TE named a TE in
    the annotated UTR or one nearer the gene instead."""
    if (gene_strand != strand or not introns
            or not splices_annotated(ex, len(ex) - 1, chrom, introns, tol)):
        return [hits]
    last_s, last_e = ex[-1]
    old, new = [], []
    for h in hits:
        n = novel_te_bases(h[0], h[1], last_s, last_e, exons_track, chrom, strand)
        (new if n > tol else old).append(h)
    if new:
        new = order_te_hits(new, last_s, last_e, strand,
                            anchor=last_s if strand == "-" else last_e, tol=tol,
                            by_distance=True)
    return [p for p in (old, new) if p]


def last_exon_label(hits, last_s, last_e, strand, last_exons_track, exons_track,
                    chrom, tol):
    """The screen's label for a last-exon part (hits): the 3' counterpart of
    annotated_promoter_embedded_te when a TE sits INSIDE a same-strand
    annotated last exon (the TE portion within this transcript's last exon
    overlaps it) -- the gene's ordinary 3' end with a TE in its UTR, not a
    new TE-terminated transcript. Not merely the transcript's last exon
    overlapping one: testing exon overlap alone swept 82% of te_terminated
    calls into this class on a real run, vs 43% with the TE in an ordinary
    UTR. A transcript that runs PAST an annotated exon's end into a TE is
    told apart by its splice acceptor instead: an annotated acceptor is the
    annotation's own splicing with a longer 3' end
    (annotated_exon_extended_into_te), a new one a splice into the TE
    (te_terminated)."""
    if last_exons_track is not None:
        for ts_, te_, _ex in hits:
            seg_s = max(ts_, last_s - tol)
            seg_e = min(te_, last_e + tol)
            if seg_e <= seg_s:
                continue
            if any(h[2][2] == strand for h in overlapping(
                    last_exons_track, chrom, seg_s, seg_e)):
                return ANNOTATED_TERMINAL_EXON
    if annotated_splice_site(last_s, last_e, strand, exons_track, chrom, tol,
                             "acceptor"):
        return ANNOTATED_EXON_EXTENSION
    return "te_terminated"


def te_exon_status(ex, k, chrom, strand, te_seg, introns, exons_track, tol,
                   te_exons=()):
    """chimera_status (and, for a retained intron, the type) of the TE exon
    ex[k] (transcript order) of a sense gene-TE call, by two questions:
      1. is every splice joining it to its neighbours an annotated intron?
      2. is the TE sequence in it already annotated exon sequence?
    Returns (status, retained_intron):
      no to 1                      -> novel
      yes to both                  -> annotated
      yes to 1, no to 2, internal  -> novel; retained_intron when the exon
                                      spans a whole annotated intron the TE
                                      lies in (te_intron_retained)
      yes to 1, no to 2, first or last exon -> extended (the exon's free end
                                      runs past the annotated one into the TE)
    te_exons: indices of the transcript's other TE-carrying exons (each its
    own row). When this exon's TE is all annotated exon sequence, a new
    splice to one of them is that exon's event, not this one's: it is not
    asked about, so an annotated TE exon next to a new TE exon stays
    annotated instead of being called novel a second time."""
    s, e = ex[k]
    chrom_introns = introns.get(chrom, [])
    annotated_te = novel_te_bases(te_seg[0], te_seg[1], s, e, exons_track, chrom,
                                  strand) <= tol
    if not splices_annotated(ex, k, chrom, introns, tol,
                             skip=te_exons if annotated_te else ()):
        return "novel", False
    if annotated_te:
        return "annotated", False
    if 0 < k < len(ex) - 1:
        i = bisect.bisect_left(chrom_introns, (s,))
        while i < len(chrom_introns) and chrom_introns[i][0] < e:
            i_s, i_e = chrom_introns[i]
            if i_e <= e and i_s < te_seg[1] and te_seg[0] < i_e:
                return "novel", True
            i += 1
        return "novel", False
    return "extended", False


def find_gene_match(exons, exclude_rank, exons_track, chrom, tol,
                    transcript_strand="."):
    """The annotated gene this transcript's exons (transcription order,
    skipping exclude_rank) land on. Returns (gene_id, gene_strand,
    all_hit_ids) or (".", ".", []).

    A gene on the transcript's own strand wins: the first exon hitting a
    same-strand gene decides. Only when no exon hits a same-strand gene does
    the first exon with ANY gene hit decide (old behaviour), and the caller
    then types the call antisense_to_gene. Previously the first hit of any
    strand won, so a transcript through two overlapping genes on opposite
    strands could be matched to the wrong one."""
    first_any = None
    for rank, (s, e) in enumerate(exons, start=1):
        if rank == exclude_rank:
            continue
        hits = overlapping(exons_track, chrom, s - tol, e + tol)
        if not hits:
            continue
        all_ids = sorted({h[2][0] for h in hits})
        if transcript_strand in ("+", "-"):
            same = [h for h in hits if h[2][2] == transcript_strand]
            if same:
                return same[0][2][0], same[0][2][2], all_ids
        if first_any is None:
            first_any = (hits[0][2][0], hits[0][2][2], all_ids)
            if transcript_strand not in ("+", "-"):
                return first_any
    return first_any if first_any is not None else (".", ".", [])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True, help="StringTie merged/assembled GTF")
    ap.add_argument("--genes", required=True, help="results/reference/genes.bed")
    ap.add_argument("--exons", required=True, help="results/reference/exons.bed")
    ap.add_argument("--first-exons", required=True,
                     help="results/reference/first_exons.bed")
    ap.add_argument("--last-exons", default=None,
                     help="results/reference/last_exons.bed "
                     "(annotation_splice_features.py). A TE-overlapping last "
                     "exon that overlaps an annotated last exon on the same "
                     "strand is typed annotated_terminal_exon_embedded_te "
                     "instead of te_terminated. Omitted -> not checked.")
    ap.add_argument("--te", required=True, help="results/reference/te.bed")
    ap.add_argument("--annotated-introns", default=None,
                     help="results/reference/annotated_introns.tsv.gz: sets "
                     "chimera_status by te_exon_status(). Omitted -> every "
                     "splice counts as new, so no call is annotated or "
                     "extended.")
    ap.add_argument("--breakpoint-tolerance", type=int, default=0)
    ap.add_argument("--min-exons-for-splice-call", type=int, default=2)
    ap.add_argument("--require-tss-in-te", action="store_true",
                     help="Only call te_initiated when the transcript's own "
                          "TSS falls inside the TE, not merely its first "
                          "exon (config chimera.assembly.require_tss_in_te).")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    exons_track = load_bed(args.exons)
    first_exons_track = load_bed(args.first_exons)
    last_exons_track = load_bed(args.last_exons) if args.last_exons else None
    te = load_bed(args.te, n_extra=3)
    tol = max(args.breakpoint_tolerance, 0)

    transcripts = load_transcripts(args.gtf)
    gene_exon_positions = load_gene_exon_positions(args.exons)
    introns = load_introns(args.annotated_introns) if args.annotated_introns else {}

    header = [
        "transcript_id", "gtf_gene_id", "chrom", "strand", "n_exons",
        "transcript_start", "transcript_end",
        "te_exon_start", "te_exon_end",
        "te_id", "te_subfamily", "te_family", "te_class", "te_strand",
        "te_overlap_exon_rank", "te_hits_all", "te_orientation_match",
        "matched_gene_id", "matched_gene_strand", "gene_hits_all", "strand_match",
        *SHAPE_COLUMNS, "te_acceptor_distance_bp",
    ]
    rows = []

    for tid, t in transcripts.items():
        ex = t["exons"]
        chrom, strand = t["chrom"], t["strand"]
        n_exons = len(ex)

        transcript_start = min(s for s, _ in ex)
        transcript_end = max(e for _, e in ex)

        if n_exons < args.min_exons_for_splice_call or strand not in ("+", "-"):
            for s, e in ex:
                hits = overlapping(te, chrom, s - tol, e + tol)
                if hits:
                    te_id, _, te_strand, te_fam, te_cls, te_sub = hits[0][2]
                    te_all = sorted({h[2][0] for h in hits})
                    rows.append([
                        tid, t["gene_id"], chrom, strand or ".", n_exons,
                        transcript_start, transcript_end, s, e,
                        te_id, te_sub, te_fam, te_cls, te_strand, 1,
                        ",".join(te_all), orientation_match(strand, te_strand),
                        ".", ".", "", "NA", "te_only", ".", ".", ".", ".", ".",
                    ])
                    break
            continue

        first_s, first_e = ex[0]
        last_s, last_e = ex[-1]
        te_first_hits = overlapping(te, chrom, first_s - tol, first_e + tol)
        # last exon: the TE must overlap the exon itself (no tolerance)
        te_last_hits = overlapping(te, chrom, last_s, last_e)

        # TSS = the transcript's own 5' boundary, which is first_s on "+" and
        # first_e on "-" (ex[0] is already the 5'-most exon). Gate first-exon
        # TE evidence on the TSS actually falling inside the TE, not merely
        # any overlap with the exon -- an ordinary gene with a TE anywhere in
        # its 5' UTR would otherwise also qualify. See --require-tss-in-te.
        te_first_hits_init = te_first_hits
        if args.require_tss_in_te and te_first_hits:
            tss = first_e if strand == "-" else first_s
            te_first_hits_init = [
                h for h in te_first_hits if h[0] - tol <= tss <= h[1] + tol
            ]
        te_first_hits_init = order_te_hits(
            te_first_hits_init, first_s, first_e, strand,
            anchor=first_e if strand == "-" else first_s, tol=tol)
        te_last_hits = order_te_hits(
            te_last_hits, last_s, last_e, strand,
            anchor=last_e if strand == "-" else last_s, tol=tol,
            by_distance=True)

        # Every exon holding a TE is its own event (one row each), so a
        # transcript with a TE at its start, in a retained intron and in its
        # 3' UTR reports all three. events: (rank, hits ordered with the TE
        # to name first, label, gene match).
        events = []

        if te_first_hits_init:
            gene = find_gene_match(ex, 1, exons_track, chrom, tol, strand)
            if overlapping(first_exons_track, chrom, first_s - tol, first_e + tol):
                # First exon lines up with a KNOWN transcript's own first
                # exon -- an annotated promoter with an embedded TE, not a
                # novel TE-driven transcript.
                label = ANNOTATED_PROMOTER
            elif gene[0] == ".":
                label = "te_initiated_intergenic"
            elif annotated_splice_site(first_s, first_e, strand, exons_track,
                                       chrom, tol, "donor"):
                # The TE first exon leaves at an annotated donor: the
                # annotation's own splicing with only the 5' end new -- a
                # 5'-truncated assembly of the gene starting in an annotated
                # internal exon that holds a TE, not a TE-initiated
                # transcript (its junction out of the TE is new).
                label = ANNOTATED_EXON_EXTENSION
            else:
                label = "te_initiated"
            events.append((1, te_first_hits_init, label, gene))

        if te_last_hits:
            gene = find_gene_match(ex, n_exons, exons_track, chrom, tol, strand)
            # no earlier exon matches a known gene: nothing to terminate, not
            # a real chimera -- skipped.
            if gene[0] != ".":
                for part in last_exon_parts(te_last_hits, ex, chrom, strand, gene[1],
                                            exons_track, introns, tol):
                    events.append((n_exons, part,
                                   last_exon_label(part, last_s, last_e, strand,
                                                   last_exons_track, exons_track,
                                                   chrom, tol),
                                   gene))

        for rank, (s, e) in enumerate(ex[1:-1], start=2):
            hits = order_te_hits(overlapping(te, chrom, s, e), s, e, strand)
            if not hits:
                continue
            # more than `tol` new bases: assembled exon ends can differ
            # from the annotated ones by a few bp. An exon whose TE is all
            # annotated exon sequence is annotated_internal_exon_embedded_te.
            novel = [h for h in hits if novel_te_bases(
                h[0], h[1], s, e, exons_track, chrom, strand) > tol]
            events.append((rank, novel or hits,
                           "te_exonized" if novel else ANNOTATED_INTERNAL_EXON,
                           find_gene_match(ex, rank, exons_track, chrom, tol, strand)))

        event_exons = {rank - 1 for rank, _, _, _ in events}
        for te_rank, hits, chimera_type, gene in events:
            matched_gene_id, matched_gene_strand, gene_hits_all = gene
            te_exon_s, te_exon_e = ex[te_rank - 1]
            te_seg = hits[0][:2]
            te_id, _, te_strand, te_fam, te_cls, te_sub = hits[0][2]
            te_hits_all = sorted({h[2][0] for h in hits})

            strand_match = "NA"
            if matched_gene_strand not in (".", None):
                strand_match = "yes" if strand == matched_gene_strand else "no"

            # Strand rule: an assembled transcript on the strand opposite its
            # matched gene is antisense transcription through that gene's exon,
            # not a TE-initiated/terminated/exonized version of the gene (nor
            # the gene's own promoter). On a real 4-sample run these were the
            # te_initiated calls with the TE downstream of the whole gene and
            # the te_terminated calls with it upstream.
            if strand_match == "no" and chimera_type in (
                    "te_initiated", "te_terminated", "te_exonized",
                    ANNOTATED_PROMOTER, ANNOTATED_TERMINAL_EXON,
                    ANNOTATED_INTERNAL_EXON, ANNOTATED_EXON_EXTENSION):
                chimera_type = ANTISENSE_TO_GENE

            # TE in the LAST exon: how far the named TE sits from that exon's
            # splice acceptor (its 5' boundary). 0 = the TE takes the splice;
            # "." for a TE in any other exon. A signal, not a filter: on a real
            # 84-sample run, TEs 6-200 bp past the acceptor were 63-68% sense to
            # the transcript (a TE supplying the 3' end), those beyond ~500 bp
            # at background (a TE sitting in a long 3' UTR).
            acceptor_distance = "."
            if te_rank == n_exons:
                acc = last_e if strand == "-" else last_s
                b_s, b_e = te_seg
                acceptor_distance = (0 if b_s - tol <= acc <= b_e + tol
                                     else min(abs(acc - b_s), abs(acc - b_e)))
            ctype, status = shape(chimera_type, role_from_exon_rank(te_rank, n_exons))
            # The screen's own labels pick the type; the status is decided here,
            # by the same two questions for every type (te_exon_status). A
            # transcript with no gene keeps novel.
            if status in ("novel", "annotated") and matched_gene_id != ".":
                status, retained = te_exon_status(ex, te_rank - 1, chrom, strand, te_seg,
                                                  introns, exons_track, tol,
                                                  event_exons - {te_rank - 1})
                if retained:
                    ctype = "te_intron_retained"
            rows.append([
                tid, t["gene_id"], chrom, strand, n_exons,
                transcript_start, transcript_end, te_exon_s, te_exon_e,
                te_id, te_sub, te_fam, te_cls, te_strand, te_rank,
                ",".join(te_hits_all), orientation_match(strand, te_strand),
                matched_gene_id, matched_gene_strand, ",".join(gene_hits_all), strand_match,
                ctype, status,
                replaces_gene_exons_transcript(gene_exon_positions, matched_gene_id, ctype, status,
                                               matched_gene_strand, sorted(ex), te_rank),
                ".", ".", acceptor_distance,
            ])

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open_write(args.out) as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(str(x) for x in row) + "\n")

    print(f"{len(rows)} TE-related transcript events from {args.gtf}")


if __name__ == "__main__":
    main()
