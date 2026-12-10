#!/usr/bin/env python3
"""One unified gene-TE chimera table: every line of evidence for a candidate
in one row.

The problem this solves: the two screens key their output differently -- the
junction screen is BREAKPOINT-keyed (one row per chimeric junction, many per
locus) and the assembly screen is TRANSCRIPT-keyed (one row per assembled
transcript) -- so neither table can be read as "the candidate list", and a
user comparing them by eye is doing a join by hand.

The key every screen shares is the chimera's SHAPE: (gene_id, te_id,
chimera_type, chimera_status, replaces_gene_exons), where te_id is the
individual TE insertion (e.g. L1PA2_dup1) rather than the subfamily, and the
other three are the reported classification every screen writes
(chimera_exon_context.py). That is what this collapses to: one row per
shape, with the per-screen detail aggregated into it. Two shapes of one
gene-TE pair -- a TE promoter that keeps the gene's first exon and one that
skips it, or a novel and an annotated junction -- are different transcripts
and get separate rows. It is a strictly coarser view than any source table
-- to see the individual breakpoints or transcripts behind a row, go back to
the screens' event tables with the same key.

This table reports evidence and does not remove any pair. It sorts them by
one score, which does not decide which pairs are real:

  evidence_score    log2(reads + 1) + log2(samples + 1) / 2, plus, if the assembly
                    screen found the pair, 2 + log2(assembly_te_cov_vs_intron)
                    / 2 (log2 clipped to [-3, 5], 0 without a ratio; the
                    pair's best shape), where reads = cr_reads + sj_reads and
                    samples = max(cr_max_samples, sj_max_samples). Junction
                    reads, the samples they come from, an assembled
                    transcript and its TE exon standing above intronic
                    coverage were the columns that separated real calls from
                    false ones; a model fitted on all the columns did no
                    better (tested outside TEpipe). The file is sorted by
                    it, highest first. No tier or cutoff is drawn on it:
                    support rises smoothly with it, so any cut is arbitrary.

An earlier version carried a four-tier confidence ladder built on screen
counts; it was removed because no experiment here established the relative
weight of its rungs (see docs/chimera-evidence.md).

Six columns summarise what was observed, all deliberately unweighted, in
three pairs -- which screens found it / how many, what SCREEN-BOUND quality
signal each of those screens gave it / how many, and what CROSS-CUTTING
corroboration exists / how many:

  found_by          which of the three independent screens (cr / assembly /
                     sj) called this gene-TE pair, in any shape, "+"-joined
                     (e.g. "cr+sj"). Not itself weighted or ordered.
                     shape_found_by / shape_n_screens: the same for this
                     row's exact shape only.

  n_screens         how many of those three screens found the pair (1-3). A
                     plain count derived from found_by -- NOT summed into
                     either count below. It used to be (see git history):
                     two flags, both_screens and all_three_screens,
                     duplicated this same found-by-N-screens fact and were
                     counted a second time, so a pair found by all 3 screens
                     got +2 just from that overlap on top of everything
                     else. n_screens replaces both, without double-counting.

  screen_evidence    quality signals tied to a SPECIFIC screen, comma-joined
                     ("." if none) -- each one can only be set if that
                     screen's own rows are present for this pair, so this
                     set is always a subset of what found_by names:

                       cr_canonical           a recognised splice motif on
                                              at least one chimeric-junction
                                              read (cr screen)
                       sj_canonical           a recognised splice motif on
                                              at least one SJ.out.tab
                                              junction (sj screen) -- kept
                                              separate from cr_canonical:
                                              structurally independent
                                              measurements
                       assembly_strand_match  the assembled transcript's
                                              strand agrees with the gene's
                                              (assembly screen)

  n_screen_evidence  how many of those three are set (0-3). Because each one
                     requires its own screen to have found the pair,
                     n_screen_evidence <= n_screens ALWAYS holds -- unlike
                     corroboration below, this count really is bounded by
                     how many screens fired.

                     Residual bias, stated because the number invites
                     over-reading: n_screen_evidence still favours pairs the
                     assembly screen found, since assembly_strand_match is
                     unreachable without assembly support. It is a tally of
                     what was observed, not a comparison of candidates.

  corroboration      signals that do NOT belong to any one screen,
                     comma-joined ("." if none) -- unlike screen_evidence,
                     these can be present even for a pair found by only one
                     screen, which is exactly why they are kept in a
                     separate column rather than folded into the same
                     count as the screen-bound flags above:

                       multi_sample        seen in more than one sample --
                                           can fire from a SINGLE screen
                                           alone, no second screen required
                       telocal_expressed   TElocal reports the TE locus as
                                           expressed (unresolved signal --
                                           see below) -- from TElocal, a
                                           FOURTH data source that is not
                                           one of the three detection
                                           screens at all

  n_corroboration    how many of those two are set (0-2). Deliberately NOT
                     comparable to n_screens or n_screen_evidence -- a pair
                     found by exactly one screen can still reach
                     n_corroboration == 2.

Neither count is a confidence score. Both weight every flag inside them
equally, for the specific reason that no weighting has been validated here.
Read depth (cr_reads / cr_events) is NOT a flag in either count: a hot PCR
chimera is often the deepest event in a run. It is reported as a column and
enters evidence_score, where it is the strongest single signal.

Chimeric-read events count toward a pair only when LOCAL: same
chromosome and gene_te_distance <= --cr-max-distance (config
chimera.chimeric_reads.max_gene_te_distance, default 200 kb). On a real run
97.5% of chimeric-read gene<->TE events were trans or farther -- the
random-partner pattern of template switching / chimeric ligation, not a TE
driving that gene -- and they turned tens of thousands of such pairs into
"candidates". They are skipped here and stay in the chimeric-reads screen's
own event tables.

Assembly-only pairs that share their TE copy with a nearer gene the assembly
screen also called are left out (logged): read-through transcripts joining
upstream paralogs to a chimera's TE far away; see the comment at the drop.

Where the TE sits relative to its gene, from the annotation alone (--genes /
--exons / --te; all three columns are "." when those are not given or a
pair's gene/TE is missing from them). Reported for every pair, never
counted:

  te_position          upstream / downstream (strand-aware: 5' / 3' of the
                       gene span), intronic (inside the span, no exon of
                       that gene overlapped) or exonic; "trans" only for a
                       TE on another chromosome, which the chimeric-read
                       distance filter above already keeps out.
  te_gene_distance_bp  gap between the TE and the gene span, 0 when the TE
                       overlaps it. Replaces the older cr_gene_te_distance,
                       which was the same number set only for pairs the
                       chimeric-reads screen found.
  te_orientation       sense / antisense: the TE's annotated strand vs the
                       gene's, so it needs no stranded library. Only
                       readable together with te_position -- each position
                       has its own background orientation mix.
  te_bidirectional     yes when the same TE copy starts transcripts on BOTH
                       strands -- a te_initiated row in the sense of one
                       gene and an antisense te_initiated row (the
                       transcript running opposite its gene) whose
                       transcript strands differ: a bidirectional TE
                       promoter (e.g. an LTR firing both ways). Set on the
                       copy's te_initiated rows ("no" when only one strand
                       is seen), "." on other rows or without --genes.

How uniquely reads can place on the TE copy, from the reference alone
(--te-mappability; "." when not given). Reported, never counted or
filtered on:

  te_mappability       the fraction of the copy's 50-mers STAR maps exactly
                       once in the genome (chimera_te_mappability.py)
  te_mappability_bin   unique (>= 0.8), moderate (>= 0.2), repetitive (< 0.2).
                       Calls on repetitive copies are wrong more often --
                       mostly assembly-only calls with no junction read, on
                       paralogous genes: reads from a near-identical copy
                       assembled at the wrong one. A
                       repetitive copy with no junction read (sj_reads 0) is
                       the combination to look at twice.

SJ mapping quality, from the pair's SJ chimera calls only ("." when the SJ
screen did not call it). Reads from young TE families map to many copies, and
spurious junctions arise there. Signals, never filters or scores:

  sj_unique_fraction   STAR's unique reads / (unique + multi-mapping reads)
                       across the calls' junctions and samples
  sj_max_overhang      the longest anchor (bp) on either side of any of the
                       calls' junctions, in any sample

For a TE in an assembled transcript's LAST exon, from the pair's assembly
calls:

  assembly_te_acceptor_distance_bp
                       how far the TE sits from that exon's splice acceptor
                       (0 = the TE takes the splice), the smallest over the
                       pair's last-exon calls; "." when no call has the TE
                       in a last exon (te_acceptor_distance_bp in
                       classify_chimera_assembly.py)

Read depth behind the pair's assembly calls (chimera_assembly_coverage.py;
the best of the shape's transcripts, "." without one):

  assembly_te_cov_vs_intron
                       depth over the TE part of the exon / depth over the
                       gene's nearby intronic sequence. Near 1: the TE is
                       covered no more than pre-mRNA covers the introns

The chimeric-reads counterpart, from the pair's CR chimera calls only:

  cr_max_anchor        the best read's shorter segment (aligned bp), across
                       the calls' events and samples (max_anchor in
                       classify_chimera_chimeric_reads.py)

Every typed gene-TE chimera counts. A pair gets one row per shape
(chimera_type, chimera_status, replaces_gene_exons); found_by / n_screens
name the screens that called the PAIR in any shape, and shape_found_by /
shape_n_screens the screens with an event of this row's exact shape.
Events with no
chimera_type (untyped chimeric-read events) are left out of this file
(logged), like far chimeric-read pairs.

  chimera_type         te_initiated / te_exonized / te_terminated
  chimera_status       novel / annotated (the reference already has this
                       TE-containing structure) / antisense (the transcript
                       runs opposite the gene). Known and antisense chimeras
                       stay findable without being mistaken for new ones;
                       the chimeric-reads screen can only call antisense
                       with a stranded library.
  replaces_gene_exons  yes: the TE takes the place of gene exons; no: every
                       gene exon on that side is kept; "." for antisense
  splice_site          where the splice joining the TE side to the gene
                       lies: in_te, near_te (the splice-junction screen's
                       near-TE routes) or both, comma-joined; "." when only
                       the assembly screen found the row
  splice_site_distance_bp  the smallest distance from that splice site to
                       the TE (0 = in the TE)

TElocal expression of the TE locus (telocal_expressed) IS counted, but its
standing is not validated, not confirmed. An early project measurement
(see docs/chimera-evidence.md) looked like the opposite of support rather
than for it -- mechanistically unsurprising either way (a highly expressed
locus yields more reads and so more chances for template switching, but
also more chances to actually observe a real chimera), and not enough on
its own to demote a signal, so it stays a flag until that correlation is
tested properly across more data; see chimera_evidence_guide_mqc.py for the
report-facing version of this caveat. telocal_count/telocal_active are
always reported regardless of the flag.

The flags in screen_evidence / corroboration are not weighted; the report
states what is known about each one (see chimera_evidence_guide_mqc.py).
evidence_score does not use them.
"""
import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chimera_exon_context import CALL_KINDS
from gz_io import open_read, open_write


def cov_term(ratio):
    """log2 of assembly_te_cov_vs_intron, clipped to [-3, 5]; 0 without one
    ("."). A TE exon covered no more than the gene's introns (ratio near 1
    or below) is what pre-mRNA alone would give."""
    if ratio in (None, ".", ""):
        return 0.0
    return min(5.0, max(-3.0, math.log2(max(float(ratio), 0.1))))


def load(path):
    """Rows of a TSV as dicts, keyed by header name."""
    with open_read(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip():
                continue
            yield dict(zip(header, line.rstrip("\n").split("\t")))


def _int(value):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return 0


def load_bed_loci(path, ids):
    """{name: (chrom, start, end, strand)} for the BED rows whose name
    (column 4) is in ids -- streams the file, so a 3.7M-row te.bed costs
    only the pairs' own rows in memory."""
    loci = {}
    with open_read(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 6 and f[3] in ids:
                loci[f[3]] = (f[0], int(f[1]), int(f[2]), f[5])
    return loci


def load_gene_exons(path, gene_ids):
    """{gene_id: [(start, end), ...]} from exons.bed, for gene_ids only."""
    exons = {}
    with open_read(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4 and f[3] in gene_ids:
                exons.setdefault(f[3], []).append((int(f[1]), int(f[2])))
    return exons


def te_vs_gene(gene, te, gene_exons):
    """(te_position, te_gene_distance_bp, te_orientation) of a TE locus
    relative to a gene locus, both (chrom, start, end, strand) with BED
    half-open coordinates. See the module docstring."""
    gchrom, gs, ge, gstrand = gene
    tchrom, ts, te_end, tstrand = te
    if gchrom != tchrom:
        return "trans", ".", "."
    orientation = "."
    if gstrand in ("+", "-") and tstrand in ("+", "-"):
        orientation = "sense" if gstrand == tstrand else "antisense"
    if te_end <= gs or ts >= ge:
        left = te_end <= gs
        dist = gs - te_end if left else ts - ge
        if gstrand not in ("+", "-"):
            return ".", dist, orientation
        upstream = left if gstrand == "+" else not left
        return ("upstream" if upstream else "downstream"), dist, orientation
    exonic = any(ts < e and te_end > s for s, e in gene_exons)
    return ("exonic" if exonic else "intronic"), 0, orientation


OUT_COLUMNS = [
    "gene_id", "te_id", "chimera_type", "chimera_status", "replaces_gene_exons",
    "splice_site", "splice_site_distance_bp",
    "te_subfamily", "te_family", "te_class",
    "te_position", "te_gene_distance_bp", "te_orientation", "te_bidirectional",
    "te_mappability", "te_mappability_bin",
    "found_by", "n_screens", "shape_found_by", "shape_n_screens",
    "evidence_score",
    "screen_evidence", "n_screen_evidence",
    "corroboration", "n_corroboration",
    "cr_events", "cr_reads", "cr_max_samples",
    "cr_canonical", "cr_max_anchor",
    "telocal_active", "telocal_count", "telocal_locus",
    "assembly_transcripts",
    "assembly_strand_match", "assembly_te_acceptor_distance_bp",
    "assembly_te_cov_vs_intron",
    "assembly_transcript_ids",
    "sj_events", "sj_reads", "sj_max_samples",
    "sj_canonical",
    "sj_unique_fraction", "sj_max_overhang",
]


def _blank():
    return {
        "te_subfamily": ".", "te_family": ".", "te_class": ".",
        "cr_events": 0, "cr_reads": 0, "cr_max_samples": 0,
        "cr_canonical": "no", "cr_max_anchor": None,
        "telocal_active": ".", "telocal_count": 0, "telocal_locus": ".",
        "assembly_transcripts": 0,
        "assembly_strand_match": ".", "assembly_tids": [],
        "assembly_acceptor_distance": None,
        "assembly_cov_ratio": None,
        "sj_events": 0, "sj_reads": 0, "sj_max_samples": 0,
        "sj_canonical": "no",
        "splice_sites": set(), "splice_distance": None,
        "sj_multi_reads": 0, "sj_max_overhang": 0,
    }


CALL_TYPES = ("te_initiated", "te_exonized", "te_intron_retained", "te_terminated")


def shape_key(gene, te, r):
    """The row's key, or None for an event that is not a typed gene-TE
    chimera call."""
    ctype, status = r.get("chimera_type", "."), r.get("chimera_status", ".")
    if ctype not in CALL_TYPES or status not in CALL_KINDS:
        return None
    return (gene, te, ctype, status, r.get("replaces_gene_exons", "."))


def note_splice_site(p, r):
    site = r.get("splice_site", ".")
    if site in (".", ""):
        return
    p["splice_sites"].add(site)
    d = _int(r.get("splice_site_distance_bp"))
    p["splice_distance"] = d if p["splice_distance"] is None else min(p["splice_distance"], d)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--junction", required=True,
                    help="results/chimera/chimeric_reads/te-gene-chimeras.tsv.gz")
    ap.add_argument("--assembly", default=None,
                    help="results/chimera/assembly/transcripts.tsv.gz "
                         "(omit when the assembly screen is disabled)")
    ap.add_argument("--assembly-coverage", default=None,
                    help="results/chimera/assembly/coverage.tsv.gz "
                         "(chimera_assembly_coverage.py): read-depth columns "
                         "for the assembly rows")
    ap.add_argument("--sj", default=None,
                    help="results/chimera/splice_junctions/te-gene-junctions.tsv.gz "
                         "(omit when the SJ.out.tab screen is disabled)")
    ap.add_argument(
        "--cr-max-distance", type=int, default=200_000,
        help="config chimera.chimeric_reads.max_gene_te_distance: a "
        "chimeric-read event counts toward a pair only when its "
        "gene_te_distance is <= this (bp); 'trans' never counts. Rows "
        "without the column (older tables) are kept.",
    )
    ap.add_argument("--genes", default=None,
                    help="results/reference/genes.bed (with --exons and --te: "
                         "te_position / te_gene_distance_bp / te_orientation)")
    ap.add_argument("--exons", default=None, help="results/reference/exons.bed")
    ap.add_argument("--te", default=None, help="results/reference/te.bed")
    ap.add_argument("--te-mappability", default=None,
                    help="results/chimera/te_mappability.tsv.gz "
                         "(chimera_te_mappability.py): te_mappability columns")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    te_map = {}
    if args.te_mappability:
        for r in load(args.te_mappability):
            te_map[r["te_id"]] = (r["te_mappability"], r["te_mappability_bin"])

    pairs = {}
    seen = set()

    n_cr_far = 0
    for r in load(args.junction):
        gene, te = r.get("gene_id", "."), r.get("te_id", ".")
        if gene in (".", "") or te in (".", ""):
            continue
        # Local events only: a gene joined to a TE on another chromosome or
        # far away is the random-partner pattern of template switching /
        # chimeric ligation, not a TE driving that gene (97.5% of events on
        # a real run). They stay in the chimeric-reads screen's own tables.
        dist = r.get("gene_te_distance", ".")
        if dist == "trans" or (dist not in (".", "")
                               and _int(dist) > args.cr_max_distance):
            n_cr_far += 1
            continue
        seen.add((gene, te))
        # Every typed chimera (novel, annotated, antisense) counts as this
        # screen's evidence for its shape; an untyped event adds nothing.
        key = shape_key(gene, te, r)
        if key is None:
            continue
        p = pairs.setdefault(key, _blank())
        # Annotation is per-insertion, so every row for a pair agrees; take
        # the first non-"." rather than overwriting with a later "."
        for col in ("te_subfamily", "te_family", "te_class"):
            if p[col] == "." and r.get(col, ".") != ".":
                p[col] = r[col]
        note_splice_site(p, r)
        p["cr_events"] += 1
        p["cr_reads"] += _int(r.get("total_reads"))
        p["cr_max_samples"] = max(
            p["cr_max_samples"], _int(r.get("n_samples"))
        )
        if r.get("canonical") == "yes":
            p["cr_canonical"] = "yes"
        # best read anchor of any call event ("." for older tables)
        if r.get("max_anchor", ".") not in (".", ""):
            p["cr_max_anchor"] = max(p["cr_max_anchor"] or 0,
                                     _int(r["max_anchor"]))
        # "yes" for the pair if ANY event's TE locus is called expressed;
        # stays "." (not "no") when telocal never ran, so an absent check is
        # distinguishable from a negative one.
        active = r.get("telocal_active", ".")
        if active == "yes":
            p["telocal_active"] = "yes"
        elif active == "no" and p["telocal_active"] == ".":
            p["telocal_active"] = "no"
        # chimera_telocal_annotate.py already measured the locus's read count
        # and this step used to throw it away, keeping only the boolean it was
        # derived from. MAX, not sum: telocal_count is already a COHORT-WIDE
        # total for that locus (TelocalIndex.build in chimera_telocal_index.py
        # sums every sample's cntTable into one shared index before any
        # per-sample annotate job ever sees it -- it is NOT a per-sample
        # figure despite the name), and the same locus recurs across a pair's
        # events, so summing here would multiply that one cohort total by how
        # many junctions happened to hit it. Max just re-selects the same
        # constant value rather than inflating it.
        p["telocal_count"] = max(p["telocal_count"], _int(r.get("telocal_count", 0)))
        # First non-"." locus key seen, same convention as te_subfamily/
        # te_family/te_class above -- it's the TElocal cntTable key for this
        # TE copy, breakpoint-deterministic like the rest of the annotation,
        # so every row for a pair agrees. Needed to join a real cohort-total
        # TElocal count from results/telocal/counts_matrix.tsv.gz downstream
        # (candidates_explorer.html) -- which will agree with telocal_count
        # above, since both are cohort-wide sums computed two different ways;
        # the matrix join is kept as the one actually displayed there.
        if p["telocal_locus"] == "." and r.get("telocal_locus", ".") != ".":
            p["telocal_locus"] = r["telocal_locus"]

    cov = {}
    if args.assembly_coverage:
        for r in load(args.assembly_coverage):
            k = tuple(r[c] for c in ("transcript_id", "te_id", "chimera_type",
                                     "chimera_status", "te_exon_start", "te_exon_end"))
            cov[k] = r["te_cov_vs_intron"]

    if args.assembly:
        for r in load(args.assembly):
            gene, te = r.get("matched_gene_id", "."), r.get("te_id", ".")
            if gene in (".", "") or te in (".", ""):
                continue
            seen.add((gene, te))
            key = shape_key(gene, te, r)
            if key is None:  # untyped: not counted (see CR above)
                continue
            p = pairs.setdefault(key, _blank())
            for col in ("te_subfamily", "te_family", "te_class"):
                if p[col] == "." and r.get(col, ".") != ".":
                    p[col] = r[col]
            p["assembly_transcripts"] += 1
            if r.get("strand_match") == "yes":
                p["assembly_strand_match"] = "yes"
            elif p["assembly_strand_match"] == ".":
                p["assembly_strand_match"] = r.get("strand_match", ".")
            p["assembly_tids"].append(r.get("transcript_id", "."))
            # read-depth checks: the best of the shape's transcripts
            c = cov.get(tuple(r.get(x, ".") for x in (
                "transcript_id", "te_id", "chimera_type", "chimera_status",
                "te_exon_start", "te_exon_end")))
            if c not in (None, ".", ""):
                p["assembly_cov_ratio"] = max(p["assembly_cov_ratio"] or 0.0, float(c))
            dist = r.get("te_acceptor_distance_bp", ".")
            if dist not in (".", ""):
                cur = p["assembly_acceptor_distance"]
                p["assembly_acceptor_distance"] = (
                    int(dist) if cur is None else min(cur, int(dist)))

    if args.sj:
        for r in load(args.sj):
            gene, te = r.get("gene_id", "."), r.get("te_id", ".")
            if gene in (".", "") or te in (".", ""):
                continue
            seen.add((gene, te))
            # untyped: not counted (see CR above). An annotated splice into
            # a TE-derived exon counts, with chimera_status annotated
            key = shape_key(gene, te, r)
            if key is None:
                continue
            p = pairs.setdefault(key, _blank())
            for col in ("te_subfamily", "te_family", "te_class"):
                if p[col] == "." and r.get(col, ".") != ".":
                    p[col] = r[col]
            note_splice_site(p, r)
            p["sj_events"] += 1
            p["sj_reads"] += _int(r.get("total_reads"))
            # mapping quality, from the calls only: multi-mapping reads
            # (summed across samples by chimera_splice_junctions_counts.py)
            # and the longest anchor any sample saw
            p["sj_multi_reads"] += _int(r.get("multi_reads"))
            p["sj_max_overhang"] = max(p["sj_max_overhang"],
                                       _int(r.get("overhang")))
            p["sj_max_samples"] = max(
                p["sj_max_samples"], _int(r.get("n_samples"))
            )
            if r.get("canonical") == "yes":
                p["sj_canonical"] = "yes"

    # cr_events / assembly_transcripts / sj_events count chimera CALLS only
    # (see above), so a screen whose only calls for a pair are known
    # structure or antisense does not count as having found it -- and a pair
    # no screen calls a chimera is not a candidate at all.
    kept = {k: p for k, p in pairs.items()
            if p["cr_events"] or p["assembly_transcripts"] or p["sj_events"]}
    n_no_call = len(seen - {k[:2] for k in kept})

    gene_loci, te_loci, gene_exons = {}, {}, {}
    if args.genes and args.exons and args.te:
        gene_ids = {k[0] for k in kept}
        gene_loci = load_bed_loci(args.genes, gene_ids)
        gene_exons = load_gene_exons(args.exons, gene_ids)
        te_loci = load_bed_loci(args.te, {k[1] for k in kept})

    rows = []
    for (gene, te, ctype, status, replaces), p in kept.items():
        if gene in gene_loci and te in te_loci:
            te_position, te_dist, te_orientation = te_vs_gene(
                gene_loci[gene], te_loci[te], gene_exons.get(gene, ()))
        else:
            te_position, te_dist, te_orientation = ".", ".", "."
        in_junction = p["cr_events"] > 0
        in_assembly = p["assembly_transcripts"] > 0
        in_sj = p["sj_events"] > 0
        sources = []
        if in_junction:
            sources.append("cr")
        if in_assembly:
            sources.append("assembly")
        if in_sj:
            sources.append("sj")
        # "+"-joined screen tags, matching the same abbreviations used in
        # the evidence flags (cr_canonical / sj_canonical). No special-cased
        # word for any one combination: an earlier version wrote "both" for
        # exactly {reads, assembly} (back when those were the only two
        # screens), but keeping one particular combination as a word while
        # every other combination is "+"-joined was its own inconsistency
        # once a third screen (sj) existed -- and "both" doesn't even parse
        # once the reads screen's tag is "cr" instead of "reads".
        found_by = "+".join(sources)
        # How many of the three screens found this pair -- NOT summed into
        # n_evidence below (see the module docstring: this replaces the old
        # both_screens/all_three_screens flags, which duplicated this same
        # fact and got double-counted).
        n_screens = int(in_junction) + int(in_assembly) + int(in_sj)
        # Names, not points. Order here is presentational only -- nothing
        # downstream may treat position in this list as a weight.
        #
        # Split into two independent counts because they answer different
        # questions and are NOT nested: screen_evidence flags can only fire
        # if their own screen found the pair (so n_screen_evidence <=
        # n_screens always), but corroboration flags can fire regardless of
        # how many screens found it -- folding them into one count made
        # n_evidence look like it should relate to n_screens when it
        # structurally could not (a single-screen pair could still out-count
        # a three-screen one).
        screen_evidence = []
        if p["cr_canonical"] == "yes":
            screen_evidence.append("cr_canonical")
        # Kept separate from "cr_canonical" (reads-screen junction type)
        # rather than merged: they are two structurally independent
        # measurements (STAR chimeric-junction typing vs. STAR SJ.out.tab
        # motif), and folding them into one flag would hide which one
        # actually fired -- against this file's own reason for having a
        # "source" column at all.
        if p["sj_canonical"] == "yes":
            screen_evidence.append("sj_canonical")
        if p["assembly_strand_match"] == "yes":
            screen_evidence.append("assembly_strand_match")

        corroboration = []
        if max(p["cr_max_samples"], p["sj_max_samples"]) > 1:
            corroboration.append("multi_sample")
        # TElocal expression COUNTS as corroboration, deliberately. One
        # 4-sample run suggested it discriminates nothing (see the evidence
        # guide), but a single small experiment is not enough to demote a
        # signal: the correlation between junction-side pairs and locus
        # expression has not been tested properly yet. It stays a flag
        # until it has been.
        if p["telocal_active"] == "yes":
            corroboration.append("telocal_expressed")

        reads = p["cr_reads"] + p["sj_reads"]
        samples = max(p["cr_max_samples"], p["sj_max_samples"])
        # in_assembly is replaced by the pair-level flag below.
        # log2: grows with recurrence but stays small in large cohorts
        # (3.2 at 84 samples; samples / 2 gave 42 and swamped the rest)
        score = math.log2(reads + 1) + math.log2(samples + 1) / 2

        rows.append({
            "gene_id": gene, "te_id": te,
            "chimera_type": ctype, "chimera_status": status,
            "replaces_gene_exons": replaces,
            "splice_site": ",".join(sorted(p["splice_sites"])) or ".",
            "splice_site_distance_bp": ("." if p["splice_distance"] is None
                                        else p["splice_distance"]),
            "te_subfamily": p["te_subfamily"], "te_family": p["te_family"],
            "te_class": p["te_class"],
            "te_position": te_position,
            "te_gene_distance_bp": te_dist,
            "te_orientation": te_orientation,
            "te_mappability": te_map.get(te, (".", "."))[0],
            "te_mappability_bin": te_map.get(te, (".", "."))[1],
            "shape_found_by": found_by,
            "shape_n_screens": n_screens,
            "evidence_score": score,
            "screen_evidence": ",".join(screen_evidence) or ".",
            "n_screen_evidence": len(screen_evidence),
            "corroboration": ",".join(corroboration) or ".",
            "n_corroboration": len(corroboration),
            "cr_events": p["cr_events"],
            "cr_reads": p["cr_reads"],
            "cr_max_samples": p["cr_max_samples"],
            "cr_canonical": p["cr_canonical"],
            "cr_max_anchor": (p["cr_max_anchor"]
                              if p["cr_max_anchor"] is not None else "."),
            "telocal_active": p["telocal_active"],
            # "." rather than 0 when TElocal never ran, so "not measured" stays
            # distinguishable from "measured, no reads" -- the same distinction
            # telocal_active already draws.
            "telocal_count": ("." if p["telocal_active"] == "."
                              else p["telocal_count"]),
            "telocal_locus": p["telocal_locus"],
            "assembly_transcripts": p["assembly_transcripts"],
            "assembly_strand_match": p["assembly_strand_match"],
            "assembly_te_acceptor_distance_bp": (
                "." if p["assembly_acceptor_distance"] is None
                else p["assembly_acceptor_distance"]),
            "assembly_te_cov_vs_intron": (
                "." if p["assembly_cov_ratio"] is None else p["assembly_cov_ratio"]),
            "assembly_transcript_ids": ",".join(p["assembly_tids"]) or ".",
            "sj_events": p["sj_events"],
            "sj_reads": p["sj_reads"],
            "sj_max_samples": p["sj_max_samples"],
            "sj_canonical": p["sj_canonical"],
            "sj_unique_fraction": (
                f"{p['sj_reads'] / (p['sj_reads'] + p['sj_multi_reads']):.3f}"
                if p["sj_reads"] + p["sj_multi_reads"] > 0 else "."),
            "sj_max_overhang": p["sj_max_overhang"] if in_sj else ".",
        })

    # found_by / n_screens count the screens that called this gene-TE PAIR
    # in any shape; shape_found_by / shape_n_screens only those that agree on
    # this row's exact type, status and replaces_gene_exons. The screens see
    # different parts of a transcript (one junction, or the whole assembled
    # model), so they often type the same chimera differently; requiring the
    # exact shape would hide most cross-screen support. The assembly bonus in
    # evidence_score follows the pair too.
    # The coverage term follows the pair as well: its best shape's
    # log2(assembly_te_cov_vs_intron), a shape without one counting as 0.
    pair_screens, pair_cov = {}, {}
    for r in rows:
        k = (r["gene_id"], r["te_id"])
        pair_screens.setdefault(k, set()).update(r["shape_found_by"].split("+"))
        c = r["assembly_te_cov_vs_intron"]
        pair_cov[k] = max(pair_cov.get(k, -3.0), cov_term(c))
    for r in rows:
        k = (r["gene_id"], r["te_id"])
        screens = pair_screens[k]
        r["found_by"] = "+".join(s for s in ("cr", "assembly", "sj") if s in screens)
        r["n_screens"] = len(screens)
        if "assembly" in screens:
            r["evidence_score"] += 2 + pair_cov[k] / 2
        r["evidence_score"] = round(r["evidence_score"], 2)

    # One TE copy, several genes, assembly only: StringTie can join the exons
    # of upstream (often paralogous) genes, through multi-mapped reads, to a
    # chimera's TE 100+ kb away, and each gene becomes a pair. When the
    # assembly screen calls a TE copy for more than one gene, a pair found
    # by assembly alone is kept only if its gene is the nearest of them to
    # the TE (te_gene_distance_bp; needs --genes/--exons/--te). Pairs any
    # junction screen found are always kept.
    asm_genes = {}
    for r in rows:
        if "assembly" in r["found_by"].split("+"):
            asm_genes.setdefault(r["te_id"], []).append(r)
    drop = set()
    for te, rs in asm_genes.items():
        dists = [r["te_gene_distance_bp"] for r in rs]
        if len(rs) < 2 or any(d == "." for d in dists):
            continue
        nearest = min(dists)
        drop.update(id(r) for r in rs
                    if r["found_by"] == "assembly" and r["te_gene_distance_bp"] > nearest)
    rows = [r for r in rows if id(r) not in drop]

    # te_bidirectional: the strands a TE copy starts transcripts on, from its
    # te_initiated rows -- the gene's strand for a sense call, the opposite
    # one for an antisense call.
    flip = {"+": "-", "-": "+"}
    started = {}
    for r in rows:
        if r["chimera_type"] != "te_initiated" or r["gene_id"] not in gene_loci:
            continue
        g_strand = gene_loci[r["gene_id"]][3]
        if g_strand in flip:
            started.setdefault(r["te_id"], set()).add(
                flip[g_strand] if r["chimera_status"] == "antisense" else g_strand)
    for r in rows:
        r["te_bidirectional"] = "."
        if r["chimera_type"] == "te_initiated" and r["te_id"] in started:
            r["te_bidirectional"] = "yes" if len(started[r["te_id"]]) == 2 else "no"

    # Highest evidence_score first; gene/te break ties so two runs of the
    # same data produce byte-identical files.
    rows.sort(key=lambda r: (-r["evidence_score"], r["gene_id"], r["te_id"],
                             r["chimera_type"], r["chimera_status"], r["replaces_gene_exons"]))

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open_write(args.out) as fh:
        fh.write("\t".join(OUT_COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in OUT_COLUMNS) + "\n")

    composition = {}
    for r in rows:
        for flag in r["screen_evidence"].split(",") + r["corroboration"].split(","):
            if flag != ".":
                composition[flag] = composition.get(flag, 0) + 1
    summary = ", ".join(
        f"{flag}: {n}" for flag, n in sorted(composition.items())
    )
    print(f"chimera evidence: {len(rows)} gene-TE chimera shapes ({summary or 'no evidence flags'}) "
          f"-> {args.out}")
    print(f"chimera evidence: {n_cr_far} chimeric-read event(s) skipped as "
          f"trans or > {args.cr_max_distance:,} bp from their gene "
          f"(chimera.chimeric_reads.max_gene_te_distance)")
    print(f"chimera evidence: {n_no_call} gene-TE pair(s) left out -- no "
          f"screen made a typed chimera call for them")
    print(f"chimera evidence: {len(drop)} assembly-only row(s) left out -- the "
          f"same TE copy is assembled with a nearer gene")


if __name__ == "__main__":
    main()
