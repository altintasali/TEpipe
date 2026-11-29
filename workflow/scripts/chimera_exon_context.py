"""Shared exon-neighbor logic for deciding chimera_type from junction
DIRECTION plus a gene's own annotated exon structure, used identically by
classify_chimera_chimeric_reads.py and classify_chimera_splice_junctions.py
so the two screens cannot drift apart on what te_initiated / te_terminated /
te_exonized mean. Both used to decide chimera_type from where the TE's span
sits relative to the GENE's overall genomic span, which is wrong for a TE
acting as an intronic alternative promoter or terminator -- see either
classifier's own module docstring for the full reasoning.
"""


def build_gene_exon_positions(exons_track):
    """{gene_id: [(start, end), ...]} from a load_bed()-style exons track
    (exons.bed is gene_id-keyed -- see annotation_to_bed.py: a flattened
    union of every transcript's exons under that gene)."""
    gene_exon_positions = {}
    for _chrom, (feats, _max_end) in exons_track.items():
        for s, e, ex in feats:
            gene_exon_positions.setdefault(ex[0], []).append((s, e))
    return gene_exon_positions


def exon_upstream_of(gene_exon_positions, gene_id, pos, gene_strand):
    """True if gene_id has an annotated exon entirely transcript-upstream
    (5') of genomic position pos, strand-aware."""
    for s, e in gene_exon_positions.get(gene_id, []):
        if gene_strand == "-":
            if s > pos:
                return True
        elif e < pos:
            return True
    return False


def exon_downstream_of(gene_exon_positions, gene_id, pos, gene_strand):
    """True if gene_id has an annotated exon entirely transcript-
    downstream (3') of genomic position pos, strand-aware."""
    for s, e in gene_exon_positions.get(gene_id, []):
        if gene_strand == "-":
            if e < pos:
                return True
        elif s > pos:
            return True
    return False


# chimera_type for a gene<->TE call whose transcript runs on the strand
# OPPOSITE the assigned gene. Such a call is antisense transcription through
# the gene's exon, not initiation/termination/exonization of that gene, so
# it gets its own label instead of te_initiated/te_terminated/te_exonized
# (which describe the GENE's transcript). Shared by all three classifiers.
#
# Not to be confused with the older antisense_flag column: that one says
# ANOTHER annotated gene overlaps the TE on the opposite strand, and says
# nothing about which strand the transcript itself was on.
ANTISENSE_TO_GENE = "antisense_to_gene"


def prefer_gene_on_strand(gene_ids, transcript_strand, strand_of):
    """Pick the gene for a breakpoint that overlaps exons of several genes.

    gene_ids is the sorted candidate list the classifiers already build;
    strand_of(gene_id) returns that gene's strand. When the transcript's
    strand is known ("+"/"-"), the first gene ON that strand wins -- a
    breakpoint inside two overlapping genes on opposite strands used to go
    to whichever sorted first, which could turn an ordinary sense splice
    into an apparent antisense one. With no same-strand candidate (or an
    unknown transcript strand) the old first-sorted choice is kept, and the
    caller decides whether the result is antisense_to_gene.
    """
    if not gene_ids:
        return None
    if transcript_strand in ("+", "-"):
        for gid in gene_ids:
            if strand_of(gid) == transcript_strand:
                return gid
    return gene_ids[0]


# Gene-TE chimeras the reference annotation already contains -- a TE-driven
# gene transcript that is known, not new:
#   annotated_promoter_embedded_te        an assembled transcript whose
#                                         TE-overlapping first exon is an
#                                         annotated first exon (a TE promoter
#                                         the GTF already has)
#   annotated_terminal_exon_embedded_te   the same at the 3' end: the TE lies
#                                         inside an annotated last exon (a TE
#                                         in an ordinary 3' UTR)
#   annotated_internal_exon_embedded_te   the same for an internal exon: the
#                                         TE part of the exon is annotated
#                                         exon sequence of the gene
#   annotated_exon_extended_into_te       a TE-overlapping last exon entered
#                                         at an annotated splice acceptor, or
#                                         a TE first exon leaving at an
#                                         annotated donor: the splicing is
#                                         the annotation's, only the 3' or 5'
#                                         end runs on into the TE
#                                         (read-through, intron retention, a
#                                         5'-truncated assembly), the
#                                         assembly counterpart of
#                                         annotated_splice
#                                         (all four classify_chimera_assembly.py)
#   annotated_splice                      an SJ junction that is an annotated
#                                         GTF intron with a splice site inside
#                                         a TE -- on a real run the TE made up
#                                         a median 91 bp of the exon at that
#                                         site, i.e. an annotated TE-derived
#                                         exon (classify_chimera_splice_
#                                         junctions.py)
ANNOTATED_PROMOTER = "annotated_promoter_embedded_te"
ANNOTATED_SPLICE = "annotated_splice"
ANNOTATED_TERMINAL_EXON = "annotated_terminal_exon_embedded_te"
ANNOTATED_INTERNAL_EXON = "annotated_internal_exon_embedded_te"
ANNOTATED_EXON_EXTENSION = "annotated_exon_extended_into_te"


# Every typed gene-TE chimera counts as a screen having FOUND the pair
# (found_by / n_screens in candidates.tsv.gz), in three kinds:
#   novel      a new TE-initiated, TE-terminated or TE-exonized transcript
#   annotated  a TE-driven transcript the annotation already has (above)
#   antisense  a transcript joining the TE to the gene's exon on the
#              opposite strand (ANTISENSE_TO_GENE): a chimera, but it cannot
#              make the gene's mRNA
# candidates.tsv.gz's chimera_status column records which kinds support a
# pair, so known and antisense chimeras stay findable without being mistaken
# for new ones.
NOVEL_CALL_TYPES = frozenset({"te_initiated", "te_terminated", "te_exonized"})
ANNOTATED_CALL_TYPES = frozenset({ANNOTATED_PROMOTER, ANNOTATED_TERMINAL_EXON,
                                  ANNOTATED_INTERNAL_EXON, ANNOTATED_EXON_EXTENSION,
                                  ANNOTATED_SPLICE})
ANTISENSE_CALL_TYPES = frozenset({ANTISENSE_TO_GENE})
CHIMERA_CALL_TYPES = NOVEL_CALL_TYPES | ANNOTATED_CALL_TYPES | ANTISENSE_CALL_TYPES
CALL_KINDS = ("novel", "annotated", "antisense")


# Longest TE exon te_exon_partners pairs across (entry acceptor to exit donor):
# simulated TE exons were 116 bp median, 214 bp 95th percentile (TEpipe_benchmark).
MAX_TE_EXON_BP = 500


def te_exon_partners(junctions, max_exon=MAX_TE_EXON_BP):
    """Novel gene<->TE splice junctions that are one side of a TE exon.

    junctions: iterable of (key, direction, gene_id, te_id, strand,
    intron_start, intron_end, chimera_type) for EVERY junction of the
    sample/cohort (SJ.out.tab coordinates: 1-based first/last intron base;
    strand = the junction's, i.e. the transcript's). A TE exon is entered
    from an exon of the gene (gene_to_te, or gene_to_other when the exon's
    5' part is not TE) and left into an exon of the same gene (te_to_gene
    from any TE copy, or other_to_gene when its 3' part is not TE), same
    strand, the exit donor 0..max_exon bp after the entry acceptor in
    transcript order. Returns the keys of the novel gene_to_te / te_to_gene
    junctions in such a pair: te_exonized. Exits from annotated exons
    (gene_to_gene) are the gene's own splicing and never pair.

    One junction cannot tell an exonized TE from a terminating one: the
    gene's annotated exons downstream of the donor say nothing about whether
    THIS transcript comes back out of the TE. Typing gene_to_te from the
    annotation called every TE-terminated transcript that leaves an internal
    exon te_exonized (0 of 172 simulated te_terminated chimeras typed right,
    TEpipe_benchmark); requiring the exit from the same TE copy missed TE
    exons that are only partly TE (44 of 117 long-read-derived ones)."""
    ins, outs = {}, {}
    for key, direction, gene, te, strand, s, e, ctype in junctions:
        if strand not in ("+", "-") or gene in (None, ".", ""):
            continue
        te_side = direction in ("gene_to_te", "te_to_gene")
        if te_side and ctype not in NOVEL_CALL_TYPES:
            continue
        s, e = int(s), int(e)
        if direction in ("gene_to_te", "gene_to_other"):  # acceptor: base after the intron
            ins.setdefault((gene, strand), []).append((key, te_side, e + 1 if strand == "+" else s - 1))
        elif direction in ("te_to_gene", "other_to_gene"):  # donor: base before the intron
            outs.setdefault((gene, strand), []).append((key, te_side, s - 1 if strand == "+" else e + 1))
    paired = set()
    for (gene, strand), entering in ins.items():
        exits = outs.get((gene, strand), [])
        for k_in, te_in, acceptor in entering:
            for k_out, te_out, donor in exits:
                if not (te_in or te_out):
                    continue
                d = donor - acceptor if strand == "+" else acceptor - donor
                if 0 <= d <= max_exon:
                    if te_in:
                        paired.add(k_in)
                    if te_out:
                        paired.add(k_out)
    return paired


def call_kind(chimera_type):
    """"novel" / "annotated" / "antisense" for a chimera call, else None."""
    if chimera_type in NOVEL_CALL_TYPES:
        return "novel"
    if chimera_type in ANNOTATED_CALL_TYPES:
        return "annotated"
    if chimera_type in ANTISENSE_CALL_TYPES:
        return "antisense"
    return None
