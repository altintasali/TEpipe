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
#                                         (all three classify_chimera_assembly.py)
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
                                  ANNOTATED_INTERNAL_EXON, ANNOTATED_SPLICE})
ANTISENSE_CALL_TYPES = frozenset({ANTISENSE_TO_GENE})
CHIMERA_CALL_TYPES = NOVEL_CALL_TYPES | ANNOTATED_CALL_TYPES | ANTISENSE_CALL_TYPES
CALL_KINDS = ("novel", "annotated", "antisense")


def te_exon_partners(junctions):
    """Splice junctions that are the two sides of one TE exon.

    junctions: iterable of (key, direction, gene_id, te_id, strand,
    intron_start, intron_end, chimera_type), SJ.out.tab coordinates (1-based
    first/last intron base), strand = the junction's (transcript) strand.
    Returns the keys of novel gene_to_te / te_to_gene junctions that have a
    partner: same gene, TE and strand, other direction, and the transcript
    enters the TE (gene_to_te acceptor) before it leaves it (te_to_gene
    donor). Such a pair is a TE exon spliced into the gene: te_exonized.

    One junction cannot tell an exonized TE from a terminating one: the
    gene's annotated exons downstream of the donor say nothing about whether
    THIS transcript comes back out of the TE. Typing gene_to_te from the
    annotation called every TE-terminated transcript that leaves an internal
    exon te_exonized (0 of 172 simulated te_terminated chimeras typed right,
    TEpipe_benchmark)."""
    ins, outs = {}, {}
    for key, direction, gene, te, strand, s, e, ctype in junctions:
        if ctype not in NOVEL_CALL_TYPES or strand not in ("+", "-"):
            continue
        s, e = int(s), int(e)
        if direction == "gene_to_te":  # acceptor: the exon base after the intron
            ins.setdefault((gene, te, strand), []).append((key, e + 1 if strand == "+" else s - 1))
        elif direction == "te_to_gene":  # donor: the exon base before the intron
            outs.setdefault((gene, te, strand), []).append((key, s - 1 if strand == "+" else e + 1))
    paired = set()
    for k, entering in ins.items():
        for k_in, acceptor in entering:
            for k_out, donor in outs.get(k, []):
                if (acceptor <= donor) if k[2] == "+" else (acceptor >= donor):
                    paired.update((k_in, k_out))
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
