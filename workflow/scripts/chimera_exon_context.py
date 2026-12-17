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
CALL_KINDS = ("novel", "extended", "annotated", "antisense")


# Longest TE exon te_exon_partners pairs across (entry acceptor to exit donor);
# TE exons are typically a few hundred bp at most.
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
    exon te_exonized; requiring the exit from the same TE copy missed TE
    exons that are only partly TE."""
    ins, outs = {}, {}
    for key, direction, gene, _te, strand, s, e, ctype in junctions:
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


def chimeric_te_exon_partners(events, max_exon=MAX_TE_EXON_BP):
    """te_exon_partners for chimeric-read events. events: iterable of
    (key, row) with the classify_chimera_chimeric_reads.py columns. STAR's
    donor/acceptor breakpoints are the intron's first base on each side, so
    on one chromosome the intron is (min, max) of the two; the gene's strand
    stands in for the transcript's (novel calls run on it). Only novel calls
    pair, as for splice junctions."""
    rows = []
    for key, r in events:
        if r.get("donor_chrom") != r.get("acceptor_chrom"):
            continue
        try:
            d, a = int(r["donor_breakpoint"]), int(r["acceptor_breakpoint"])
        except (KeyError, ValueError):
            continue
        ctype = r.get("chimera_type") if r.get("chimera_status") == "novel" else "."
        rows.append((key, r.get("direction"), r.get("gene_id"), r.get("te_id"),
                     r.get("gene_strand"), min(d, a), max(d, a), ctype))
    return te_exon_partners(rows, max_exon)


def call_kind(chimera_type):
    """"novel" / "annotated" / "antisense" for a chimera call, else None."""
    if chimera_type in NOVEL_CALL_TYPES:
        return "novel"
    if chimera_type in ANNOTATED_CALL_TYPES:
        return "annotated"
    if chimera_type in ANTISENSE_CALL_TYPES:
        return "antisense"
    return None


# ---------------------------------------------------------------------------
# The reported classification. Every screen's own labels above (which say how
# the call was made) are reported as four columns that each answer one
# question:
#
#   chimera_type         what the TE does in the transcript
#                          te_initiated   the transcript starts in the TE
#                          te_exonized    the TE is a new internal exon
#                          te_intron_retained  the TE lies in an intron
#                                         kept inside an internal exon
#                                         between two annotated splices
#                                         (assembly)
#                          te_terminated  the transcript ends in the TE
#                          te_only        an unspliced transcript inside the
#                                         TE, joined to nothing (assembly)
#   chimera_status       from two questions about the TE exon: is every
#                        splice joining it to the gene an annotated intron,
#                        and is its TE sequence already annotated exon
#                        sequence? annotated: yes to both; novel: a new
#                        splice (or, for an internal exon, new TE sequence);
#                        extended: known splices, but the first or last
#                        exon's free end runs past the annotated one into
#                        the TE (assembly); antisense: the transcript runs
#                        opposite the gene's strand; "." for te_only. The
#                        junction screens see splices only, so they answer
#                        the first question alone.
#   replaces_gene_exons  yes: the TE takes the place of gene exons (a
#                        te_initiated transcript misses the gene's first
#                        exon(s), a te_terminated one its last, a te_exonized
#                        TE exon stands in for internal ones); no: every gene
#                        exon on that side is kept; "." when there is no gene
#                        or the call is antisense
#   splice_site          in_te: the splice site joining the TE side to the
#                        gene is inside the TE; near_te: it is in the same
#                        new exon, up to a few kb from the TE (the
#                        splice-junction screen's near-TE routes); "." when
#                        no junction is measured (assembly)
#
# A gene-TE chimera is one (gene_id, te_id, chimera_type, chimera_status,
# replaces_gene_exons) shape: different shapes of the same pair are different
# transcripts and are reported, and counted, separately.
CHIMERA_TYPES = ("te_initiated", "te_exonized", "te_intron_retained", "te_terminated",
                 "te_only")
CHIMERA_STATUSES = CALL_KINDS

# labels that fix the type themselves; the others take it from where the TE
# sits (role_hint)
_LABEL_SHAPE = {
    "te_initiated": ("te_initiated", "novel"),
    "te_exonized": ("te_exonized", "novel"),
    "te_terminated": ("te_terminated", "novel"),
    "te_initiated_intergenic": ("te_initiated", "novel"),
    "unspliced_te_only": ("te_only", "."),
    ANNOTATED_PROMOTER: ("te_initiated", "annotated"),
    ANNOTATED_INTERNAL_EXON: ("te_exonized", "annotated"),
    ANNOTATED_TERMINAL_EXON: ("te_terminated", "annotated"),
}


def role_from_direction(direction):
    """chimera_type implied by a junction's direction (donor -> acceptor,
    in transcript order): out of the TE is te_initiated, into it
    te_terminated."""
    if direction in ("te_to_gene", "te_upstream_to_gene"):
        return "te_initiated"
    if direction in ("gene_to_te", "gene_to_te_downstream"):
        return "te_terminated"
    return "."


def role_from_exon_rank(rank, n_exons):
    """chimera_type implied by which exon of an assembled transcript holds
    the TE."""
    try:
        rank, n_exons = int(rank), int(n_exons)
    except (TypeError, ValueError):
        return "."
    if rank == 1:
        return "te_initiated"
    if rank == n_exons:
        return "te_terminated"
    return "te_exonized"


def shape(label, role_hint="."):
    """(chimera_type, chimera_status) for a screen's own label; role_hint
    (role_from_direction / role_from_exon_rank) types the labels that say
    only annotated or antisense. ('.', '.') for an untyped event."""
    if label in _LABEL_SHAPE:
        return _LABEL_SHAPE[label]
    kind = call_kind(label)
    if kind is None or role_hint == ".":
        return (".", ".")
    return (role_hint, kind)


def _exons_between(gene_exon_positions, gene_id, lo, hi):
    """gene_id's exons lying entirely inside the open interval (lo, hi)."""
    return [(s, e) for s, e in gene_exon_positions.get(gene_id, []) if lo < s and e < hi]


def _skipped_exons(gene_exon_positions, gene_id, pos, gene_strand, side, used):
    """gene_id's exons entirely upstream ("up") or downstream ("down") of
    pos, transcript-wise, other than an exon overlapping `used` (lo, hi):
    the gene exon the TE exon itself is part of is used, not replaced."""
    lo, hi = used
    out = []
    for s, e in gene_exon_positions.get(gene_id, []):
        if s <= hi and lo <= e:
            continue
        before = s > pos if gene_strand == "-" else e < pos
        after = e < pos if gene_strand == "-" else s > pos
        if (side == "up" and before) or (side == "down" and after):
            out.append((s, e))
    return out


def _applies(gene_id, chimera_status, gene_strand):
    return (chimera_status in ("novel", "extended", "annotated")
            and gene_id not in (None, ".", "") and gene_strand in ("+", "-"))


def replaced_exons(gene_exon_positions, gene_id, chimera_type, chimera_status,
                   gene_strand, donor_pos, acceptor_pos):
    """The gene exons a junction call replaces (sorted (start, end) in
    exons.bed coordinates), or None where the question does not apply:
    te_initiated, the gene's exons upstream of the acceptor; te_terminated,
    downstream of the donor; te_exonized, inside the junction's intron.
    exons.bed is the union of every transcript's exons, so an alternative
    exon the gene's other isoforms use counts too. The gene exon holding the
    TE side's splice site is the one the junction uses, not a replaced one."""
    if not _applies(gene_id, chimera_status, gene_strand):
        return None
    d, a = int(donor_pos), int(acceptor_pos)
    if chimera_type == "te_initiated":
        hit = _skipped_exons(gene_exon_positions, gene_id, a, gene_strand, "up", (d - 1, d + 1))
    elif chimera_type == "te_terminated":
        hit = _skipped_exons(gene_exon_positions, gene_id, d, gene_strand, "down", (a - 1, a + 1))
    elif chimera_type == "te_exonized":
        hit = _exons_between(gene_exon_positions, gene_id, min(d, a), max(d, a))
    else:
        return None
    return sorted(set(hit))


def replaces_gene_exons(gene_exon_positions, gene_id, chimera_type, chimera_status,
                        gene_strand, donor_pos, acceptor_pos):
    """yes / no / "." for a junction call (donor and acceptor positions in
    genome coordinates): yes when replaced_exons finds any."""
    hit = replaced_exons(gene_exon_positions, gene_id, chimera_type, chimera_status,
                         gene_strand, donor_pos, acceptor_pos)
    return "." if hit is None else ("yes" if hit else "no")


def replaced_exons_transcript(gene_exon_positions, gene_id, chimera_type,
                              chimera_status, gene_strand, exons, te_rank):
    """replaced_exons for an assembled transcript (exons: sorted
    [(start, end)] in genome order, te_rank 1-based in transcript order),
    by the same rule as a junction call on the TE exon's own splice:
    te_initiated, gene exons wholly upstream of the acceptor after the TE
    exon; te_terminated, wholly downstream of the donor before it;
    te_exonized, wholly inside one of the two introns around the TE exon.
    None where the question does not apply."""
    if not _applies(gene_id, chimera_status, gene_strand):
        return None
    ex = list(exons) if gene_strand == "+" else list(exons)[::-1]  # transcript order
    i = int(te_rank) - 1
    plus = gene_strand == "+"
    if chimera_type == "te_initiated":
        if not 0 <= i < len(ex) - 1:
            return None
        acceptor = ex[i + 1][0] if plus else ex[i + 1][1]
        hit = _skipped_exons(gene_exon_positions, gene_id, acceptor, gene_strand, "up", ex[i])
    elif chimera_type == "te_terminated":
        if not 0 < i < len(ex):
            return None
        donor = ex[i - 1][1] if plus else ex[i - 1][0]
        hit = _skipped_exons(gene_exon_positions, gene_id, donor, gene_strand, "down", ex[i])
    elif chimera_type in ("te_exonized", "te_intron_retained"):
        if not 0 < i < len(ex) - 1:
            return None
        g = sorted([ex[i - 1], ex[i], ex[i + 1]])
        hit = (_exons_between(gene_exon_positions, gene_id, g[0][1], g[1][0])
               + _exons_between(gene_exon_positions, gene_id, g[1][1], g[2][0]))
    else:
        return None
    return sorted(set(hit))


def replaces_gene_exons_transcript(gene_exon_positions, gene_id, chimera_type,
                                   chimera_status, gene_strand, exons, te_rank):
    """replaces_gene_exons for an assembled transcript: yes when
    replaced_exons_transcript finds any (same arguments)."""
    hit = replaced_exons_transcript(gene_exon_positions, gene_id, chimera_type,
                                    chimera_status, gene_strand, exons, te_rank)
    return "." if hit is None else ("yes" if hit else "no")


def load_gene_exon_positions(path, gene_ids=None):
    """{gene_id: [(start, end), ...]} from exons.bed (all genes, or
    gene_ids only)."""
    from gz_io import open_read
    out = {}
    with open_read(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4 and (gene_ids is None or f[3] in gene_ids):
                out.setdefault(f[3], []).append((int(f[1]), int(f[2])))
    return out


def chimera_id(gene_id, te_id, chimera_type, chimera_status, replaces):
    """One shape's row name, shared by every count matrix:
    gene:te:type:status[:replaces_exons|keeps_exons]."""
    tail = {"yes": ":replaces_exons", "no": ":keeps_exons"}.get(replaces, "")
    return f"{gene_id}:{te_id}:{chimera_type}:{chimera_status}{tail}"


# One class per row for the report's bar charts and IGV colours: the status
# and the type together (novel calls also split off the assembly screen's
# te_initiated transcripts with no gene).
REPORT_CLASSES = {
    "te_initiated": "TE-initiated",
    "te_initiated_no_gene": "TE-initiated, no gene",
    "te_exonized": "TE-exonized",
    "te_intron_retained": "TE in a retained intron",
    "te_terminated": "TE-terminated",
    "extended_te_initiated": "Extended, TE-initiated",
    "extended_te_terminated": "Extended, TE-terminated",
    "annotated_te_initiated": "Annotated, TE-initiated",
    "annotated_te_exonized": "Annotated, TE-exonized",
    "annotated_te_terminated": "Annotated, TE-terminated",
    "antisense": "Antisense to the gene",
    "te_only": "TE only (unspliced)",
}


def report_class(row):
    """REPORT_CLASSES key for an event or transcript row, "." if untyped."""
    ctype, status = row.get("chimera_type", "."), row.get("chimera_status", ".")
    if ctype == "te_only":
        return "te_only"
    if status == "antisense":
        return "antisense"
    if status in ("annotated", "extended") and ctype != ".":
        return f"{status}_{ctype}"
    if status == "novel":
        gene = row.get("matched_gene_id", row.get("gene_id", "."))
        return ctype + ("_no_gene" if gene in (".", "") else "")
    return "."


SHAPE_COLUMNS = ["chimera_type", "chimera_status", "replaces_gene_exons",
                 "splice_site", "splice_site_distance_bp"]
