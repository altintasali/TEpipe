"""replaces_gene_exons gives the same answer for an assembled transcript as
for a junction call on the TE exon's own splice."""
from chimera_exon_context import replaces_gene_exons, replaces_gene_exons_transcript

# Gene on "+": exons at 100-200, 300-400 (skipped below), 600-700, 900-1000.
EXONS = {"G": [(100, 200), (300, 400), (600, 700), (900, 1000)]}


def test_te_terminated_counts_an_exon_the_last_intron_skips():
    # Transcript: gene exon 100-200, spliced over 300-400 into a TE last
    # exon at 500-550. Exons after the transcript end (600+) exist too, so
    # take a gene whose only skipped exon is inside the intron.
    exons = {"G": [(100, 200), (300, 400)]}
    tx = [(100, 200), (500, 550)]
    assert replaces_gene_exons_transcript(exons, "G", "te_terminated", "novel", "+", tx, 2) == "yes"
    assert replaces_gene_exons(exons, "G", "te_terminated", "novel", "+", 200, 500) == "yes"


def test_te_terminated_keeps_exons_when_nothing_is_skipped():
    exons = {"G": [(100, 200)]}
    tx = [(100, 200), (500, 550)]
    assert replaces_gene_exons_transcript(exons, "G", "te_terminated", "novel", "+", tx, 2) == "no"


def test_te_initiated_counts_an_exon_the_first_intron_skips():
    # TE first exon at 250-280, spliced over 300-400 into 600-700.
    exons = {"G": [(300, 400), (600, 700)]}
    tx = [(250, 280), (600, 700)]
    assert replaces_gene_exons_transcript(exons, "G", "te_initiated", "novel", "+", tx, 1) == "yes"
    assert replaces_gene_exons(exons, "G", "te_initiated", "novel", "+", 280, 600) == "yes"


def test_minus_strand_mirrors_plus():
    # Gene on "-": transcript order runs high -> low. Gene exon 900-1000,
    # spliced over 600-700 into a TE last exon at 400-450.
    exons = {"G": [(600, 700), (900, 1000)]}
    tx = [(400, 450), (900, 1000)]
    assert replaces_gene_exons_transcript(exons, "G", "te_terminated", "novel", "-", tx, 2) == "yes"
    exons = {"G": [(900, 1000)]}
    assert replaces_gene_exons_transcript(exons, "G", "te_terminated", "novel", "-", tx, 2) == "no"


def test_antisense_has_no_answer():
    assert replaces_gene_exons_transcript(EXONS, "G", "te_terminated", "antisense", "+",
                                          [(100, 200), (500, 550)], 2) == "."


# --- chimera_status for an assembled TE exon (classify_chimera_assembly) ---
from classify_chimera_assembly import te_exon_status


def status(ex, k, te_seg, introns, gene_exons):
    import classify_chimera_assembly as m
    exons_track = m_track(m, gene_exons)
    return te_exon_status(ex, k, "c", "+", te_seg, {"c": sorted(introns)}, exons_track, 0)


def m_track(m, gene_exons):
    import os
    import tempfile
    fd, p = tempfile.mkstemp(suffix=".bed")
    with os.fdopen(fd, "w") as fh:
        for s, e in gene_exons:
            fh.write(f"c\t{s}\t{e}\tG\t.\t+\n")
    try:
        return m.load_bed(p)
    finally:
        os.remove(p)


# Gene: exons 0-50, 100-150, 300-400 (0-based half-open); introns (50,100),
# (150,300) as annotated_introns stores them 0-based half-open.
GENE = [(0, 50), (100, 150), (300, 400)]
INTRONS = [(50, 100), (150, 300)]


def test_known_splices_and_te_in_annotated_exon_is_annotated():
    ex = [(0, 50), (100, 150), (300, 400)]
    assert status(ex, 1, (110, 140), INTRONS, GENE) == ("annotated", False)


def test_a_new_splice_is_novel():
    ex = [(0, 50), (120, 150), (300, 400)]  # new acceptor at 120
    assert status(ex, 1, (125, 140), INTRONS, GENE) == ("novel", False)


def test_internal_exon_keeping_an_intron_with_its_te_is_intron_retained():
    # exons 2 and 3 of a 4-exon gene fused, keeping intron (150, 200) with a TE
    gene = [(0, 50), (100, 150), (200, 250), (400, 450)]
    introns = [(50, 100), (150, 200), (250, 400)]
    ex = [(0, 50), (100, 250), (400, 450)]
    assert status(ex, 1, (160, 190), introns, gene) == ("novel", True)


def test_last_exon_running_past_its_annotated_end_is_extended():
    ex = [(0, 50), (100, 150), (300, 480)]  # annotated last exon ends at 400
    assert status(ex, 2, (420, 470), INTRONS, GENE) == ("extended", False)


def test_the_gene_exon_the_te_exon_is_part_of_is_not_replaced():
    # annotated promoter: the TE sits in the gene's own exon 1 (100-200),
    # which the transcript uses; nothing is skipped
    exons = {"G": [(100, 200), (300, 400)]}
    tx = [(100, 200), (300, 400)]
    assert replaces_gene_exons_transcript(exons, "G", "te_initiated", "annotated", "+", tx, 1) == "no"
    assert replaces_gene_exons(exons, "G", "te_initiated", "annotated", "+", 200, 300) == "no"
    # last exon used, extended past its end into a TE
    tx = [(100, 200), (300, 480)]
    assert replaces_gene_exons_transcript(exons, "G", "te_terminated", "extended", "+", tx, 2) == "no"


# --- replaced_exons: the exons themselves, the same rule as the yes/no ---
from chimera_exon_context import replaced_exons, replaced_exons_transcript  # noqa: E402


def test_te_in_intron_3_replaces_exons_1_to_3():
    # Gene on "+": exons 1-4; the TE (in intron 3, 450-480) spliced to exon 4.
    exons = {"G": [(100, 200), (250, 300), (350, 400), (600, 700)]}
    assert replaced_exons(exons, "G", "te_initiated", "novel", "+", 480, 600) == \
        [(100, 200), (250, 300), (350, 400)]
    assert replaced_exons_transcript(exons, "G", "te_initiated", "novel", "+",
                                     [(450, 480), (600, 700)], 1) == \
        [(100, 200), (250, 300), (350, 400)]


def test_alternative_first_exons_downstream_of_the_join_are_not_replaced():
    # Zbed3-like: three first exons (one inside the TE) and a shared last one.
    # The TE exon joins the second first exon: nothing upstream is lost, the
    # third first exon lies past the join.
    exons = {"G": [(100, 200), (300, 380), (450, 500), (900, 1000)]}
    tx = [(50, 200), (330, 380), (900, 1000)]
    assert replaced_exons_transcript(exons, "G", "te_initiated", "novel", "+", tx, 1) == []
    # joining the last exon directly replaces the two other first exons
    tx = [(50, 200), (900, 1000)]
    assert replaced_exons_transcript(exons, "G", "te_initiated", "novel", "+", tx, 1) == \
        [(300, 380), (450, 500)]


def test_exonized_lists_the_exons_its_introns_skip():
    exons = {"G": [(100, 200), (300, 400), (600, 700), (900, 1000)]}
    tx = [(100, 200), (500, 550), (900, 1000)]
    assert replaced_exons_transcript(exons, "G", "te_exonized", "novel", "+", tx, 2) == \
        [(300, 400), (600, 700)]


def test_yes_no_follows_the_list():
    exons = {"G": [(100, 200), (300, 400)]}
    for args in [("te_terminated", "novel", "+", 200, 500), ("te_initiated", "novel", "+", 280, 600)]:
        hit = replaced_exons(exons, "G", *args)
        assert replaces_gene_exons(exons, "G", *args) == ("yes" if hit else "no")
    assert replaced_exons(exons, "G", "te_terminated", "antisense", "+", 200, 500) is None
