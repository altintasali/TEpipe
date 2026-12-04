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
