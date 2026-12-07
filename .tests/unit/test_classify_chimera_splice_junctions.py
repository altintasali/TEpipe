"""chimera_type classification for the SJ.out.tab screen.

Bug fixed here (2026): chimera_type used to be decided from where the TE's
own span sits relative to the GENE's overall genomic span (TE entirely
upstream of the gene -> te_initiated; entirely downstream -> te_terminated;
anywhere else, including squarely inside an intron -> te_exonized). That
missed the main case this screen exists to catch: a TE sitting in an
intron, acting as an alternative promoter that splices directly into a
downstream exon (donor in TE, acceptor in a gene exon -- direction
te_to_gene), used to be scored te_exonized purely because its coordinates
fall inside the gene's span, even though the junction itself says "this
transcript starts here". In mouse oocytes/early embryos, intronic
MT2/MERVL promoters are a large share of the real TE-initiated transcripts.

Fixed classification (see classify_chimera_splice_junctions.py's module
docstring for the full reasoning): decided from the junction's DIRECTION
plus the gene's own annotated EXON STRUCTURE (exons.bed), not TE-vs-gene-
span containment. Whether the TE takes the place of gene exons (an
intronic promoter skipping the gene's first exon, a TE ending the
transcript before the gene's last one) is replaces_gene_exons, not part of
chimera_type.

These tests run the real CLI end to end (small BED/SJ.out.tab fixtures),
the same way test_chimera_evidence.py drives chimera_evidence.py, because
the classification logic depends on gene_exon_positions built from the
loaded exons.bed inside main() -- there is no smaller unit to call directly
without duplicating that setup.
"""
import subprocess
import sys
from pathlib import Path

SCRIPT = (Path(__file__).resolve().parents[2] / "workflow" / "scripts"
          / "classify_chimera_splice_junctions.py")


def classify(tmp_path, genes, exons, te, sj):
    (tmp_path / "genes.bed").write_text(genes)
    (tmp_path / "exons.bed").write_text(exons)
    (tmp_path / "te.bed").write_text(te)
    (tmp_path / "SJ.out.tab").write_text(sj)
    out = tmp_path / "out.tsv"
    subprocess.run(
        [sys.executable, str(SCRIPT),
         "--sj", str(tmp_path / "SJ.out.tab"),
         "--genes", str(tmp_path / "genes.bed"),
         "--exons", str(tmp_path / "exons.bed"),
         "--te", str(tmp_path / "te.bed"),
         "--sample", "S1", "--min-unique-reads", "1",
         "--out", str(out)],
        check=True, capture_output=True,
    )
    with open(out) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        lines = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    return [dict(zip(header, line)) for line in lines]


# --- "+" strand ---------------------------------------------------------

def test_te_into_the_genes_own_first_exon_keeps_the_gene_exons(tmp_path):
    """Classic case: TE sits before the gene's only/first exon and splices
    straight into it -- donor in TE, acceptor at the gene's own most-5'
    annotated exon, nothing else annotated further upstream."""
    rows = classify(
        tmp_path,
        genes="chr1\t99\t6000\tXyz\t.\t+\n",
        exons="chr1\t1999\t2300\tXyz\t.\t+\n",
        te="chr1\t100\t500\tTE1\t.\t+\tLTR\tLTR\tTE1sub\n",
        sj="chr1\t501\t1999\t1\t1\t0\t9\t1\t33\n",
    )
    assert len(rows) == 1
    r = rows[0]
    assert r["direction"] == "te_to_gene"
    assert r["chimera_type"] == "te_initiated"
    assert r["replaces_gene_exons"] == "no"


def test_intronic_te_promoter_skipping_an_earlier_exon_replaces_gene_exons(tmp_path):
    """The bug's exact repro shape: TE sits inside an intron and splices
    into a downstream (non-first) exon, skipping the gene's actual first
    exon. Old logic: te_exonized (TE coordinates fall inside the gene
    span). Fixed: te_initiated, detail=internal."""
    rows = classify(
        tmp_path,
        genes="chr1\t1999\t6000\tAbc\t.\t+\n",
        exons="chr1\t1999\t2300\tAbc\t.\t+\nchr1\t4999\t5300\tAbc\t.\t+\n",
        te="chr1\t2999\t3500\tMT2_Mm_dup2\t.\t+\tERVL\tLTR\tMT2_Mm\n",
        sj="chr1\t3401\t4999\t1\t1\t0\t9\t1\t33\n",
    )
    assert len(rows) == 1
    r = rows[0]
    assert r["direction"] == "te_to_gene"
    assert r["chimera_type"] == "te_initiated"
    assert r["replaces_gene_exons"] == "yes"


def test_one_junction_into_a_te_is_terminated_even_if_the_gene_continues(tmp_path):
    """gene_to_te alone: te_terminated, although the annotation has a further
    exon downstream -- one junction does not show this transcript comes back
    out of the TE (typing it te_exonized from the annotation mistyped every
    TE-terminated transcript leaving an internal exon)."""
    rows = classify(
        tmp_path,
        genes="chr1\t99\t8000\tXyz\t.\t+\n",
        exons="chr1\t199\t500\tXyz\t.\t+\nchr1\t6999\t7300\tXyz\t.\t+\n",
        te="chr1\t2999\t3500\tTE1\t.\t+\tLTR\tLTR\tTE1sub\n",
        sj="chr1\t501\t2999\t1\t1\t0\t9\t1\t33\n",
    )
    assert len(rows) == 1
    assert rows[0]["chimera_type"] == "te_terminated"
    assert rows[0]["replaces_gene_exons"] == "yes", "the gene's last exon is skipped"


def test_te_exonized_from_both_junctions_of_the_te_exon(tmp_path):
    """Into the TE (gene_to_te) and back out into the gene (te_to_gene), same
    strand, entry before exit: both junctions are te_exonized."""
    rows = classify(
        tmp_path,
        genes="chr1\t99\t8000\tXyz\t.\t+\n",
        exons="chr1\t199\t500\tXyz\t.\t+\nchr1\t6999\t7300\tXyz\t.\t+\n",
        te="chr1\t2999\t3500\tTE1\t.\t+\tLTR\tLTR\tTE1sub\n",
        sj="chr1\t501\t2999\t1\t1\t0\t9\t1\t33\nchr1\t3401\t6999\t1\t1\t0\t9\t1\t33\n",
    )
    assert [r["direction"] for r in rows] == ["gene_to_te", "te_to_gene"]
    assert [r["chimera_type"] for r in rows] == ["te_exonized", "te_exonized"]
    assert [r["replaces_gene_exons"] for r in rows] == ["no", "no"]


def test_te_terminated_when_nothing_annotated_follows_the_te(tmp_path):
    """gene_to_te with no further annotated exon past the TE -- nothing
    known follows, so this plausibly ends the transcript."""
    rows = classify(
        tmp_path,
        genes="chr1\t99\t4000\tXyz\t.\t+\n",
        exons="chr1\t199\t500\tXyz\t.\t+\n",
        te="chr1\t2999\t3500\tTE1\t.\t+\tLTR\tLTR\tTE1sub\n",
        sj="chr1\t501\t2999\t1\t1\t0\t9\t1\t33\n",
    )
    assert len(rows) == 1
    r = rows[0]
    assert r["direction"] == "gene_to_te"
    assert r["chimera_type"] == "te_terminated"
    assert r["replaces_gene_exons"] == "no"


# --- "-" strand (transcript order runs high -> low genomic coordinate) --

def test_te_upstream_minus_strand(tmp_path):
    rows = classify(
        tmp_path,
        genes="chr1\t99\t8000\tXyz\t.\t-\n",
        exons="chr1\t199\t500\tXyz\t.\t-\n",
        te="chr1\t2999\t3500\tTE1\t.\t-\tLTR\tLTR\tTE1sub\n",
        sj="chr1\t501\t2999\t2\t1\t0\t9\t1\t33\n",
    )
    assert len(rows) == 1
    r = rows[0]
    assert r["direction"] == "te_to_gene"
    assert r["chimera_type"] == "te_initiated"
    assert r["replaces_gene_exons"] == "no"


def test_intronic_te_promoter_minus_strand(tmp_path):
    """Same skipped-first-exon shape as the "+" repro, mirrored: the gene's
    real first exon (highest coordinate on "-") lies beyond the TE, and the
    junction splices into a lower-coordinate, non-first exon."""
    rows = classify(
        tmp_path,
        genes="chr1\t99\t8000\tXyz\t.\t-\n",
        exons="chr1\t6999\t7300\tXyz\t.\t-\nchr1\t199\t500\tXyz\t.\t-\n",
        te="chr1\t2999\t3500\tTE1\t.\t-\tLTR\tLTR\tTE1sub\n",
        sj="chr1\t501\t2999\t2\t1\t0\t9\t1\t33\n",
    )
    assert len(rows) == 1
    r = rows[0]
    assert r["direction"] == "te_to_gene"
    assert r["chimera_type"] == "te_initiated"
    assert r["replaces_gene_exons"] == "yes"


def test_te_exonized_minus_strand(tmp_path):
    """Mirrored: on "-" the transcript enters the TE at its higher coordinate
    (3400) and leaves it lower (3100)."""
    rows = classify(
        tmp_path,
        genes="chr1\t99\t8000\tXyz\t.\t-\n",
        exons="chr1\t6999\t7300\tXyz\t.\t-\nchr1\t199\t500\tXyz\t.\t-\n",
        te="chr1\t2999\t3500\tTE1\t.\t-\tLTR\tLTR\tTE1sub\n",
        sj="chr1\t3401\t6999\t2\t1\t0\t9\t1\t33\nchr1\t501\t3099\t2\t1\t0\t9\t1\t33\n",
    )
    by_dir = {r["direction"]: r["chimera_type"] for r in rows}
    assert by_dir == {"gene_to_te": "te_exonized", "te_to_gene": "te_exonized"}


def test_exit_before_entry_is_not_a_te_exon(tmp_path):
    """A te_to_gene junction upstream of the gene_to_te one (transcript
    order) is not the other side of the same TE exon."""
    rows = classify(
        tmp_path,
        genes="chr1\t99\t8000\tXyz\t.\t+\n",
        exons="chr1\t199\t500\tXyz\t.\t+\nchr1\t6999\t7300\tXyz\t.\t+\n",
        te="chr1\t2999\t3500\tTE1\t.\t+\tLTR\tLTR\tTE1sub\n",
        # out of the TE at 3100 (-> exon 2), into it at 3401 (from exon 1)
        sj="chr1\t3101\t6999\t1\t1\t0\t9\t1\t33\nchr1\t501\t3400\t1\t1\t0\t9\t1\t33\n",
    )
    by_dir = {r["direction"]: r["chimera_type"] for r in rows}
    assert by_dir == {"te_to_gene": "te_initiated", "gene_to_te": "te_terminated"}


def test_te_terminated_minus_strand(tmp_path):
    rows = classify(
        tmp_path,
        genes="chr1\t99\t8000\tXyz\t.\t-\n",
        exons="chr1\t6999\t7300\tXyz\t.\t-\n",
        te="chr1\t2999\t3500\tTE1\t.\t-\tLTR\tLTR\tTE1sub\n",
        sj="chr1\t3001\t6999\t2\t1\t0\t9\t1\t33\n",
    )
    assert len(rows) == 1
    r = rows[0]
    assert r["direction"] == "gene_to_te"
    assert r["chimera_type"] == "te_terminated"
    assert r["replaces_gene_exons"] == "no"


def test_chimera_type_vocabulary_matches_the_assembly_screen(tmp_path):
    """No new values leak into chimera_type itself -- cross-screen "TE
    type" comparisons in the report only make sense if both screens draw
    from the same label set. Whether gene exons are skipped lives in
    replaces_gene_exons instead."""
    rows = classify(
        tmp_path,
        genes="chr1\t1999\t6000\tAbc\t.\t+\n",
        exons="chr1\t1999\t2300\tAbc\t.\t+\nchr1\t4999\t5300\tAbc\t.\t+\n",
        te="chr1\t2999\t3500\tMT2_Mm_dup2\t.\t+\tERVL\tLTR\tMT2_Mm\n",
        sj="chr1\t3401\t4999\t1\t1\t0\t9\t1\t33\n",
    )
    assert rows[0]["chimera_type"] in ("te_initiated", "te_terminated", "te_exonized")


# --- annotated junctions: typed by the TE exon's GTF position ------------

def classify_annotated(tmp_path, intron_row, te, sj, strand="+"):
    """One gene with exons 1000-1200, 2000-2200, 3000-3200, 4000-4200
    (0-based BED), an annotated_introns.tsv.gz row for the junction, and a
    TE inside one of the exons."""
    import gzip
    (tmp_path / "introns.tsv.gz").write_bytes(gzip.compress(
        ("chrom\tintron_start\tintron_end\tstrand\tupstream_exon\tdownstream_exon\n"
         + intron_row).encode()))
    (tmp_path / "genes.bed").write_text(f"chr1\t1000\t4200\tG\t.\t{strand}\n")
    (tmp_path / "exons.bed").write_text("".join(
        f"chr1\t{s}\t{s + 200}\tG\t.\t{strand}\n" for s in (1000, 2000, 3000, 4000)))
    (tmp_path / "te.bed").write_text(te)
    (tmp_path / "SJ.out.tab").write_text(sj)
    out = tmp_path / "out.tsv"
    subprocess.run(
        [sys.executable, str(SCRIPT),
         "--sj", str(tmp_path / "SJ.out.tab"),
         "--genes", str(tmp_path / "genes.bed"),
         "--exons", str(tmp_path / "exons.bed"),
         "--te", str(tmp_path / "te.bed"),
         "--annotated-introns", str(tmp_path / "introns.tsv.gz"),
         "--sample", "S1", "--min-unique-reads", "1",
         "--out", str(out)],
        check=True, capture_output=True,
    )
    with open(out) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t"))) for line in fh if line.strip()]


TE_E2 = "chr1\t2100\t2200\tTE2\t.\t+\tLTR\tLTR\tTE2sub\n"   # in exon 2, at its donor
TE_E1 = "chr1\t1100\t1200\tTE1\t.\t+\tLTR\tLTR\tTE1sub\n"   # in exon 1, at its donor
TE_E4 = "chr1\t4000\t4100\tTE4\t.\t+\tLTR\tLTR\tTE4sub\n"   # in exon 4, at its acceptor


def test_annotated_junction_out_of_an_internal_te_exon_is_exonized(tmp_path):
    """The TE in internal exon 2 splicing to exon 3 is an annotated
    te_exonized exon, not te_initiated, and keeps exon 1."""
    rows = classify_annotated(
        tmp_path, "chr1\t2201\t3000\t+\tinternal\tinternal\n", TE_E2,
        "chr1\t2201\t3000\t1\t1\t1\t9\t1\t33\n")
    r = rows[0]
    assert r["direction"] == "te_to_gene"
    assert (r["chimera_type"], r["chimera_status"]) == ("te_exonized", "annotated")
    assert r["replaces_gene_exons"] == "no"


def test_annotated_junction_out_of_a_first_te_exon_is_initiated(tmp_path):
    rows = classify_annotated(
        tmp_path, "chr1\t1201\t2000\t+\tfirst\tinternal\n", TE_E1,
        "chr1\t1201\t2000\t1\t1\t1\t9\t1\t33\n")
    assert (rows[0]["chimera_type"], rows[0]["chimera_status"]) == ("te_initiated", "annotated")


def test_annotated_junction_into_a_last_te_exon_is_terminated(tmp_path):
    rows = classify_annotated(
        tmp_path, "chr1\t3201\t4000\t+\tinternal\tlast\n", TE_E4,
        "chr1\t3201\t4000\t1\t1\t1\t9\t1\t33\n")
    r = rows[0]
    assert r["direction"] == "gene_to_te"
    assert (r["chimera_type"], r["chimera_status"]) == ("te_terminated", "annotated")


def test_annotated_junction_minus_strand_uses_transcript_order(tmp_path):
    """On '-', exon 4 (genome-last) is the first exon: a TE at its donor
    (genome start) splicing to exon 3 is te_initiated."""
    te = "chr1\t4000\t4100\tTE4\t.\t-\tLTR\tLTR\tTE4sub\n"
    rows = classify_annotated(
        tmp_path, "chr1\t3201\t4000\t-\tfirst\tinternal\n", te,
        "chr1\t3201\t4000\t2\t2\t1\t9\t1\t33\n", strand="-")
    r = rows[0]
    assert r["direction"] == "te_to_gene"
    assert (r["chimera_type"], r["chimera_status"]) == ("te_initiated", "annotated")
