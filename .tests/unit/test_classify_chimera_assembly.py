"""classify_chimera_assembly.py: every TE-carrying exon of an assembled
transcript is its own row, and a last exon entered at an annotated splice
is split into its annotated part and its new 3' extension."""
import csv
import gzip
import subprocess
import sys

from conftest import SCRIPTS

# GENE1 (+, chr1): exons [1000,1200) [2000,2200) [3000,3200) [4000,4200)
# GENE2 (-, chr2): exons [1000,1200) [2000,2200) [3000,3200); its last exon
#                  in transcript order is [1000,1200)
GENES = "chr1\t1000\t4200\tGENE1\t.\t+\nchr2\t1000\t3200\tGENE2\t.\t-\n"
EXONS = ("".join(f"chr1\t{s}\t{s + 200}\tGENE1\t.\t+\n" for s in (1000, 2000, 3000, 4000))
         + "".join(f"chr2\t{s}\t{s + 200}\tGENE2\t.\t-\n" for s in (1000, 2000, 3000)))
LAST_EXONS = "chr1\t4000\t4200\tTX1\t.\t+\nchr2\t1000\t1200\tTX2\t.\t-\n"
FIRST_EXONS = "chr1\t1000\t1200\tTX1\t.\t+\nchr2\t3000\t3200\tTX2\t.\t-\n"
INTRONS = ("chrom\tintron_start\tintron_end\tstrand\tupstream_exon\tdownstream_exon\n"
           "chr1\t1201\t2000\t+\tfirst\tinternal\n"
           "chr1\t2201\t3000\t+\tinternal\tinternal\n"
           "chr1\t3201\t4000\t+\tinternal\tlast\n"
           "chr2\t1201\t2000\t-\tinternal\tlast\n"
           "chr2\t2201\t3000\t-\tfirst\tinternal\n")
TES = {
    "TE_RET": ("chr1", 2500, 2700, "+"),   # in GENE1 intron 2
    "TE_UTR": ("chr1", 4100, 4150, "+"),   # in GENE1's annotated last exon
    "TE_MID": ("chr1", 4400, 4500, "+"),   # past the annotated end
    "TE_END": ("chr1", 4900, 5100, "+"),   # holds TB's 3' end (5000)
    "TE_NEW": ("chr1", 6000, 6100, "+"),   # a new last exon's acceptor
    "TE_FAR": ("chr1", 6300, 6400, "+"),   # same new last exon, farther in
    "TE_END2": ("chr2", 300, 450, "-"),    # holds TD's 3' end (400, minus)
    "TE_MID2": ("chr2", 600, 700, "-"),
}
TRANSCRIPTS = {
    # 1a: retained intron 2 holding a TE, plus a TE in the annotated 3' UTR
    "TA": ("chr1", "+", [(1000, 1200), (2000, 3200), (4000, 4200)]),
    # 1b: annotated last exon extended past its end through two TEs
    "TB": ("chr1", "+", [(1000, 1200), (2000, 2200), (3000, 3200), (4000, 5000)]),
    # a new splice into a TE: one row, the TE nearest the acceptor
    "TC": ("chr1", "+", [(1000, 1200), (2000, 2200), (6000, 6500)]),
    # 1b on the minus strand: last exon [400,1200) runs past 1000
    "TD": ("chr2", "-", [(400, 1200), (2000, 2200), (3000, 3200)]),
}


def run(tmp_path):
    def put(name, text):
        p = tmp_path / name
        p.write_text(text)
        return str(p)

    te_bed = "".join(f"{c}\t{s}\t{e}\t{t}\t.\t{st}\tB2\tSINE\t{t}_sub\n"
                     for t, (c, s, e, st) in TES.items())
    gtf = ""
    for tid, (c, st, ex) in TRANSCRIPTS.items():
        for s, e in ex:
            gtf += f'{c}\tS\texon\t{s + 1}\t{e}\t.\t{st}\t.\ttranscript_id "{tid}"; gene_id "M";\n'
    introns = tmp_path / "introns.tsv.gz"
    with gzip.open(introns, "wt") as fh:
        fh.write(INTRONS)
    out = tmp_path / "asm.tsv.gz"
    subprocess.run(
        [sys.executable, str(SCRIPTS / "classify_chimera_assembly.py"),
         "--gtf", put("st.gtf", gtf), "--genes", put("genes.bed", GENES),
         "--exons", put("exons.bed", EXONS), "--first-exons", put("first.bed", FIRST_EXONS),
         "--last-exons", put("last.bed", LAST_EXONS), "--te", put("te.bed", te_bed),
         "--annotated-introns", str(introns), "--require-tss-in-te",
         "--breakpoint-tolerance", "5", "--out", str(out)],
        check=True, capture_output=True)
    with gzip.open(out, "rt") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    by_tid = {}
    for r in rows:
        by_tid.setdefault(r["transcript_id"], set()).add(
            (r["te_id"], r["chimera_type"], r["chimera_status"]))
    return by_tid


def test_every_te_exon_is_a_row(tmp_path):
    # the 3' UTR TE used to hide the retained intron
    assert run(tmp_path)["TA"] == {
        ("TE_RET", "te_intron_retained", "novel"),
        ("TE_UTR", "te_terminated", "annotated"),
    }


def test_extended_last_exon_names_the_te_at_the_new_end(tmp_path):
    # annotated part: the UTR TE; new part: the TE holding the 3' end, not
    # TE_MID, the new TE nearest the gene
    assert run(tmp_path)["TB"] == {
        ("TE_UTR", "te_terminated", "annotated"),
        ("TE_END", "te_terminated", "extended"),
    }


def test_new_splice_into_te_is_one_row(tmp_path):
    assert run(tmp_path)["TC"] == {("TE_NEW", "te_terminated", "novel")}


def test_extended_last_exon_minus_strand(tmp_path):
    assert run(tmp_path)["TD"] == {("TE_END2", "te_terminated", "extended")}
