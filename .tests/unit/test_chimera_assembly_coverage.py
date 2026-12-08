"""chimera_assembly_coverage.py: which regions each assembly row is measured
over, and how per-sample depths become te_cov_vs_intron / end_continuity."""
import csv
import gzip
import subprocess
import sys

from conftest import SCRIPTS

SCRIPT = f"{SCRIPTS}/chimera_assembly_coverage.py"
HEAD = ["transcript_id", "chrom", "strand", "te_exon_start", "te_exon_end", "te_id",
        "matched_gene_id", "chimera_type", "chimera_status"]
# gene G (+) [1000, 40000), exons [1000,1200) [30000,30200) [39000,40000)
# R0: retained-intron TE at [5000,5300) inside exon [1000..30200) (1-based start)
# R1: last exon [39000, 40500) runs 500 bp past the annotated end into TE2
# R2: annotated row: not measured
ROWS = [
    ["T1", "chr1", "+", "1001", "30200", "TE1", "G", "te_intron_retained", "novel"],
    ["T2", "chr1", "+", "39001", "40500", "TE2", "G", "te_terminated", "extended"],
    ["T3", "chr1", "+", "1001", "1200", "TE1", "G", "te_initiated", "annotated"],
]


def write(path, rows):
    with open(path, "w") as fh:
        fh.write("".join("\t".join(map(str, r)) + "\n" for r in rows))


def setup(tmp_path):
    with gzip.open(tmp_path / "t.tsv.gz", "wt") as fh:
        fh.write("\t".join(HEAD) + "\n" + "".join("\t".join(r) + "\n" for r in ROWS))
    write(tmp_path / "genes.bed", [["chr1", 1000, 40000, "G", ".", "+"]])
    write(tmp_path / "exons.bed", [["chr1", s, e, "G", ".", "+"]
                                   for s, e in [(1000, 1200), (30000, 30200), (39000, 40000)]])
    write(tmp_path / "te.bed", [["chr1", 5000, 5300, "TE1", ".", "+"],
                                ["chr1", 40100, 40400, "TE2", ".", "+"]])
    subprocess.run([sys.executable, SCRIPT, "regions", "--transcripts", tmp_path / "t.tsv.gz",
                    "--genes", tmp_path / "genes.bed", "--exons", tmp_path / "exons.bed",
                    "--te", tmp_path / "te.bed", "--out", tmp_path / "reg.bed"], check=True)
    return [l.rstrip("\n").split("\t") for l in open(tmp_path / "reg.bed")]


def test_regions(tmp_path):
    reg = setup(tmp_path)
    by = {}
    for c, s, e, name in reg:
        by.setdefault(name, []).append((int(s), int(e)))
    assert by["0:te"] == [(5000, 5300)]
    # background: the gene's intronic sequence outside the assembled exon,
    # nearest first, 20 kb at most
    bg = by["0:bg"]
    assert bg == [(30200, 39000)]  # the other intron; the retained one is the exon itself
    assert all(not (s < 30200 and e > 1000) for s, e in bg)
    # extended row: 50 bp either side of the annotated end at 40000
    assert by["1:ann"] == [(39950, 40000)] and by["1:past"] == [(40000, 40050)]
    assert not any(k.startswith("2:") for k in by)  # annotated: not measured


def test_combine(tmp_path):
    reg = setup(tmp_path)
    # bedcov rows: chrom start end name sum-of-depth; S1 has TE depth 100,
    # S2 has TE depth 40 -> S1 is used
    depth = {"S1": {"0:te": 100, "0:bg": 2, "1:te": 30, "1:bg": 0, "1:ann": 50, "1:past": 10},
             "S2": {"0:te": 40, "0:bg": 40, "1:te": 5, "1:bg": 5, "1:ann": 50, "1:past": 50}}
    paths = []
    for smp, d in depth.items():
        p = tmp_path / f"{smp}.tsv"
        write(p, [[c, s, e, n, d[n] * (int(e) - int(s))] for c, s, e, n in reg])
        paths.append(p)
    subprocess.run([sys.executable, SCRIPT, "combine", "--transcripts", tmp_path / "t.tsv.gz",
                    "--regions", tmp_path / "reg.bed", "--bedcov", *paths,
                    "--out", tmp_path / "cov.tsv.gz"], check=True)
    out = {r["transcript_id"]: r for r in csv.DictReader(gzip.open(tmp_path / "cov.tsv.gz", "rt"),
                                                        delimiter="\t")}
    assert set(out) == {"T1", "T2"}
    assert out["T1"]["te_cov_vs_intron"] == "50.0"   # 100 / 2, from S1
    assert out["T1"]["end_continuity"] == "."
    assert out["T2"]["te_cov_vs_intron"] == "300.0"  # 30 / floor 0.1
    assert out["T2"]["end_continuity"] == "0.2"      # 10 / 50, from S1
