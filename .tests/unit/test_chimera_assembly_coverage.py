"""chimera_assembly_coverage.py: which regions each assembly row is measured
over, and how per-sample depths become te_cov_vs_intron."""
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
                    "--te", tmp_path / "te.bed", "--out", tmp_path / "reg.bed",
                    "--merged", tmp_path / "merged.bed"], check=True)
    return [line.rstrip("\n").split("\t") for line in open(tmp_path / "reg.bed")]


def test_regions(tmp_path):
    reg = setup(tmp_path)
    by = {}
    for _c, s, e, name in reg:
        by.setdefault(name, []).append((int(s), int(e)))
    assert by["0:te"] == [(5000, 5300)]
    # background: the gene's intronic sequence outside the assembled exon,
    # nearest first, 20 kb at most
    bg = by["0:bg"]
    assert bg == [(30200, 39000)]  # the other intron; the retained one is the exon itself
    assert all(not (s < 30200 and e > 1000) for s, e in bg)
    assert by["1:te"] == [(40100, 40400)]
    assert not any(k.endswith((":ann", ":past")) for k in by)
    assert not any(k.startswith("2:") for k in by)  # annotated: not measured


def test_combine(tmp_path):
    reg = setup(tmp_path)
    # bedcov rows: chrom start end name sum-of-depth; S1 has TE depth 100,
    # S2 has TE depth 40 -> S1 is used
    depth = {"S1": {"0:te": 100, "0:bg": 2, "1:te": 30, "1:bg": 0},
             "S2": {"0:te": 40, "0:bg": 40, "1:te": 5, "1:bg": 5}}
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
    assert out["T2"]["te_cov_vs_intron"] == "300.0"  # 30 / floor 0.1
    assert "end_continuity" not in out["T2"]


def test_sum_reads_one_depth_stream(tmp_path):
    reg = setup(tmp_path)
    merged = [line.split("\t") for line in open(tmp_path / "merged.bed")]
    # merged spans cover every region, without overlap
    assert all(int(e) > int(s) for _, s, e in merged)
    assert sum(int(e) - int(s) for _, s, e in merged) <= sum(int(e) - int(s) for _, s, e, _ in reg)
    # samtools depth -a -b merged: 1-based positions, depth 2 everywhere
    stream = "".join(f"chr1\t{p}\t2\n" for _, s, e in merged for p in range(int(s) + 1, int(e) + 1))
    out = subprocess.run([sys.executable, SCRIPT, "sum", "--regions", tmp_path / "reg.bed"],
                         input=stream, capture_output=True, text=True, check=True).stdout
    got = {f[3]: (int(f[2]) - int(f[1]), int(f[4])) for f in (line.split("\t") for line in out.splitlines())}
    assert set(got) == {n for *_, n in reg}
    assert all(total == 2 * length for length, total in got.values())
