"""count_matrix_reference.py + count_matrix_aggregate.py: which chimera
calls become count-matrix rows, and how a model carrying several shapes is
counted."""
import random
import re
import subprocess
import sys

import pandas as pd
from chimera_exon_context import chimera_id
from conftest import SCRIPTS

GENE = "G"
# GENCODE: G (+) exons [1000,1200) [2000,2200) [3000,3200)
GENCODE = [(1000, 1200), (2000, 2200), (3000, 3200)]
ASSEMBLY = {
    "A1": ("+", [(1000, 1200), (2000, 3200)]),               # retained intron
    "A2": ("+", [(1000, 1200), (2000, 2200), (3000, 3600)]),  # 3' extension
    "A3": ("-", [(2100, 2300), (4000, 4300)]),               # antisense, TSS in TE
    "A4": ("+", [(1000, 1200), (2000, 2200), (5000, 5400)]),  # two shapes
    "A5": ("+", [(1000, 1200), (2000, 2200), (3000, 3200)]),  # annotated
    "A6": ("+", [(1000, 1200), (2000, 2200), (6000, 6400)]),  # one sample only
}
TPM = {"A1": (5, 5), "A2": (5, 5), "A3": (5, 5), "A4": (5, 5), "A5": (5, 5), "A6": (5, 0)}
# (te, chimera_type, chimera_status, replaces, assembly ids)
CALLS = [
    ("T1", "te_intron_retained", "novel", "no", "A1"),
    ("T2", "te_terminated", "extended", "no", "A2"),
    ("T3", "te_initiated", "antisense", ".", "A3"),
    ("T4", "te_terminated", "novel", "no", "A4"),
    ("T5", "te_exonized", "novel", "no", "A4"),
    ("T6", "te_exonized", "annotated", "no", "A5"),
    ("T7", "te_terminated", "novel", "no", "A6"),
]
TES = {"T1": 2500, "T2": 3400, "T3": 4100, "T4": 5100, "T5": 2050, "T6": 3050, "T7": 6100}


def gtf_lines(tid, gene, strand, exons, extra=""):
    return "".join(f'chr1\tS\texon\t{s + 1}\t{e}\t.\t{strand}\t.\tgene_id "{gene}"; '
                   f'transcript_id "{tid}";{extra}\n' for s, e in exons)


def build(tmp_path):
    random.seed(1)
    (tmp_path / "g.fa").write_text(
        ">chr1\n" + "".join(random.choice("ACGT") for _ in range(8000)) + "\n")
    (tmp_path / "gencode.gtf").write_text(gtf_lines("ENST1", GENE, "+", GENCODE))
    (tmp_path / "te.gtf").write_text("".join(
        f'chr1\trmsk\texon\t{s + 1}\t{s + 100}\t.\t+\t.\tgene_id "B2"; transcript_id "{t}"; '
        f'family_id "B2"; class_id "SINE";\n' for t, s in TES.items()))
    (tmp_path / "asm.gtf").write_text("".join(
        gtf_lines(t, "M", st, ex) for t, (st, ex) in ASSEMBLY.items()))
    (tmp_path / "tpm.tsv").write_text("transcript_id\tS1\tS2\n" + "".join(
        f"{t}\t{a}\t{b}\n" for t, (a, b) in TPM.items()))
    (tmp_path / "asm_tx.tsv").write_text(
        "transcript_id\tte_id\tmatched_gene_id\tchimera_type\tchimera_status\t"
        "replaces_gene_exons\tchrom\ttranscript_start\ttranscript_end\n"
        + "".join(f"{ids}\t{te}\t{GENE}\t{ct}\t{st}\t{rep}\tchr1\t"
                  f"{ASSEMBLY[ids][1][0][0]}\t{ASSEMBLY[ids][1][-1][1]}\n"
                  for te, ct, st, rep, ids in CALLS))
    with open(tmp_path / "cand.tsv", "w") as fh:
        fh.write("gene_id\tte_id\tchimera_type\tchimera_status\treplaces_gene_exons\t"
                 "cr_max_samples\tsj_max_samples\tassembly_transcript_ids\n")
        for te, ct, st, rep, ids in CALLS:
            fh.write(f"{GENE}\t{te}\t{ct}\t{st}\t{rep}\t0\t0\t{ids}\n")
    ref = tmp_path / "ref"
    subprocess.run(
        [sys.executable, str(SCRIPTS / "count_matrix_reference.py"),
         "--candidates", str(tmp_path / "cand.tsv"), "--gtf", str(tmp_path / "gencode.gtf"),
         "--te-gtf", str(tmp_path / "te.gtf"), "--fasta", str(tmp_path / "g.fa"),
         "--assembly-gtf", str(tmp_path / "asm.gtf"),
         "--assembly-transcripts", str(tmp_path / "asm_tx.tsv"),
         "--assembly-tpm", str(tmp_path / "tpm.tsv"), "--min-samples", "2",
         "--outdir", str(ref)],
        check=True, capture_output=True)
    targets = pd.read_csv(ref / "targets.tsv", sep="\t")
    quants = []
    for s in ("S1", "S2"):
        q = tmp_path / f"{s}.sf"
        pd.DataFrame({"Name": targets.target_id.unique(), "NumReads": 10.0}).to_csv(
            q, sep="\t", index=False)
        quants.append(str(q))
    subprocess.run(
        [sys.executable, str(SCRIPTS / "count_matrix_aggregate.py"),
         "--targets", str(ref / "targets.tsv"), "--quant", *quants, "--samples", "S1", "S2",
         "--models", str(ref / "chimera_models.tsv"), "--candidates", str(tmp_path / "cand.tsv"),
         "--out", str(tmp_path / "m.tsv"), "--features", str(tmp_path / "f.tsv")],
        check=True, capture_output=True)
    m = pd.read_csv(tmp_path / "m.tsv", sep="\t", index_col=0)
    f = pd.read_csv(tmp_path / "f.tsv", sep="\t", dtype=str).set_index("feature")
    return m, f


def feat(te, ct, st, rep):
    return "CHIM:" + chimera_id(GENE, te, ct, st, rep)


def test_which_calls_become_rows(tmp_path):
    m, f = build(tmp_path)
    chim = set(f.index[f.kind == "chimera"])
    want = {feat(te, ct, st, rep) for te, ct, st, rep, _ in CALLS[:5]}
    # assembly-only novel calls expressed in 2 samples, extended, and
    # te_initiated antisense are rows; annotated and 1-sample calls are not
    assert chim == want


def test_a_model_with_two_shapes_counts_for_each(tmp_path):
    m, f = build(tmp_path)
    a, b = feat("T4", "te_terminated", "novel", "no"), feat("T5", "te_exonized", "novel", "no")
    assert m.loc[a, "S1"] == m.loc[b, "S1"] == 10
    assert f.loc[a, "n_shared_targets"] == f.loc[b, "n_shared_targets"] == "1"
    assert f.loc[feat("T1", "te_intron_retained", "novel", "no"), "n_shared_targets"] == "0"
    # one model, two shapes: one chimera cluster; an unlinked row has its own
    t1 = feat("T1", "te_intron_retained", "novel", "no")
    assert f.loc[a, "chimera_cluster"] == f.loc[b, "chimera_cluster"] != f.loc[t1, "chimera_cluster"]
    assert f.loc[t1, "chimera_cluster"].startswith("CC")


def test_antisense_overlap_frac(tmp_path):
    _, f = build(tmp_path)
    # A3: 500 exonic bp, 100 of them on G's exon [2000,2200)
    assert f.loc[feat("T3", "te_initiated", "antisense", "."), "antisense_overlap_frac"] == "0.2"
    assert f.loc[feat("T2", "te_terminated", "extended", "no"), "antisense_overlap_frac"] == "."


def test_novel_bp_and_fraction(tmp_path):
    _, f = build(tmp_path)
    # A2: exons 200 + 200 + 600 bp; [3200,3600) is off G's exons
    t2 = f.loc[feat("T2", "te_terminated", "extended", "no")]
    assert (t2.novel_bp, t2.novel_fraction) == ("400", "0.4")
    # A1: [2000,3200) keeps the intron [2200,3000): 800 of 1400 bp
    t1 = f.loc[feat("T1", "te_intron_retained", "novel", "no")]
    assert (t1.novel_bp, t1.novel_fraction) == ("800", "0.571")
    assert list(f.columns[:3]) == ["kind", "novel_bp", "novel_fraction"]


def bam_with(tmp_path, reads):
    """reads: (name, start, cigar, is_reverse, is_read2). A sorted, indexed
    BAM on chr1."""
    import pysam
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 10000}]}
    path = str(tmp_path / "r.bam")
    with pysam.AlignmentFile(path, "wb", header=hdr) as out:
        for name, start, cigar, rev, r2 in sorted(reads, key=lambda r: r[1]):
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.reference_id, a.reference_start = name, 0, start
            a.cigarstring = cigar
            a.query_sequence = "A" * sum(int(n) for n, op in re.findall(r"(\d+)([MIS=X])", cigar))
            # r2 None: single-end; True / False: mate 2 / mate 1 of a pair
            a.flag = (16 if rev else 0) | ({True: 1 | 128, False: 1 | 64}.get(r2, 0))
            a.mapping_quality = 255
            out.write(a)
    pysam.index(path)
    return path


def test_novel_reads_counts_only_the_new_part(tmp_path):
    (tmp_path / "parts.tsv").write_text(
        "model_id\tchrom\tstrand\tsegments\tjunctions\n"
        "M1\tchr1\t+\t3200-3600\t.\n"          # extension
        "M2\tchr1\t+\t.\t1200-3000\n")         # a new splice only
    (tmp_path / "targets.tsv").write_text(
        "target_id\tfeature\tkind\nENST1\tG\tgene\nM1\tCHIM:a\tchimera\n"
        "M2\tCHIM:b\tchimera\nM2\tCHIM:c\tchimera\n")
    bam = bam_with(tmp_path, [
        ("on_ext", 3300, "50M", False, None),       # on the extension, + strand
        ("on_ext_minus", 3300, "50M", True, None),  # on the extension, - strand
        ("annotated", 2100, "50M", False, None),    # on the gene's exon: not counted
        ("spans_end", 3180, "50M", False, None),    # 20 bp annotated + 30 new: counted
        ("new_splice", 1170, "30M1800N20M", False, None),
        ("known_splice", 1170, "30M800N20M", False, None),
    ])
    def run(lib):
        out = tmp_path / f"{lib}.tsv"
        subprocess.run([sys.executable, str(SCRIPTS / "count_matrix_novel_reads.py"),
                        "--bam", bam, "--parts", str(tmp_path / "parts.tsv"),
                        "--targets", str(tmp_path / "targets.tsv"), "--library", lib,
                        "--out", str(out)], check=True)
        return pd.read_csv(out, sep="\t", index_col=0).fragments.to_dict()
    assert run("no") == {"CHIM:a": 3, "CHIM:b": 1, "CHIM:c": 1}
    # forward-stranded: the minus-strand read is the other strand's
    assert run("forward") == {"CHIM:a": 2, "CHIM:b": 1, "CHIM:c": 1}
    assert run("reverse") == {"CHIM:a": 1, "CHIM:b": 0, "CHIM:c": 0}


def test_new_junction_keys_and_replaced_exons(tmp_path):
    build(tmp_path)
    ref = tmp_path / "ref"
    # the reference BED files (0-based starts): the gene, its exons, the TEs
    (tmp_path / "genes.bed").write_text(f"chr1\t1000\t3200\t{GENE}\t.\t+\n")
    (tmp_path / "exons.bed").write_text("".join(f"chr1\t{s}\t{e}\t{GENE}\t.\t+\n" for s, e in GENCODE))
    (tmp_path / "te.bed").write_text("".join(
        f"chr1\t{s}\t{s + 100}\t{t}\t.\t+\tB2\tSINE\tB2\n" for t, s in TES.items()))
    subprocess.run(
        [sys.executable, str(SCRIPTS / "count_matrix_aggregate.py"),
         "--targets", str(ref / "targets.tsv"),
         "--quant", str(tmp_path / "S1.sf"), str(tmp_path / "S2.sf"), "--samples", "S1", "S2",
         "--models", str(ref / "chimera_models.tsv"), "--candidates", str(tmp_path / "cand.tsv"),
         "--parts", str(ref / "novel_parts.tsv"), "--model-gtf", str(ref / "chimera_models.gtf"),
         "--exons", str(tmp_path / "exons.bed"), "--genes-bed", str(tmp_path / "genes.bed"),
         "--te-bed", str(tmp_path / "te.bed"),
         "--out", str(tmp_path / "m2.tsv"), "--features", str(tmp_path / "f2.tsv")],
        check=True, capture_output=True)
    f = pd.read_csv(tmp_path / "f2.tsv", sep="\t", dtype=str).set_index("feature")
    chim = f[f.kind == "chimera"]
    # A4 splices exon 2 (ends 2200) into the TE exon (starts 5001): the intron
    # 2201-5000, 1-based, as SJ.out.tab writes it
    assert chim.loc[feat("T4", "te_terminated", "novel", "no"), "new_junctions"] == "chr1:2201-5000:+"
    for k in chim.new_junctions:
        assert k == "." or all(re.fullmatch(r"chr1:\d+-\d+:[+-]", x) for x in k.split(","))
    for v, call in zip(chim.replaced_exons, chim.replaces_gene_exons):
        # a list only for "yes", "none" only for "no"; "." when the models do
        # not reproduce the call (A4's exon 3000-3200 lies past the donor:
        # the rule says yes, the fixture's call says no)
        assert v == "." or (call == "no" and v == "none") or (
            call == "yes" and all(re.fullmatch(r"chr1:\d+-\d+", x) for x in v.split(",")))
    assert chim.loc[feat("T4", "te_terminated", "novel", "no"), "replaced_exons"] == "."
