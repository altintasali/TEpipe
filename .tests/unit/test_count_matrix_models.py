"""count_matrix_reference.py + count_matrix_aggregate.py: which chimera
calls become count-matrix rows, and how a model carrying several shapes is
counted."""
import csv
import random
import subprocess
import sys

import pandas as pd

from conftest import SCRIPTS
from chimera_exon_context import chimera_id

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
        "transcript_id\tte_id\tmatched_gene_id\tchimera_type\tchimera_status\n"
        + "".join(f"{ids}\t{te}\t{GENE}\t{ct}\t{st}\n" for te, ct, st, _, ids in CALLS))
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


def test_antisense_overlap_frac(tmp_path):
    _, f = build(tmp_path)
    # A3: 500 exonic bp, 100 of them on G's exon [2000,2200)
    assert f.loc[feat("T3", "te_initiated", "antisense", "."), "antisense_overlap_frac"] == "0.2"
    assert f.loc[feat("T2", "te_terminated", "extended", "no"), "antisense_overlap_frac"] == "."
