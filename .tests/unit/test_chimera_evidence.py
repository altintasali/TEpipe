"""The merged gene-TE evidence table.

Its contract is the pipeline's central claim about chimeras: it reports
evidence and scores nothing. Read depth is the one signal deliberately
excluded from ever producing a flag, because it was measured to be
misleading (depth is artifact-inflated). TE-locus expression (telocal_active)
IS counted as a flag despite a mixed real-cohort measurement -- see
chimera_evidence.py's module docstring for the full reasoning.

The flag logic lives inside main(), so this drives the CLI the way the rule
does and reads the table back.
"""
import gzip
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "workflow" / "scripts" / "chimera_evidence.py"

JUNCTION_HEADER = ("event_id\tgene_id\tte_id\tte_subfamily\tte_family\tte_class\t"
                   "canonical\tchimera_type\ttelocal_active\tn_samples\ttotal_reads\t"
                   "chimera_status\treplaces_gene_exons\n")
ASSEMBLY_HEADER = ("transcript_id\tte_id\tte_subfamily\tte_family\tte_class\t"
                   "matched_gene_id\tstrand_match\tchimera_type\t"
                   "chimera_status\treplaces_gene_exons\n")


def gz(path, text):
    with gzip.open(path, "wt") as fh:
        fh.write(text)
    return path


def novel(rows):
    """Every fixture row is a novel call that keeps the gene's exons."""
    return "".join(line + "\tnovel\tno\n" for line in rows.splitlines() if line)


def run_evidence(tmp_path, junction_rows, assembly_rows=None):
    j = gz(tmp_path / "j.tsv.gz", JUNCTION_HEADER + novel(junction_rows))
    out = tmp_path / "out.tsv.gz"
    cmd = [sys.executable, str(SCRIPT), "--junction", str(j), "--out", str(out)]
    if assembly_rows is not None:
        a = gz(tmp_path / "a.tsv.gz", ASSEMBLY_HEADER + novel(assembly_rows))
        cmd += ["--assembly", str(a)]
    subprocess.run(cmd, check=True, capture_output=True)
    with gzip.open(out, "rt") as fh:
        lines = [line.rstrip("\n").split("\t") for line in fh]
    header, rows = lines[0], lines[1:]
    return header, [dict(zip(header, r)) for r in rows]


def test_no_scoring_column_exists(tmp_path):
    """The confidence tier was removed; it must not come back. evidence/
    n_evidence were themselves replaced by the screen_evidence/corroboration
    split (see chimera_evidence.py's module docstring) -- they must not come
    back either, since a single combined count mixed screen-bound flags
    (bounded by n_screens) with cross-cutting ones (not bounded by it)."""
    header, _ = run_evidence(tmp_path, "j1\tG\tT\tsf\tfam\tLINE\tyes\tte_initiated\tno\t2\t10\n")
    assert "confidence_tier" not in header
    assert "evidence" not in header and "n_evidence" not in header
    assert "screen_evidence" in header and "n_screen_evidence" in header
    assert "corroboration" in header and "n_corroboration" in header


def test_read_depth_earns_no_flag(tmp_path):
    """999 reads on a single sample with no motif is exactly the artifact shape."""
    _, rows = run_evidence(tmp_path, "j1\tG\tT\tsf\tfam\tLINE\tno\tte_initiated\tno\t1\t999\n")
    assert rows[0]["screen_evidence"] == "."
    assert rows[0]["n_screen_evidence"] == "0"
    assert rows[0]["corroboration"] == "."
    assert rows[0]["n_corroboration"] == "0"
    assert rows[0]["cr_reads"] == "999"  # still reported


def test_te_expression_earns_a_corroboration_flag(tmp_path):
    """telocal_active is an unresolved-but-counted signal -- see
    chimera_evidence.py's module docstring for why it stays a flag despite
    the mixed real-cohort measurement. It is corroboration, not screen
    evidence: TElocal is a fourth data source, not one of the three
    detection screens."""
    _, rows = run_evidence(tmp_path, "j1\tG\tT\tsf\tfam\tLINE\tno\tte_initiated\tyes\t1\t5\n")
    assert rows[0]["telocal_active"] == "yes"
    assert rows[0]["screen_evidence"] == "."
    assert rows[0]["corroboration"] == "telocal_expressed"
    assert rows[0]["n_corroboration"] == "1"


def test_canonical_and_replicates_split_across_the_two_counts(tmp_path):
    """cr_canonical is screen-bound (needs the cr screen to have found the
    pair); multi_sample is cross-cutting (fires from one screen alone) --
    they must land in different columns, not one combined count."""
    _, rows = run_evidence(tmp_path, "j1\tG\tT\tsf\tfam\tLINE\tyes\tte_initiated\tno\t3\t5\n")
    assert rows[0]["screen_evidence"] == "cr_canonical"
    assert rows[0]["n_screen_evidence"] == "1"
    assert rows[0]["corroboration"] == "multi_sample"
    assert rows[0]["n_corroboration"] == "1"


def test_n_screens_and_event_aggregation(tmp_path):
    """n_screens replaces the old both_screens/all_three_screens flags: it is
    a plain count derived from found_by, not summed into either evidence
    count below (see chimera_evidence.py's module docstring)."""
    _, rows = run_evidence(
        tmp_path,
        "j1\tG\tT\tsf\tfam\tLINE\tyes\tte_terminated\tno\t2\t50\n"
        "j2\tG\tT\tsf\tfam\tLINE\tno\tte_terminated\tno\t1\t10\n",
        "MSTRG.1\tT\tsf\tfam\tLINE\tG\tyes\tte_terminated\n",
    )
    assert len(rows) == 1, "events of one chimera shape must collapse to one row"
    row = rows[0]
    assert row["found_by"] == "cr+assembly"
    assert row["n_screens"] == "2", "reads + assembly found this pair"
    assert row["cr_events"] == "2"
    assert row["cr_reads"] == "60", "reads sum across events"
    assert row["cr_canonical"] == "yes", "canonical on any event flags the pair"
    assert set(row["screen_evidence"].split(",")) == {"cr_canonical", "assembly_strand_match"}
    assert row["n_screen_evidence"] == "2", "bounded by n_screens: both screens found it"
    assert "both_screens" not in row["screen_evidence"], "removed: duplicated n_screens/found_by"
    assert "all_three_screens" not in row["screen_evidence"]


def test_each_chimera_shape_is_its_own_row(tmp_path):
    """Two shapes of one gene-TE pair are different transcripts: separate
    rows, each with its own events and reads."""
    j = gz(tmp_path / "j.tsv.gz", JUNCTION_HEADER
           + "j1\tG\tT\tsf\tfam\tLINE\tyes\tte_initiated\tno\t2\t50\tnovel\tno\n"
           + "j2\tG\tT\tsf\tfam\tLINE\tyes\tte_initiated\tno\t1\t10\tnovel\tyes\n"
           + "j3\tG\tT\tsf\tfam\tLINE\tyes\tte_initiated\tno\t1\t7\tannotated\tno\n")
    out = tmp_path / "out.tsv.gz"
    subprocess.run([sys.executable, str(SCRIPT), "--junction", str(j), "--out", str(out)],
                   check=True, capture_output=True)
    with gzip.open(out, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        rows = [dict(zip(h, line.rstrip("\n").split("\t"))) for line in fh]
    shapes = {(r["chimera_type"], r["chimera_status"], r["replaces_gene_exons"]): r["cr_reads"]
              for r in rows}
    assert shapes == {("te_initiated", "novel", "no"): "50",
                      ("te_initiated", "novel", "yes"): "10",
                      ("te_initiated", "annotated", "no"): "7"}


def test_screens_typing_one_pair_differently_still_corroborate(tmp_path):
    """found_by / n_screens count the screens that called the PAIR in any
    shape; shape_found_by only those that agree on the row's shape. The
    assembly bonus in evidence_score follows the pair."""
    _, rows = run_evidence(
        tmp_path,
        "j1\tG\tT\tsf\tfam\tLINE\tyes\tte_terminated\tno\t1\t3\n",
        "MSTRG.1\tT\tsf\tfam\tLINE\tG\tyes\tte_exonized\n",
    )
    by = {r["chimera_type"]: r for r in rows}
    assert set(by) == {"te_terminated", "te_exonized"}
    for r in rows:
        assert r["found_by"] == "cr+assembly"
        assert r["n_screens"] == "2"
    assert by["te_terminated"]["shape_found_by"] == "cr"
    assert by["te_exonized"]["shape_found_by"] == "assembly"
    assert by["te_terminated"]["shape_n_screens"] == "1"
    assert by["te_terminated"]["evidence_score"] == "4.5", "log2(4) + 1/2 + 2"


def test_without_assembly_every_pair_is_junction_only(tmp_path):
    _, rows = run_evidence(tmp_path, "j1\tG\tT\tsf\tfam\tLINE\tyes\tte_initiated\tno\t1\t5\n")
    assert rows[0]["found_by"] == "cr"
    assert rows[0]["n_screens"] == "1"
    assert "both_screens" not in rows[0]["screen_evidence"]


def test_sort_is_by_evidence_score_then_alphabetical(tmp_path):
    """evidence_score desc, then gene, then te: depth and samples raise a
    pair; equal scores break alphabetically so the file is reproducible."""
    _, rows = run_evidence(
        tmp_path,
        "j1\tZed\tT1\tsf\tfam\tLINE\tyes\tte_initiated\tno\t3\t5\n"
        "j2\tAlpha\tT2\tsf\tfam\tLINE\tyes\tte_initiated\tno\t1\t5\n"
        "j3\tBeta\tT3\tsf\tfam\tLINE\tyes\tte_initiated\tno\t1\t900\n"
        "j4\tAaron\tT4\tsf\tfam\tLINE\tyes\tte_initiated\tno\t1\t5\n"
    )
    assert [r["gene_id"] for r in rows] == ["Beta", "Zed", "Aaron", "Alpha"]


def test_pairs_with_no_gene_or_te_are_dropped(tmp_path):
    _, rows = run_evidence(
        tmp_path,
        "j1\t.\tT\tsf\tfam\tLINE\tyes\tte_initiated\tno\t1\t5\n"
        "j2\tG\t.\tsf\tfam\tLINE\tyes\tte_initiated\tno\t1\t5\n"
        "j3\tG\tT\tsf\tfam\tLINE\tyes\tte_initiated\tno\t1\t5\n"
    )
    assert len(rows) == 1


def test_evidence_score(tmp_path):
    """evidence_score = log2(reads + 1) + log2(samples + 1) / 2 + 2 with an
    assembled transcript, and no tier drawn on it."""
    junction = ("j1\tG1\tT1\tsf\tfam\tLINE\tyes\tte_initiated\tno\t1\t1\n"
                "j2\tG2\tT2\tsf\tfam\tLINE\tyes\tte_initiated\tno\t2\t7\n"
                "j3\tG3\tT3\tsf\tfam\tLINE\tyes\tte_initiated\tno\t1\t3\n")
    assembly = "tx1\tT4\tsf\tfam\tLINE\tG4\tyes\tte_exonized\n"
    header, rows = run_evidence(tmp_path, junction, assembly)
    assert "confidence" not in header
    by = {r["gene_id"]: r["evidence_score"] for r in rows}
    assert by == {"G1": "1.5", "G2": "3.79", "G3": "2.5", "G4": "2.0"}
    assert [r["gene_id"] for r in rows] == ["G2", "G3", "G4", "G1"]


def test_coverage_term():
    """log2(assembly_te_cov_vs_intron) clipped to [-3, 5], 0 without a ratio;
    evidence_score adds half of it for pairs the assembly found."""
    sys.path.insert(0, str(SCRIPT.parent))
    from chimera_evidence import cov_term
    assert cov_term(".") == 0.0 and cov_term(None) == 0.0
    assert cov_term("4") == 2.0
    assert cov_term("1") == 0.0
    assert cov_term("0") == -3.0, "below 0.1 counts as 0.1, then clipped"
    assert cov_term("1000") == 5.0


def test_assembly_only_pair_with_a_nearer_gene_is_left_out(tmp_path):
    """One TE copy assembled with three genes: the nearest keeps its pair, a
    farther assembly-only pair is left out, a farther pair a junction screen
    also found stays."""
    genes = tmp_path / "genes.bed"
    genes.write_text("chr1\t1000\t2000\tNEAR\t.\t+\nchr1\t100000\t110000\tFAR\t.\t+\n"
                     "chr1\t200000\t210000\tFAR_CR\t.\t+\n")
    exons = tmp_path / "exons.bed"
    exons.write_text("chr1\t1000\t1200\tNEAR\t.\t+\nchr1\t100000\t100200\tFAR\t.\t+\n"
                     "chr1\t200000\t200200\tFAR_CR\t.\t+\n")
    te = tmp_path / "te.bed"
    te.write_text("chr1\t3000\t3300\tT\t.\t+\tfam\tLINE\tsf\n")
    j = gz(tmp_path / "j.tsv.gz", JUNCTION_HEADER + novel("j1\tFAR_CR\tT\tsf\tfam\tLINE\tyes\tte_terminated\tno\t1\t4\n"))
    a = gz(tmp_path / "a.tsv.gz", ASSEMBLY_HEADER + novel("tx1\tT\tsf\tfam\tLINE\tNEAR\tyes\tte_terminated\n"
           "tx2\tT\tsf\tfam\tLINE\tFAR\tyes\tte_terminated\ntx3\tT\tsf\tfam\tLINE\tFAR_CR\tyes\tte_terminated\n"))
    out = tmp_path / "out.tsv.gz"
    subprocess.run([sys.executable, str(SCRIPT), "--junction", str(j), "--assembly", str(a),
                    "--genes", str(genes), "--exons", str(exons), "--te", str(te), "--out", str(out)],
                   check=True, capture_output=True)
    with gzip.open(out, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        genes_kept = {dict(zip(h, line.rstrip("\n").split("\t")))["gene_id"] for line in fh}
    assert genes_kept == {"NEAR", "FAR_CR"}


def test_te_bidirectional(tmp_path):
    """A TE copy starting transcripts on both strands -- sense te_initiated
    for one gene, an antisense te_initiated call (the transcript runs
    opposite its gene) for another -- is a bidirectional promoter."""
    genes = tmp_path / "genes.bed"
    genes.write_text("chr1\t5000\t6000\tFWD\t.\t+\nchr1\t8000\t9000\tFWD2\t.\t+\n"
                     "chr1\t20000\t21000\tONE\t.\t+\n")
    exons = tmp_path / "exons.bed"
    exons.write_text("chr1\t5000\t5200\tFWD\t.\t+\nchr1\t8000\t8200\tFWD2\t.\t+\n"
                     "chr1\t20000\t20200\tONE\t.\t+\n")
    te = tmp_path / "te.bed"
    te.write_text("chr1\t3000\t3300\tBI\t.\t+\tfam\tLTR\tsf\n"
                  "chr1\t18000\t18300\tUNI\t.\t+\tfam\tLTR\tsf\n")
    j = gz(tmp_path / "j.tsv.gz", JUNCTION_HEADER
           + "j1\tFWD\tBI\tsf\tfam\tLTR\tyes\tte_initiated\tno\t2\t5\tnovel\tno\n"
           + "j2\tFWD2\tBI\tsf\tfam\tLTR\tyes\tte_initiated\tno\t2\t5\tantisense\t.\n"
           + "j3\tFWD2\tBI\tsf\tfam\tLTR\tyes\tte_terminated\tno\t2\t5\tnovel\tno\n"
           + "j4\tONE\tUNI\tsf\tfam\tLTR\tyes\tte_initiated\tno\t2\t5\tnovel\tno\n")
    out = tmp_path / "out.tsv.gz"
    subprocess.run([sys.executable, str(SCRIPT), "--junction", str(j),
                    "--genes", str(genes), "--exons", str(exons), "--te", str(te), "--out", str(out)],
                   check=True, capture_output=True)
    with gzip.open(out, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        rows = [dict(zip(h, line.rstrip("\n").split("\t"))) for line in fh]
    got = {(r["gene_id"], r["te_id"], r["chimera_type"], r["chimera_status"]): r["te_bidirectional"]
           for r in rows}
    assert got == {
        ("FWD", "BI", "te_initiated", "novel"): "yes",
        ("FWD2", "BI", "te_initiated", "antisense"): "yes",
        ("FWD2", "BI", "te_terminated", "novel"): ".",
        ("ONE", "UNI", "te_initiated", "novel"): "no",
    }
