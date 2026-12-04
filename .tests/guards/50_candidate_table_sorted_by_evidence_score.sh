#!/usr/bin/env bash
# Guard 50: candidate table opens sorted by evidence score and stays sortable
#
# Run on its own:   .tests/guards/50_candidate_table_sorted_by_evidence_score.sh
# Run all guards:   .tests/guards/run.sh
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
guard_init

# --- The report needs an entry point users can act on. What this pins: the
# table exists and is usable, its columns are grouped by screen (CR / SJ /
# Assembly / Support) instead of interleaved, it opens sorted by Score
# (candidates.tsv.gz's evidence_score) and shows the pairs with the highest
# Score, and it says the order is a ranking of evidence, not a verdict.
fixture_evidence
mkdir -p "$T/tbl/qc"
gzip -dc "$T/ev/out.tsv.gz" | gzip -c > "$T/tbl/evidence.tsv.gz"
{ printf 'gene_id\tgene_name\n'; printf 'Gapdh\tGAPDH\n'; } | gzip -c > "$T/tbl/sym.tsv.gz"

if ! python3 workflow/scripts/chimera_candidates_table_mqc.py \
      --evidence "$T/tbl/evidence.tsv.gz" --gene-names "$T/tbl/sym.tsv.gz" \
      --out "$T/tbl/qc/chimera_candidates_table_mqc.json" \
      > "$T/tbl/log" 2>&1; then
  echo "ERROR: chimera_candidates_table_mqc.py failed"; cat "$T/tbl/log"; FAIL=1
else
  python3 - "$T/tbl/qc/chimera_candidates_table_mqc.json" <<'PY' || FAIL=1
import json, sys
d = json.load(open(sys.argv[1]))
ok = True
def check(c, m):
    global ok
    if not c:
        print("ERROR:", m); ok = False

check(d.get("parent_id") == "chimera",
      f"parent_id must be chimera, got {d.get('parent_id')!r}")
# MultiQC's native table, NOT raw html: only the native table gives the
# reader the sort/filter toolbox, which is the entire premise here.
check(d.get("plot_type") == "table",
      f"must be a MultiQC table so the reader can sort; got {d.get('plot_type')!r}")

# every signal is its own column, grouped Pair / Overview / CR / SJ /
# Assembly / Support, so any of them can be sorted on -- Gene and TE
# insertion included (hidden, but present), so a reader can find a
# specific gene.
headers = d.get("headers", {})
for col in ("Gene", "TE insertion", "TE subfamily", "TE class",
            "TE position", "TE orientation", "Distance", "Score", "Screens",
            "Found by", "Type", "Status", "Replaces exons", "Splice site", "CR motif", "CR max anchor", "CR samples", "CR reads", "SJ motif",
            "SJ unique fraction", "SJ max overhang",
            "SJ samples", "SJ reads", "Assembly strand",
            "Assembly transcripts", "Replicated", "TElocal reads"):
    check(col in headers, f"column {col!r} missing -- the reader cannot sort on it")

# ANTI-REGRESSION: the two counts this table used to show (each nearly a
# duplicate of information now visible as its own column) must not come
# back as table headers -- they still exist in candidates.tsv.gz and the
# explorer (hidden there), just not rendered here a second time.
for gone in ("Screen evidence count", "Corroboration count"):
    check(gone not in headers, f"removed count column leaked back in: {gone!r}")

# Gene / TE insertion are real columns (sortable/filterable) but hidden from
# the initial view -- both already appear in the row key.
check(headers.get("Gene", {}).get("hidden") is True,
      "Gene column must be hidden by default")
check(headers.get("TE insertion", {}).get("hidden") is True,
      "TE insertion column must be hidden by default")

# the table opens on Score -- sort_rows does not stick by itself
check(d["pconfig"].get("defaultsort") == [{"column": "Score", "direction": "desc"}],
      f"defaultsort must be Score desc only; got {d['pconfig'].get('defaultsort')}")

# All 5 fixture pairs are shown, highest Score first, ties by gene then TE.
rows = list(d["data"])
# " | ", never " / ": MultiQC cleans table row names like filenames and splits
# on "/", so a "GENE / te_id" key rendered as just the TE id and the gene
# vanished from the report entirely.
check(all("/" not in r for r in rows),
      f"row keys must not contain '/' -- MultiQC strips everything before it; got {rows[:2]}")
check(any(r.startswith("GAPDH |") for r in rows),
      f"gene symbols must be resolved; got {rows}")
check(len(rows) == 5, f"all 5 pairs must be shown; got {rows}")
scores = [d["data"][r]["Score"] for r in rows]
check(scores == sorted(scores, reverse=True),
      f"rows must be in Score order, highest first; got {list(zip(rows, scores))}")

# Replicated agrees with the multi_sample flag chimera_evidence.py itself
# computed, for every row -- both Gapdh and Actb have a junction with
# n_samples > 1 and must read "yes"; Myc/Tp53/Sox2 must read "no".
want_replicated = {
    "GAPDH | L1PA2_dup1 | terminated": "yes", "Actb | AluY_dup9 | initiated": "yes",
    "Myc | L1MdA_dup4 | initiated": "no", "Sox2 | SVA_dup3 | exonized": "no", "Tp53 | MIR_dup2 | initiated": "no",
}
for r, want in want_replicated.items():
    got = d["data"][r].get("Replicated")
    check(got == want, f"Replicated wrong for {r!r}: got {got!r}, want {want!r}")

# TElocal blank-vs-0 survives: Sox2 (assembly-only, telocal never touched
# it) must have NO "TElocal reads" key at all (blank cell), while at least
# one other row (telocal_active resolved to yes/no) has an explicit 0.
check("TElocal reads" not in d["data"]["Sox2 | SVA_dup3 | exonized"],
      "TElocal reads must be blank (unset), not 0, when TElocal never ran for a pair")
check(any("TElocal reads" in v and v["TElocal reads"] == 0 for k, v in d["data"].items() if k != "Sox2 | SVA_dup3 | exonized"),
      "expected at least one row with TElocal reads == 0 (measured, found nothing)")

# The section must say the order ranks evidence and is not a verdict, and
# must not claim the top rows are correct.
desc = d.get("description", "")
check("not a verdict" in desc, "the section must say Score is not a verdict")
check("sort" in desc.lower(), "the section must tell the reader they can re-sort")
check("validate candidates manually" in desc,
      "the section must say validation is the reader's job")
# Candidates renders FIRST in the chimera group (report_section_order), so the
# guide it points at is below it. "... evidence above" sent readers the wrong
# way on a real report.
check("weigh this evidence</strong> below" in desc,
      "Candidates must point DOWN to 'How to weigh this evidence' -- it renders first")
check(all("guide above" not in h.get("description", "")
          for h in d.get("headers", {}).values()),
      "no column tooltip may say 'the guide above' -- the guide is below the table")
for banned in ("ranked by", "confidence tier", "highest confidence"):
    check(banned not in desc.lower(),
          f"section must not present itself as a ranking ({banned!r})")
check("all <strong>5</strong>" in desc, f"all 5 pairs shown must be stated: {desc!r}")
sys.exit(0 if ok else 1)
PY
fi

# --- ...and it must render, with the table toolbox present.
if ! multiqc --force --no-ansi -c workflow/default-config/multiqc_config.yaml \
      -o "$T/tbl/out" -n r "$T/tbl/qc" > "$T/tbl/render.log" 2>&1; then
  echo "ERROR: multiqc failed on the candidates table"
  tail -30 "$T/tbl/render.log"; FAIL=1
elif ! grep -q "PlotType.TABLE" "$T/tbl/render.log"; then
  echo "ERROR: rendered as something other than a MultiQC table"; FAIL=1
elif ! grep -q "Plot Table Data" "$T/tbl/out/r.html"; then
  echo "ERROR: the table toolbox (sort/filter) is absent from the report"; FAIL=1
elif ! python3 - "$T/tbl/out/r_data/multiqc_chimera_candidates_table_plot.txt" <<'PY2'
import sys
# The bug this catches: MultiQC cleans table row names like filenames. A key
# of "GENE / te_id" was split on "/" and only the basename kept, so every gene
# silently disappeared from the rendered report while the emitted JSON looked
# correct. Only a real render shows it -- assert on MultiQC's OUTPUT.
rows = [l.split("\t") for l in open(sys.argv[1]).read().splitlines()]
head, body = rows[0], rows[1:]
ok = True
if "Gene" not in head:
    print("ERROR: rendered table has no Gene column"); ok = False
gi = head.index("Gene") if "Gene" in head else None
names = [r[0] for r in body]
if not any("GAPDH" in n for n in names):
    print(f"ERROR: gene lost from rendered row names: {names}"); ok = False
if gi is not None and not any(r[gi] == "GAPDH" for r in body):
    print("ERROR: gene lost from the rendered Gene column"); ok = False
if "Screen evidence count" in head or "Corroboration count" in head:
    print(f"ERROR: removed count column rendered in output: {head}"); ok = False
sys.exit(0 if ok else 1)
PY2
then
  echo "ERROR: gene names did not survive MultiQC rendering"; FAIL=1
fi

# --- Row selection: the --max-rows pairs with the highest Score. A table
# written before evidence_score existed gets it computed from the columns.
mkdir -p "$T/sel"

python3 - "$T/sel" <<'PY' || FAIL=1
import gzip, sys
T = sys.argv[1]
cols = ["gene_id","te_id","chimera_type","chimera_status","replaces_gene_exons",
        "te_subfamily","te_family","te_class","found_by","n_screens",
        "screen_evidence","n_screen_evidence","corroboration","n_corroboration",
        "cr_events","cr_reads","cr_max_samples","cr_canonical",
        "telocal_active","telocal_count","telocal_locus","assembly_transcripts",
        "assembly_strand_match","assembly_transcript_ids",
        "sj_events","sj_reads","sj_max_samples","sj_canonical"]
with gzip.open(f"{T}/A.tsv.gz", "wt") as fh:
    fh.write("\t".join(cols) + "\n")
    for i in range(30):
        d = dict.fromkeys(cols, ".")
        d.update(gene_id=f"G{i:03d}", te_id="T1", chimera_type="te_initiated",
                 chimera_status="novel", replaces_gene_exons="no", n_screens="1", found_by="sj", cr_reads="0",
                 cr_max_samples="0", sj_reads=str(i), sj_max_samples="1", sj_events="1")
        fh.write("\t".join(d[c] for c in cols) + "\n")
PY

if ! python3 workflow/scripts/chimera_candidates_table_mqc.py \
      --evidence "$T/sel/A.tsv.gz" --max-rows 10 \
      --out "$T/sel/A.json" > "$T/sel/A.log" 2>&1; then
  echo "ERROR: row-selection run failed"; cat "$T/sel/A.log"; FAIL=1
fi

python3 - "$T/sel" <<'PY' || FAIL=1
import json, sys
a = json.load(open(f"{sys.argv[1]}/A.json"))
ok = True
want = [f"G{i:03d} | T1 | initiated" for i in range(29, 19, -1)]
if list(a["data"]) != want:
    print(f"ERROR: expected the 10 highest-Score pairs {want}, got {list(a['data'])}"); ok = False
if "the <strong>10</strong> with the highest Score" not in a.get("description", ""):
    print(f"ERROR: description must say the 10 highest-Score pairs are shown: {a.get('description')!r}"); ok = False
sys.exit(0 if ok else 1)
PY

exit $FAIL
