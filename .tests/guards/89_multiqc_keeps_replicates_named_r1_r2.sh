#!/usr/bin/env bash
# Guard 89: MultiQC keeps samples whose names contain _R1 / _R2
#
# Run on its own:   .tests/guards/89_multiqc_keeps_replicates_named_r1_r2.sh
# Run all guards:   .tests/guards/run.sh
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
guard_init

# --- multiqc_config.yaml used to list bare "_R1"/"_R2" in
# extra_fn_clean_exts to merge per-read FastQC/TrimGalore! reports into their
# sample. MultiQC cuts a name at the FIRST match anywhere, so samples X_R1 and
# X_R2 both became X (one overwrote the other in every section, including the
# pipeline's own custom content) while X_R3 survived: a real report showed 4
# of 6 samples. Per-read names are now mapped exactly to their sample through
# --replace-names (multiqc_sample_names.py). Fixture: three single-end samples
# named X_R1, X_R2, X_R3, staged and trimmed the way the pipeline does it,
# plus their raw FastQC and flagstat reports.
if grep -qE '^\s*-\s*"_R[12]"\s*$' workflow/default-config/multiqc_config.yaml; then
  echo "ERROR: bare _R1/_R2 back in extra_fn_clean_exts"; FAIL=1
fi
mkdir -p "$T/mq/in" "$T/mq/trimming"
for s in X_R1 X_R2 X_R3; do
  ( set -eu; cd "$T/mq"
    ln -s "$GUARD_REPO_ROOT/.tests/reads/treatment_rep3_R1.fastq.gz" "${s}_R1.fastq.gz"
    trim_galore --gzip --cores 1 --basename "$s" --output_dir trimming "${s}_R1.fastq.gz" > "tg_$s.log" 2>&1
    fastqc -q -o in "${s}_R1.fastq.gz" > /dev/null 2>&1 ) \
    || { echo "ERROR: staging $s failed"; FAIL=1; }
  printf '1000 + 0 in total (QC-passed reads + QC-failed reads)\n0 + 0 secondary\n0 + 0 supplementary\n0 + 0 duplicates\n900 + 0 mapped (90.00%% : N/A)\n0 + 0 paired in sequencing\n' \
    > "$T/mq/in/${s}_flagstat.txt"
done
cp "$T/mq/trimming"/*_trimming_report.txt "$T/mq/in/"
python3 workflow/scripts/multiqc_sample_names.py "$T/mq/names.tsv" X_R1 X_R2 X_R3
if ! multiqc --force --no-ansi -c workflow/default-config/multiqc_config.yaml \
    --replace-names "$T/mq/names.tsv" -o "$T/mq/out" -n r "$T/mq/in" > "$T/mq/mq.log" 2>&1; then
  echo "ERROR: multiqc failed"; tail -20 "$T/mq/mq.log"; FAIL=1
else
  python3 - "$T/mq/out/r_data" <<'PY' || FAIL=1
import csv, json, sys
D = sys.argv[1]
rows = {r["Sample"] for r in csv.DictReader(open(f"{D}/multiqc_general_stats.txt"), delimiter="\t")}
ok = True
if rows != {"X_R1", "X_R2", "X_R3"}:
    print(f"ERROR: General Statistics must have exactly X_R1, X_R2, X_R3, got {sorted(rows)}"); ok = False
d = json.load(open(f"{D}/multiqc_data.json"))
for mod, srcs in d.get("report_data_sources", {}).items():
    names = {n for s in srcs.values() for n in s}
    if names - {"X_R1", "X_R2", "X_R3"}:
        print(f"ERROR: {mod} has rows {sorted(names)}"); ok = False
sys.exit(0 if ok else 1)
PY
fi

exit $FAIL
