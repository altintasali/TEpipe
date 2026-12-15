#!/usr/bin/env bash
# Guard 91: the optional fastp step (trimming.fastp) is planned only when
# enabled, STAR then reads its output, and MultiQC names its rows by sample
#
# Run on its own:   .tests/guards/91_fastp_step_is_optional_and_feeds_star.sh
# Run all guards:   .tests/guards/run.sh
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
guard_init

# --forceall: plan every job even where outputs already exist.
# off: no fastp job, STAR reads Trim Galore!'s output
sed '/^  fastp:$/{n;s/enabled: true/enabled: false/}' config/test.yaml > "$T/off.yaml"
grep -A1 '^  fastp:$' "$T/off.yaml" | grep -q 'enabled: false' \
  || { echo "ERROR: could not switch fastp off in the test config"; FAIL=1; }
if ! snakemake --configfile "$T/off.yaml" -n -p --forceall --cores 1 >"$T/off.log" 2>&1; then
  echo "ERROR: fastp disabled must dry-run"; tail -40 "$T/off.log"; FAIL=1
else
  grep -qE "^rule fastp_(pe|se):|^fastp_(pe|se) +[0-9]+" "$T/off.log" \
    && { echo "ERROR: fastp planned while disabled"; FAIL=1; }
  grep -E -- "--readFilesIn" "$T/off.log" | grep -q "results/fastp/" \
    && { echo "ERROR: STAR reads results/fastp/ while fastp is disabled"; FAIL=1; }
fi

# on (config/test.yaml): both rules, and STAR reads results/fastp/ --
# treatment_rep2 is paired-end, treatment_rep3 single-end
if ! snakemake --configfile config/test.yaml -n -p --forceall --cores 1 >"$T/on.log" 2>&1; then
  echo "ERROR: config/test.yaml (fastp enabled) must dry-run"; tail -40 "$T/on.log"; FAIL=1
else
  for r in fastp_pe fastp_se; do
    grep -qE "^rule $r:|^$r +[0-9]+" "$T/on.log" || { echo "ERROR: $r not planned"; FAIL=1; }
  done
  grep -E -- "--readFilesIn" "$T/on.log" > "$T/star.cmds"
  grep -q "results/fastp/treatment_rep2_R1.fastq.gz results/fastp/treatment_rep2_R2.fastq.gz" "$T/star.cmds" \
    || { echo "ERROR: STAR does not read fastp's paired output"; FAIL=1; }
  grep -q "results/fastp/treatment_rep3.fastq.gz" "$T/star.cmds" \
    || { echo "ERROR: STAR does not read fastp's single-end output"; FAIL=1; }
  grep -q "results/trimming/" "$T/star.cmds" \
    && { echo "ERROR: STAR still reads results/trimming/ with fastp enabled"; FAIL=1; }
fi

# MultiQC: fastp's own report takes the sample name from -R (the rule passes
# -R {sample}), not from the input file name; FastQC on its paired output is
# mapped through --replace-names like the raw FastQC reports.
mkdir -p "$T/mq/fastp"
( set -eu; cd "$T/mq"
  R=$GUARD_REPO_ROOT/.tests/reads
  fastp -i "$R/treatment_rep2_R1.fastq.gz" -I "$R/treatment_rep2_R2.fastq.gz" \
    -o fastp/pe_R1.fastq.gz -O fastp/pe_R2.fastq.gz -R pe -A -Q -G -l 20 \
    -j fastp/pe.fastp.json -h fastp/pe.fastp.html > pe.log 2>&1
  fastp -i "$R/treatment_rep3_R1.fastq.gz" -o fastp/se.fastq.gz -R se -A -Q -G -l 20 \
    -j fastp/se.fastp.json -h fastp/se.fastp.html > se.log 2>&1
  fastqc -q -o fastp fastp/pe_R1.fastq.gz fastp/pe_R2.fastq.gz fastp/se.fastq.gz > /dev/null 2>&1 ) \
  || { echo "ERROR: running fastp/FastQC failed"; FAIL=1; }
python3 workflow/scripts/multiqc_sample_names.py "$T/mq/names.tsv" pe se
if ! multiqc --force --no-ansi -c workflow/default-config/multiqc_config.yaml \
    --replace-names "$T/mq/names.tsv" -o "$T/mq/out" -n r "$T/mq/fastp" > "$T/mq/mq.log" 2>&1; then
  echo "ERROR: multiqc failed"; tail -20 "$T/mq/mq.log"; FAIL=1
else
  python3 - "$T/mq/out/r_data" <<'PY' || FAIL=1
import json, sys
d = json.load(open(f"{sys.argv[1]}/multiqc_data.json"))
src = d.get("report_data_sources", {})
ok = True
if "fastp" not in src:
    print(f"ERROR: no fastp section; modules: {sorted(src)}"); ok = False
for mod, srcs in src.items():
    names = {n for s in srcs.values() for n in s}
    if names - {"pe", "se"}:
        print(f"ERROR: {mod} has rows {sorted(names)}"); ok = False
sys.exit(0 if ok else 1)
PY
fi

exit $FAIL
