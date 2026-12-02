#!/usr/bin/env bash
# Guard 88: changing a sample's strandedness reruns its strand-dependent jobs
#
# Run on its own:   .tests/guards/88_strandedness_change_reruns_jobs.sh
# Run all guards:   .tests/guards/run.sh
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
guard_init

# --- The --stranded value comes from get_strandedness_param, which reads
# `input` for an "auto" sample. Snakemake leaves params functions that read
# input out of its params rerun trigger, so changing a declared value in
# samples.csv (forward -> reverse, or auto -> reverse) left finished TEcount,
# TElocal and chimera jobs in place, silently mixing strand settings. Every
# rule that takes the strandedness input must also carry the declared mode as
# a plain params value (declared_strandedness), which the trigger does see.
python3 - <<'PY' || FAIL=1
import glob, re, sys
ok = True
n = 0
for p in sorted(glob.glob("workflow/rules/*.smk")):
    text = open(p).read()
    for block in re.split(r"\n(?=rule \w+:)", text):
        m = re.match(r"rule (\w+):", block)
        if not m or "strandedness=strandedness_input" not in block:
            continue
        n += 1
        params = block.split("    params:", 1)
        if len(params) < 2 or "declared_strandedness=declared_strandedness" not in params[1]:
            print(f"ERROR: rule {m.group(1)} ({p}) takes the strandedness input but has no "
                  "declared_strandedness param, so a changed samples.csv strandedness won't rerun it")
            ok = False
if n < 6:
    print(f"ERROR: expected >= 6 strand-dependent rules, found {n}"); ok = False
# the param must not read input, or Snakemake stops tracking it again
src = open("workflow/rules/common/runtime.smk").read()
m = re.search(r"def declared_strandedness\(([^)]*)\)", src)
if not m or m.group(1).strip() != "wildcards":
    print(f"ERROR: declared_strandedness must take only wildcards, got {m.group(1) if m else None!r}")
    ok = False
sys.exit(0 if ok else 1)
PY

# --- and the value reaches the jobs: a dry-run with one declared sample
awk -F, 'BEGIN{OFS=","} NR==1{print;next} {if($1=="control_rep1") $4="reverse"; print}' \
  .tests/samples.csv > "$T/s.csv"
sed "s|^samples: .*|samples: $T/s.csv|" config/test.yaml > "$T/c.yaml"
if ! snakemake --configfile "$T/c.yaml" -n --cores 1 \
    results/tecount/control_rep1.cntTable.gz > "$T/dry.log" 2>&1; then
  echo "ERROR: dry-run failed"; tail -20 "$T/dry.log"; FAIL=1
fi

exit $FAIL
