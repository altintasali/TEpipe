#!/usr/bin/env bash
# Guard 90: count_matrix plans its rules only when enabled, and refuses to run
# without the chimeric-reads screen (its models come from candidates.tsv.gz)
#
# Run on its own:   .tests/guards/90_count_matrix_plans_only_when_enabled.sh
# Run all guards:   .tests/guards/run.sh
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
guard_init

RULES="count_matrix_reference|count_matrix_star_index|count_matrix_star_align|count_matrix_salmon|count_matrix_aggregate"

# off (the default): none of its rules
if ! snakemake --configfile config/test.yaml -n --cores 1 >"$T/off.log" 2>&1; then
  echo "ERROR: default config must dry-run"; tail -40 "$T/off.log"; FAIL=1
elif grep -qE "$RULES" "$T/off.log"; then
  echo "ERROR: count_matrix rules planned while disabled"; FAIL=1
fi

# on: every one of them
{ cat config/test.yaml; printf '\ncount_matrix:\n  enabled: true\n  min_samples: 1\n'; } > "$T/on.yaml"
if ! snakemake --configfile "$T/on.yaml" -n --cores 1 >"$T/on.log" 2>&1; then
  echo "ERROR: count_matrix.enabled: true must dry-run"; tail -40 "$T/on.log"; FAIL=1
else
  for r in ${RULES//|/ }; do
    grep -q "^rule $r:" "$T/on.log" || grep -qE "^$r +[0-9]+" "$T/on.log" \
      || { echo "ERROR: $r not planned with count_matrix.enabled: true"; FAIL=1; }
  done
fi

# on without the chimeric-reads screen: a clear error, not a missing-input one
sed '/^  chimeric_reads:$/{n;s/enabled: true/enabled: false/}' "$T/on.yaml" > "$T/no_cr.yaml"
if snakemake --configfile "$T/no_cr.yaml" -n --cores 1 >"$T/no_cr.log" 2>&1; then
  echo "ERROR: count_matrix without chimera.chimeric_reads must fail"; FAIL=1
elif ! grep -q "count_matrix.enabled needs chimera.chimeric_reads.enabled" "$T/no_cr.log"; then
  echo "ERROR: wrong error for count_matrix without chimeric_reads"; tail -20 "$T/no_cr.log"; FAIL=1
fi

exit $FAIL
