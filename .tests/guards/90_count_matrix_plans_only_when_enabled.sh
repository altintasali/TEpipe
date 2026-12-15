#!/usr/bin/env bash
# Guard 90: count_matrix is planned by default, not when disabled, and is
# skipped with a warning (not an error) without the chimeric-reads screen
# (its models come from candidates.tsv.gz)
#
# Run on its own:   .tests/guards/90_count_matrix_plans_only_when_enabled.sh
# Run all guards:   .tests/guards/run.sh
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
guard_init

RULES="count_matrix_reference|count_matrix_star_index|count_matrix_star_align|count_matrix_salmon|count_matrix_aggregate"

# on (the default): every one of them
if ! snakemake --configfile config/test.yaml -n --forceall --cores 1 >"$T/on.log" 2>&1; then
  echo "ERROR: default config must dry-run"; tail -40 "$T/on.log"; FAIL=1
else
  for r in ${RULES//|/ }; do
    grep -q "^rule $r:" "$T/on.log" || grep -qE "^$r +[0-9]+" "$T/on.log" \
      || { echo "ERROR: $r not planned by default"; FAIL=1; }
  done
fi

# off: none of its rules
{ cat config/test.yaml; printf '\ncount_matrix:\n  enabled: false\n'; } > "$T/off.yaml"
if ! snakemake --configfile "$T/off.yaml" -n --forceall --cores 1 >"$T/off.log" 2>&1; then
  echo "ERROR: count_matrix.enabled: false must dry-run"; tail -40 "$T/off.log"; FAIL=1
elif grep -qE "$RULES" "$T/off.log"; then
  echo "ERROR: count_matrix rules planned while disabled"; FAIL=1
fi

# default without the chimeric-reads screen: dry-runs, skips it, says why
sed '/^  chimeric_reads:$/{n;s/enabled: true/enabled: false/}' config/test.yaml > "$T/no_cr.yaml"
if ! snakemake --configfile "$T/no_cr.yaml" -n --forceall --cores 1 >"$T/no_cr.log" 2>&1; then
  echo "ERROR: default config without chimera.chimeric_reads must dry-run"; tail -40 "$T/no_cr.log"; FAIL=1
else
  grep -qE "$RULES" "$T/no_cr.log" && { echo "ERROR: count_matrix planned without chimeric_reads"; FAIL=1; }
  grep -q "count_matrix: skipped, because chimera.chimeric_reads.enabled is false" "$T/no_cr.log" \
    || { echo "ERROR: no skip warning for count_matrix without chimeric_reads"; tail -20 "$T/no_cr.log"; FAIL=1; }
fi

exit $FAIL
