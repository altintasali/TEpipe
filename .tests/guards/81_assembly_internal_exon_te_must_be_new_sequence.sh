#!/usr/bin/env bash
# Guard 81: an assembly te_exonized call needs TE sequence the annotation lacks
#
# In testing, most of the
# assembly screen's false novel calls were te_exonized calls on ordinary
# transcripts:
#   - an annotated internal exon that contains a TE (the TE is already
#     annotated exon sequence) -> now annotated_internal_exon_embedded_te;
#   - an exon ending a few bp before a TE, counted as overlapping it through
#     the +/- breakpoint tolerance -> now not a TE exon at all (the tolerance
#     is for the TSS only).
# A TE exon in an intron, or an annotated exon extended into a TE by more
# than the tolerance, stays te_exonized.
#
# Run on its own:   .tests/guards/81_assembly_internal_exon_te_must_be_new_sequence.sh
# Run all guards:   .tests/guards/run.sh
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
guard_init

# GENE1 (+): exons [1000,1200) [2000,2200) [3000,3200) [4000,4200)
printf 'chr1\t1000\t4200\tGENE1\t.\t+\n' > "$T/genes.bed"
printf 'chr1\t1000\t1200\tGENE1\t.\t+\nchr1\t2000\t2200\tGENE1\t.\t+\nchr1\t3000\t3200\tGENE1\t.\t+\nchr1\t4000\t4200\tGENE1\t.\t+\n' > "$T/exons.bed"
# TE_IN: inside annotated exon 2. TE_ADJ: ends 3 bp before exon 3.
# TE_INTRON: in intron 3. TE_EXT: starts inside exon 3 and runs 60 bp past it.
printf 'chr1\t2050\t2150\tTE_IN\t.\t+\tAlu\tSINE\tB1_Mm\nchr1\t2900\t2997\tTE_ADJ\t.\t+\tID\tSINE\tID_B1\nchr1\t3500\t3600\tTE_INTRON\t.\t+\tERVL\tLTR\tMT2_Mm\nchr1\t3150\t3260\tTE_EXT\t.\t+\tL1\tLINE\tL1Md_T\n' > "$T/te.bed"
: > "$T/first_exons.bed"
: > "$T/last_exons.bed"
gtf() { printf 'chr1\tStringTie\texon\t%s\t%s\t.\t+\t.\ttranscript_id "%s"; gene_id "G";\n' "$2" "$3" "$1"; }
{
  # T_ANN: the annotated transcript itself -> TE_IN is annotated sequence
  gtf T_ANN 1001 1200; gtf T_ANN 2001 2200; gtf T_ANN 3001 3200; gtf T_ANN 4001 4200
  # T_ADJ: exons 1,3,4 (exon 3 starts 3 bp after TE_ADJ ends: no overlap)
  gtf T_ADJ 1001 1200; gtf T_ADJ 3001 3200; gtf T_ADJ 4001 4200
  # T_NEW: a new exon in intron 3 made of TE_INTRON
  gtf T_NEW 1001 1200; gtf T_NEW 3001 3200; gtf T_NEW 3511 3590; gtf T_NEW 4001 4200
  # T_EXT: exon 3 extended 60 bp into TE_EXT (alternative donor in the TE)
  gtf T_EXT 1001 1200; gtf T_EXT 3001 3260; gtf T_EXT 4001 4200
  # T_BOTH: annotated exon 2 (TE_IN) then the new TE exon: the new one is named
  gtf T_BOTH 1001 1200; gtf T_BOTH 2001 2200; gtf T_BOTH 3511 3590; gtf T_BOTH 4001 4200
} > "$T/stringtie.gtf"

fixture_introns_from_exons "$T/exons.bed" "$T/introns.tsv.gz"
if ! python3 workflow/scripts/classify_chimera_assembly.py \
      --gtf "$T/stringtie.gtf" --annotated-introns "$T/introns.tsv.gz" --genes "$T/genes.bed" --exons "$T/exons.bed" \
      --first-exons "$T/first_exons.bed" --last-exons "$T/last_exons.bed" --te "$T/te.bed" \
      --breakpoint-tolerance 5 --require-tss-in-te --out "$T/out.tsv" > "$T/log" 2>&1; then
  echo "ERROR: classify_chimera_assembly.py failed"; cat "$T/log"; exit 1
fi
col() { awk -F'\t' -v id="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i; next} $1==id{print $k}' "$T/out.tsv"; }
# every row of a transcript (one per TE-carrying exon), "type:status/te"
# sorted and ";"-joined
check() {
  got=$(awk -F'\t' -v id="$1" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next}
        $1==id{print $h["chimera_type"]":"$h["chimera_status"]"/"$h["te_id"]}' "$T/out.tsv" \
        | sort | paste -sd';')
  [ "$got" = "$2" ] || { echo "ERROR: $1 gave '$got', expected '$2'"; cat "$T/out.tsv"; FAIL=1; }
}
# every TE-carrying exon is its own row
check T_ANN 'te_exonized:annotated/TE_EXT;te_exonized:annotated/TE_IN'
# exon 3 (TE_EXT in its annotated part) is reached by skipping exon 2: a new
# splice, so novel (as T_ADJ below)
check T_NEW 'te_exonized:novel/TE_EXT;te_exonized:novel/TE_INTRON'
check T_EXT te_exonized:novel/TE_EXT
# the new splice between exon 2 and the TE_INTRON exon is TE_INTRON's: exon
# 2, whose TE is annotated sequence, stays annotated
check T_BOTH 'te_exonized:annotated/TE_IN;te_exonized:novel/TE_INTRON'
# T_ADJ's exon 3 holds TE_EXT in its annotated part, but T_ADJ skips exon 2,
# so its splice into exon 3 is new: novel. The adjacent TE_ADJ (3 bp away,
# inside the tolerance) is not among its TE hits
check T_ADJ te_exonized:novel/TE_EXT
case ",$(col T_ADJ te_hits_all)," in *,TE_ADJ,*)
  echo "ERROR: T_ADJ: TE_ADJ ends 3 bp before the exon and must not count as overlapping it"; FAIL=1 ;; esac

python3 - <<'EOF' || FAIL=1
import sys
sys.path.insert(0, "workflow/scripts")
from chimera_exon_context import call_kind
assert call_kind("annotated_internal_exon_embedded_te") == "annotated", "new type must count as annotated"
EOF

exit $FAIL
