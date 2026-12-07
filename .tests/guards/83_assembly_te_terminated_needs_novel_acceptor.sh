#!/usr/bin/env bash
# Guard 83: an assembly te_terminated call needs a new splice into the last exon
#
# In testing, most of the assembly screen's remaining
# false novel calls were te_terminated calls whose TE-bearing last exon starts
# at an ANNOTATED splice acceptor and simply runs on into a TE: read-through
# past the gene end, intron retention, a longer 3' UTR. Their splicing is the
# annotation's, so they get chimera_status extended (kept apart from novel;
# no chimera row in the count matrix). A TE-terminated transcript with a
# novel acceptor stays novel.
#
# Run on its own:   .tests/guards/83_assembly_te_terminated_needs_novel_acceptor.sh
# Run all guards:   .tests/guards/run.sh
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
guard_init

# GENE1 (+): exons [1000,1200) [2000,2200) [3000,3200) [4000,4200)
# GENE2 (-): exons [10000,10200) [11000,11200) [12000,12200) (5'->3': 12000 first)
# GENE3 (+): exons [20000,20200) [21000,21200)
printf 'chr1\t1000\t4200\tGENE1\t.\t+\nchr1\t10000\t12200\tGENE2\t.\t-\nchr1\t20000\t21200\tGENE3\t.\t+\n' > "$T/genes.bed"
printf 'chr1\t1000\t1200\tGENE1\t.\t+\nchr1\t2000\t2200\tGENE1\t.\t+\nchr1\t3000\t3200\tGENE1\t.\t+\nchr1\t4000\t4200\tGENE1\t.\t+\nchr1\t10000\t10200\tGENE2\t.\t-\nchr1\t11000\t11200\tGENE2\t.\t-\nchr1\t12000\t12200\tGENE2\t.\t-\nchr1\t20000\t20200\tGENE3\t.\t+\nchr1\t21000\t21200\tGENE3\t.\t+\n' > "$T/exons.bed"
: > "$T/first_exons.bed"
printf 'chr1\t4000\t4200\tGENE1\t.\t+\nchr1\t10000\t10200\tGENE2\t.\t-\nchr1\t21000\t21200\tGENE3\t.\t+\n' > "$T/last_exons.bed"
# TE_DOWN past GENE1's end; TE_I2 in GENE1 intron 2; TE_UTR inside
# GENE3's annotated last exon; TE_M past GENE2's end (its 3' side, lower coords);
# TE_M2 in GENE2 intron 1.
printf 'chr1\t4500\t4700\tTE_DOWN\t.\t+\tB2\tSINE\tB2_Mm1a\nchr1\t2400\t2550\tTE_I2\t.\t+\tAlu\tSINE\tB1_Mm\nchr1\t21100\t21150\tTE_UTR\t.\t+\tID\tSINE\tID_B1\nchr1\t9600\t9700\tTE_M\t.\t-\tERVL\tLTR\tMT2_Mm\nchr1\t10600\t10850\tTE_M2\t.\t-\tL1\tLINE\tL1Md_T\n' > "$T/te.bed"
gtf() { printf 'chr1\tStringTie\texon\t%s\t%s\t.\t%s\t.\ttranscript_id "%s"; gene_id "G";\n' "$3" "$4" "$2" "$1"; }
{
  # T_RT: annotated last exon read through past the gene end into TE_DOWN
  gtf T_RT + 1001 1200; gtf T_RT + 3001 3200; gtf T_RT + 4001 4800
  # T_IR: exon 2 runs on into intron 2 and ends in TE_I2 (retained intron)
  gtf T_IR + 1001 1200; gtf T_IR + 2001 2600
  # T_TERM: exon 2 spliced to a new acceptor inside TE_I2, ends there
  gtf T_TERM + 1001 1200; gtf T_TERM + 2001 2200; gtf T_TERM + 2451 2700
  # T_NEAR: new acceptor 3 bp from the annotated one (within the tolerance)
  gtf T_NEAR + 1001 1200; gtf T_NEAR + 3001 3200; gtf T_NEAR + 4004 4800
  # T_UTR: GENE3's annotated transcript, TE inside its annotated last exon (control)
  gtf T_UTR + 20001 20200; gtf T_UTR + 21001 21200
  # minus strand: annotated last exon [10000,10200) read through to TE_M
  gtf T_MRT - 12001 12200; gtf T_MRT - 11001 11200; gtf T_MRT - 9551 10200
  # minus strand: new acceptor (exon end 10800) inside TE_M2
  gtf T_MTERM - 12001 12200; gtf T_MTERM - 11001 11200; gtf T_MTERM - 10501 10800
} > "$T/stringtie.gtf"

fixture_introns_from_exons "$T/exons.bed" "$T/introns.tsv.gz"
if ! python3 workflow/scripts/classify_chimera_assembly.py \
      --gtf "$T/stringtie.gtf" --annotated-introns "$T/introns.tsv.gz" --genes "$T/genes.bed" --exons "$T/exons.bed" \
      --first-exons "$T/first_exons.bed" --last-exons "$T/last_exons.bed" --te "$T/te.bed" \
      --breakpoint-tolerance 5 --require-tss-in-te --out "$T/out.tsv" > "$T/log" 2>&1; then
  echo "ERROR: classify_chimera_assembly.py failed"; cat "$T/log"; exit 1
fi
col() { awk -F'\t' -v id="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i; next} $1==id{print $k}' "$T/out.tsv"; }
check() {
  got="$(col "$1" chimera_type):$(col "$1" chimera_status)/$(col "$1" te_id)"
  [ "$got" = "$2" ] || { echo "ERROR: $1 gave '$got', expected '$2'"; cat "$T/out.tsv"; FAIL=1; }
}
# entered at the annotated acceptor, the last exon runs past its annotated
# end into the TE: known splicing, new TE sequence at the free end -> extended
check T_RT te_terminated:extended/TE_DOWN
check T_IR te_terminated:extended/TE_I2
check T_TERM te_terminated:novel/TE_I2
check T_NEAR te_terminated:extended/TE_DOWN
check T_UTR te_terminated:annotated/TE_UTR
check T_MRT te_terminated:extended/TE_M
check T_MTERM te_terminated:novel/TE_M2

python3 - <<'PY' || FAIL=1
import sys
sys.path.insert(0, "workflow/scripts")
from chimera_exon_context import CALL_KINDS
assert "extended" in CALL_KINDS, "extended must be a reported chimera_status"
PY

exit $FAIL
