#!/usr/bin/env bash
# Guard 84: an assembly te_initiated call needs a new splice out of the TE exon
#
# In testing, a third of the assembly screen's false
# te_initiated calls were 5'-truncated assemblies of ordinary transcripts:
# StringTie started the transcript in an annotated internal exon that holds a
# TE, so its TSS fell in the TE, and its first junction was the annotation's
# own. A TE first exon that leaves at an ANNOTATED splice donor is annotated
# when its TE is annotated exon sequence, and extended when the exon starts
# before the annotated one, in the TE (the 5' counterpart of guard 83). A TE
# first exon that leaves at a new donor stays novel.
#
# Run on its own:   .tests/guards/84_assembly_te_initiated_needs_novel_donor.sh
# Run all guards:   .tests/guards/run.sh
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
guard_init

# GENE1 (+): exons [1000,1200) [2000,2200) [3000,3200)
# GENE2 (-): exons [10000,10200) [11000,11200) [12000,12200) (5'->3': 12000 first)
printf 'chr1\t1000\t3200\tGENE1\t.\t+\nchr1\t10000\t12200\tGENE2\t.\t-\n' > "$T/genes.bed"
printf 'chr1\t1000\t1200\tGENE1\t.\t+\nchr1\t2000\t2200\tGENE1\t.\t+\nchr1\t3000\t3200\tGENE1\t.\t+\nchr1\t10000\t10200\tGENE2\t.\t-\nchr1\t11000\t11200\tGENE2\t.\t-\nchr1\t12000\t12200\tGENE2\t.\t-\n' > "$T/exons.bed"
printf 'chr1\t1000\t1200\tGENE1\t.\t+\nchr1\t12000\t12200\tGENE2\t.\t-\n' > "$T/first_exons.bed"
printf 'chr1\t3000\t3200\tGENE1\t.\t+\nchr1\t10000\t10200\tGENE2\t.\t-\n' > "$T/last_exons.bed"
# TE_IN inside GENE1 exon 2; TE_I1 in GENE1 intron 1; TE_U in intron 1 just
# upstream of exon 2; TE_M inside GENE2 exon 2; TE_M2 in GENE2 intron 1.
printf 'chr1\t2050\t2150\tTE_IN\t.\t+\tAlu\tSINE\tB1_Mm\nchr1\t1500\t1700\tTE_I1\t.\t+\tERVL\tLTR\tMT2_Mm\nchr1\t1800\t1900\tTE_U\t.\t+\tERVK\tLTR\tRLTR10\nchr1\t11050\t11150\tTE_M\t.\t-\tB2\tSINE\tB2_Mm1a\nchr1\t11500\t11700\tTE_M2\t.\t-\tL1\tLINE\tL1Md_T\n' > "$T/te.bed"
gtf() { printf 'chr1\tStringTie\texon\t%s\t%s\t.\t%s\t.\ttranscript_id "%s"; gene_id "G";\n' "$3" "$4" "$2" "$1"; }
{
  # T_TRUNC: starts inside annotated exon 2, in TE_IN, then the gene's own splice
  gtf T_TRUNC + 2061 2200; gtf T_TRUNC + 3001 3200
  # T_UP: exon 2 extended upstream to a TSS in TE_U, same donor
  gtf T_UP + 1851 2200; gtf T_UP + 3001 3200
  # T_INIT: a new exon starting in TE_I1, new donor at 1650, spliced to exon 2
  gtf T_INIT + 1511 1650; gtf T_INIT + 2001 2200; gtf T_INIT + 3001 3200
  # T_NEAR: donor 3 bp from the annotated one (within the tolerance)
  gtf T_NEAR + 2061 2203; gtf T_NEAR + 3001 3200
  # minus strand: starts inside exon 2 (TSS 11140 in TE_M), gene's own donor 11000
  gtf T_MTRUNC - 11001 11140; gtf T_MTRUNC - 10001 10200
  # minus strand: a new exon from TE_M2 (TSS 11690), new donor 11550
  gtf T_MINIT - 11551 11690; gtf T_MINIT - 11001 11200; gtf T_MINIT - 10001 10200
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
check T_TRUNC te_initiated:annotated/TE_IN
# exon 2 extended upstream into TE_U, same donor: known splicing, new TE
# sequence at the free 5' end -> extended
check T_UP te_initiated:extended/TE_U
# exon 2 (TE_IN, annotated sequence) is its own row; the new splice into it
# is TE_I1's, so it stays annotated
check T_INIT 'te_exonized:annotated/TE_IN;te_initiated:novel/TE_I1'
check T_NEAR te_initiated:annotated/TE_IN
check T_MTRUNC te_initiated:annotated/TE_M
check T_MINIT 'te_exonized:annotated/TE_M;te_initiated:novel/TE_M2'

exit $FAIL
