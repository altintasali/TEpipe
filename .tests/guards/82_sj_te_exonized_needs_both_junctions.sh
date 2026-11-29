#!/usr/bin/env bash
# Guard 82: the SJ screen types te_exonized from the TE exon's two junctions
#
# A gene_to_te junction was typed te_exonized whenever the gene has an
# annotated exon downstream of the donor, te_terminated otherwise. That says
# nothing about whether the transcript comes back out of the TE: on
# simulated data every TE-terminated transcript leaving an internal exon was
# typed te_exonized (0 of 172, TEpipe_benchmark). Now te_exonized needs the
# other side of the TE exon: a junction back into the same gene, same strand,
# <= 500 bp after the entry, leaving from a TE (any copy) or from non-TE sequence
# (a partly-TE exon) but not from an annotated exon -- within a sample in the
# per-sample table and across samples in the cohort table.
#
# Run on its own:   .tests/guards/82_sj_te_exonized_needs_both_junctions.sh
# Run all guards:   .tests/guards/run.sh
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
guard_init

# GENE1 (+): exons [1000,1200) [3000,3200) [5000,5200)
# GENE2 (+): exons [10000,10200) [11000,11200) [13000,13200)
printf 'chr1\t1000\t5200\tGENE1\t.\t+\nchr1\t10000\t13200\tGENE2\t.\t+\n' > "$T/genes.bed"
printf 'chr1\t1000\t1200\tGENE1\t.\t+\nchr1\t3000\t3200\tGENE1\t.\t+\nchr1\t5000\t5200\tGENE1\t.\t+\nchr1\t10000\t10200\tGENE2\t.\t+\nchr1\t11000\t11200\tGENE2\t.\t+\nchr1\t13000\t13200\tGENE2\t.\t+\n' > "$T/exons.bed"
# TE_X in intron 1 (an exon of it is spliced in), TE_T in intron 2 (the
# transcript ends in it), TE_I in intron 2 (an internal promoter).
printf 'chr1\t2000\t2300\tTE_X\t.\t+\tAlu\tSINE\tB1_Mm\nchr1\t3600\t3900\tTE_T\t.\t+\tB2\tSINE\tB2_Mm1a\nchr1\t4400\t4700\tTE_I\t.\t+\tERVL\tLTR\tMT2_Mm\nchr1\t10400\t10500\tTE_P\t.\t+\tAlu\tSINE\tB1_Mm\nchr1\t11500\t11700\tTE_Q\t.\t+\tB2\tSINE\tB2_Mm2\n' > "$T/te.bed"
# SJ.out.tab: chrom, first intron base, last intron base (1-based), strand
# (1 = +), motif, annotated, unique, multi, overhang
J_IN='chr1\t1201\t2049\t1\t1\t0\t5\t0\t30\n'    # exon 1 -> TE_X (acceptor 2050)
J_OUT='chr1\t2251\t3000\t1\t1\t0\t5\t0\t30\n'   # TE_X (donor 2250) -> exon 2
J_TERM='chr1\t3201\t3699\t1\t1\t0\t5\t0\t30\n'  # exon 2 -> TE_T, no way back
J_INIT='chr1\t4601\t5000\t1\t1\t0\t5\t0\t30\n'  # TE_I -> exon 3 (900 bp after J_TERM: too far to be one exon)
# GENE2: an exon [10450,10600) only partly TE (TE_P), left from non-TE
# sequence; TE_Q entered from exon 2 with only the gene's own splice of
# exon 2 -> exon 3 downstream (annotated exon: no partner, terminated)
J_PIN='chr1\t10201\t10449\t1\t1\t0\t5\t0\t30\n'   # exon 1 -> TE_P
J_POUT='chr1\t10601\t11000\t1\t1\t0\t5\t0\t30\n'  # non-TE -> exon 2
J_QIN='chr1\t11201\t11599\t1\t1\t0\t5\t0\t30\n'   # exon 2 -> TE_Q
J_ANN='chr1\t11201\t13000\t1\t1\t0\t5\t0\t30\n'   # exon 2 -> exon 3
printf "$J_IN$J_OUT$J_TERM$J_INIT$J_PIN$J_POUT$J_QIN$J_ANN" > "$T/S1_SJ.out.tab"
printf "$J_IN" > "$T/S2_SJ.out.tab"   # S2 and S3 each saw one side of TE_X's exon
printf "$J_OUT" > "$T/S3_SJ.out.tab"

for s in S1 S2 S3; do
  python3 workflow/scripts/classify_chimera_splice_junctions.py --sj "$T/${s}_SJ.out.tab" \
      --genes "$T/genes.bed" --exons "$T/exons.bed" --te "$T/te.bed" --sample $s \
      --require-canonical --out "$T/$s.tsv" > "$T/$s.log" 2>&1 \
    || { echo "ERROR: classifier failed on $s"; cat "$T/$s.log"; exit 1; }
done
type_of() {  # file event_id -> chimera_type
  awk -F'\t' -v id="$2" 'NR==1{for(i=1;i<=NF;i++) if($i=="chimera_type") c=i; next} $1==id{print $c}' "$1"
}
check() {
  got=$(type_of "$1" "$2")
  [ "$got" = "$3" ] || { echo "ERROR: $(basename "$1") $2: got '$got', expected '$3'"; cat "$1"; FAIL=1; }
}
check "$T/S1.tsv" "chr1:1201:2049:+" te_exonized
check "$T/S1.tsv" "chr1:2251:3000:+" te_exonized
check "$T/S1.tsv" "chr1:3201:3699:+" te_terminated
check "$T/S1.tsv" "chr1:4601:5000:+" te_initiated
check "$T/S1.tsv" "chr1:10201:10449:+" te_exonized     # partly-TE exon
check "$T/S1.tsv" "chr1:11201:11599:+" te_terminated   # annotated exit only
check "$T/S2.tsv" "chr1:1201:2049:+" te_terminated   # partner not in this sample
check "$T/S3.tsv" "chr1:2251:3000:+" te_initiated

# cohort table, S2 and S3 only: the pair is found across samples
python3 workflow/scripts/chimera_splice_junctions_counts.py --tables "$T/S2.tsv" "$T/S3.tsv" \
    --sample-names S2 S3 --out-events "$T/events.tsv" --out-te-events "$T/te_events.tsv" > "$T/c.log" 2>&1 \
  || { echo "ERROR: chimera_splice_junctions_counts.py failed"; cat "$T/c.log"; exit 1; }
check "$T/te_events.tsv" "chr1:1201:2049:+" te_exonized
check "$T/te_events.tsv" "chr1:2251:3000:+" te_exonized

exit $FAIL
