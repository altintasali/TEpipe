#!/usr/bin/env bash
# Guard 87: the SJ screen names a TE just before a new first exon (te_upstream)
#
# Many te_initiated transcripts start in a TE and splice out of a new first
# exon a few hundred bp past it; the donor lies on no exon or TE, so the
# junction is other_to_gene and the TE -> gene route never names that TE.
# chimera_splice_junctions_te_downstream.py --route upstream names it when
# read coverage runs unbroken from the TE to the donor, and
# chimera_splice_junctions_counts.py --te-upstream types the junction
# te_initiated (direction te_upstream_to_gene), so it reaches
# te-gene-junctions and the counts matrix.
#
#   GENE1: TE_U (1301-1600), new exon to 1900 -> exon at 3001: covered  -> named
#   GENE2: TE_G (10301-10600), coverage gap before the donor at 10900   -> not named
#   GENE1: donor at 4500 -> exon 5001, TE_U 2.9 kb upstream               -> not named
#
# Run on its own:   .tests/guards/87_sj_te_upstream_names_the_te.sh
# Run all guards:   .tests/guards/run.sh
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
guard_init

printf 'chr1\t3000\t5200\tGENE1\t.\t+\nchr1\t12000\t13200\tGENE2\t.\t+\n' > "$T/genes.bed"
printf 'chr1\t3000\t3200\tGENE1\t.\t+\nchr1\t5000\t5200\tGENE1\t.\t+\nchr1\t12000\t12200\tGENE2\t.\t+\n' > "$T/exons.bed"
printf 'chr1\t1300\t1600\tTE_U\t.\t-\tB2\tSINE\tB2_Mm1a\nchr1\t10300\t10600\tTE_G\t.\t+\tAlu\tSINE\tB1_Mm\n' > "$T/te.bed"
# SJ.out.tab: chrom, first/last intron base (1-based), strand (1 = +), motif,
# annotated, unique, multi, overhang. Donors at 1900, 10900 and 4500.
printf 'chr1\t1901\t3000\t1\t1\t0\t6\t0\t30\nchr1\t10901\t12000\t1\t1\t0\t6\t0\t30\nchr1\t4501\t5000\t1\t1\t0\t6\t0\t30\n' > "$T/S1_SJ.out.tab"

python3 workflow/scripts/classify_chimera_splice_junctions.py --sj "$T/S1_SJ.out.tab" \
    --genes "$T/genes.bed" --exons "$T/exons.bed" --te "$T/te.bed" --sample S1 \
    --require-canonical --out "$T/S1.tsv" > "$T/S1.log" 2>&1 \
  || { echo "ERROR: classifier failed"; cat "$T/S1.log"; exit 1; }

# a sorted, indexed BAM: 50 bp reads every 10 bp over the covered stretches
python3 - "$T/S1.bam" <<'PY' || { echo "ERROR: could not write the test BAM"; exit 1; }
import sys, pysam
out = sys.argv[1]
hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 20000}]}
spans = [(1250, 1900), (10250, 10650), (10800, 10900), (4200, 4500)]  # 0-based starts
starts = sorted(s for a, b in spans for s in range(a, b - 50 + 1, 10))
with pysam.AlignmentFile(out, "wb", header=hdr) as fh:
    for i, s in enumerate(starts):
        r = pysam.AlignedSegment(fh.header)
        r.query_name, r.reference_id, r.reference_start = f"r{i}", 0, s
        r.cigarstring, r.mapping_quality, r.flag = "50M", 255, 0
        r.query_sequence, r.query_qualities = "A" * 50, pysam.qualitystring_to_array("I" * 50)
        fh.write(r)
pysam.index(out)
PY

python3 workflow/scripts/chimera_splice_junctions_te_downstream.py --route upstream --tables "$T/S1.tsv" \
    --te-bed "$T/te.bed" --bams "$T/S1.bam" --max-distance 2000 --min-reads 5 \
    --min-te-exon-ratio 0.5 --min-gap-depth 1 --out "$T/up.tsv" > "$T/u.log" 2>&1 \
  || { echo "ERROR: chimera_splice_junctions_te_downstream.py --route upstream failed"; cat "$T/u.log"; exit 1; }
python3 workflow/scripts/chimera_splice_junctions_counts.py --exons "$T/exons.bed" --tables "$T/S1.tsv" --sample-names S1 \
    --te-upstream "$T/up.tsv" --out-events "$T/events.tsv" --out-te-events "$T/te_events.tsv" \
    --out-counts "$T/counts.tsv" > "$T/c.log" 2>&1 \
  || { echo "ERROR: chimera_splice_junctions_counts.py failed"; cat "$T/c.log"; exit 1; }

col() {  # file event_id column -> value
  awk -F'\t' -v id="$2" -v name="$3" 'NR==1{for(i=1;i<=NF;i++) if($i==name) c=i; next} $1==id{print $c}' "$1"
}
check() {
  got=$(col "$1" "$2" "$3")
  [ "$got" = "$4" ] || { echo "ERROR: $(basename "$1") $2 $3: got '$got', expected '$4'"; FAIL=1; }
}
check "$T/S1.tsv" "chr1:1901:3000:+" direction other_to_gene
check "$T/te_events.tsv" "chr1:1901:3000:+" te_id TE_U
check "$T/te_events.tsv" "chr1:1901:3000:+" chimera_type te_initiated
check "$T/te_events.tsv" "chr1:1901:3000:+" direction te_upstream_to_gene
check "$T/te_events.tsv" "chr1:1901:3000:+" splice_site near_te
check "$T/te_events.tsv" "chr1:1901:3000:+" splice_site_distance_bp 300
check "$T/counts.tsv" "chr1:1901:3000:+" S1 6
check "$T/events.tsv" "chr1:10901:12000:+" direction other_to_gene   # coverage gap
check "$T/events.tsv" "chr1:10901:12000:+" te_id .
check "$T/events.tsv" "chr1:4501:5000:+" direction other_to_gene     # TE_U 2.9 kb upstream
check "$T/events.tsv" "chr1:4501:5000:+" te_id .
[ "$(grep -c . "$T/up.tsv")" = 2 ] || { echo "ERROR: expected exactly one te_upstream event"; cat "$T/up.tsv"; FAIL=1; }

exit $FAIL
