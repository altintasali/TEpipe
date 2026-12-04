#!/usr/bin/env bash
# Guard 86: the SJ screen names a TE just past a new last exon (te_downstream)
#
# Many te_terminated transcripts splice into a new last exon whose acceptor
# lies a few hundred bp upstream of a TE; the TE supplies the 3' end. The
# junction is gene_to_other (acceptor on no exon or TE), so the gene -> TE
# route never names that TE. chimera_splice_junctions_
# te_downstream.py names it when read coverage runs unbroken from the
# acceptor into the TE, and chimera_splice_junctions_counts.py --te-downstream
# types the junction te_terminated (direction gene_to_te_downstream), so it
# reaches te-gene-junctions and the counts matrix.
#
#   GENE1: exon 1 -> new exon at 2001, coverage runs into TE_D (2301-2600)  -> named
#   GENE2: exon 1 -> new exon at 11001, a coverage gap before TE_G         -> not named
#   GENE1: exon 2 -> new exon at 4001, no TE within 2 kb                    -> not named
#
# Run on its own:   .tests/guards/86_sj_te_downstream_names_the_te.sh
# Run all guards:   .tests/guards/run.sh
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
guard_init

printf 'chr1\t1000\t5200\tGENE1\t.\t+\nchr1\t10000\t13200\tGENE2\t.\t+\n' > "$T/genes.bed"
printf 'chr1\t1000\t1200\tGENE1\t.\t+\nchr1\t3000\t3200\tGENE1\t.\t+\nchr1\t10000\t10200\tGENE2\t.\t+\nchr1\t13000\t13200\tGENE2\t.\t+\n' > "$T/exons.bed"
printf 'chr1\t2300\t2600\tTE_D\t.\t-\tB2\tSINE\tB2_Mm1a\nchr1\t11300\t11600\tTE_G\t.\t+\tAlu\tSINE\tB1_Mm\n' > "$T/te.bed"
# SJ.out.tab: chrom, first/last intron base (1-based), strand (1 = +), motif,
# annotated, unique, multi, overhang
printf 'chr1\t1201\t2000\t1\t1\t0\t6\t0\t30\nchr1\t10201\t11000\t1\t1\t0\t6\t0\t30\nchr1\t3201\t4000\t1\t1\t0\t6\t0\t30\n' > "$T/S1_SJ.out.tab"

python3 workflow/scripts/classify_chimera_splice_junctions.py --sj "$T/S1_SJ.out.tab" \
    --genes "$T/genes.bed" --exons "$T/exons.bed" --te "$T/te.bed" --sample S1 \
    --require-canonical --out "$T/S1.tsv" > "$T/S1.log" 2>&1 \
  || { echo "ERROR: classifier failed"; cat "$T/S1.log"; exit 1; }

# a sorted, indexed BAM: 50 bp reads every 10 bp over the covered stretches
python3 - "$T/S1.bam" <<'PY' || { echo "ERROR: could not write the test BAM"; exit 1; }
import sys, pysam
out = sys.argv[1]
hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 20000}]}
spans = [(2000, 2650), (11000, 11100), (11400, 11650), (4000, 4300)]  # 0-based starts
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

python3 workflow/scripts/chimera_splice_junctions_te_downstream.py --tables "$T/S1.tsv" \
    --te-bed "$T/te.bed" --bams "$T/S1.bam" --max-distance 2000 --min-reads 5 \
    --min-te-exon-ratio 0.5 --min-gap-depth 1 --out "$T/down.tsv" > "$T/d.log" 2>&1 \
  || { echo "ERROR: chimera_splice_junctions_te_downstream.py failed"; cat "$T/d.log"; exit 1; }
python3 workflow/scripts/chimera_splice_junctions_counts.py --exons "$T/exons.bed" --tables "$T/S1.tsv" --sample-names S1 \
    --te-downstream "$T/down.tsv" --out-events "$T/events.tsv" --out-te-events "$T/te_events.tsv" \
    --out-counts "$T/counts.tsv" > "$T/c.log" 2>&1 \
  || { echo "ERROR: chimera_splice_junctions_counts.py failed"; cat "$T/c.log"; exit 1; }

col() {  # file event_id column -> value
  awk -F'\t' -v id="$2" -v name="$3" 'NR==1{for(i=1;i<=NF;i++) if($i==name) c=i; next} $1==id{print $c}' "$1"
}
check() {
  got=$(col "$1" "$2" "$3")
  [ "$got" = "$4" ] || { echo "ERROR: $(basename "$1") $2 $3: got '$got', expected '$4'"; FAIL=1; }
}
check "$T/S1.tsv" "chr1:1201:2000:+" direction gene_to_other
check "$T/te_events.tsv" "chr1:1201:2000:+" te_id TE_D
check "$T/te_events.tsv" "chr1:1201:2000:+" chimera_type te_terminated
check "$T/te_events.tsv" "chr1:1201:2000:+" direction gene_to_te_downstream
check "$T/te_events.tsv" "chr1:1201:2000:+" splice_site near_te
check "$T/te_events.tsv" "chr1:1201:2000:+" splice_site_distance_bp 300
check "$T/counts.tsv" "chr1:1201:2000:+" S1 6
check "$T/events.tsv" "chr1:10201:11000:+" direction gene_to_other   # coverage gap
check "$T/events.tsv" "chr1:10201:11000:+" te_id .
check "$T/events.tsv" "chr1:3201:4000:+" direction gene_to_other     # no TE within 2 kb
[ "$(grep -c . "$T/down.tsv")" = 2 ] || { echo "ERROR: expected exactly one te_downstream event"; cat "$T/down.tsv"; FAIL=1; }

exit $FAIL
