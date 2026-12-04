#!/usr/bin/env bash
# Guard 85: per-copy TE mappability reaches the candidates
#
# Calls on repetitive TE copies are wrong more often -- mostly assembly-only
# calls on paralogous genes -- and nothing in candidates.tsv.gz said a copy was
# repetitive. chimera_te_mappability.py now measures it: the fraction of the
# copy's 50-mers STAR maps exactly once, with the run's own index (sequence
# read from the index's Genome file). STAR itself cannot run here, so this
# checks every step around it:
#   - kmers: sequence from a STAR Genome file (0-3 = ACGT, 4 = N, at each
#     chromosome's chrStart offset); 50-mers at step 10 plus the last one;
#     a copy shorter than k is one k-mer of its own length; te_ids gathered
#     from every table (comma lists too), unknown ones reported;
#   - score: NH:i:1 primary lines count, secondary / NH > 1 do not; bins
#     unique >= 0.8 > moderate >= 0.2 > repetitive;
#   - chimera_evidence.py adds te_mappability / te_mappability_bin ("." when
#     not given), and the Candidates table shows TE mappability.
#
# Run on its own:   .tests/guards/85_te_mappability_reaches_candidates.sh
# Run all guards:   .tests/guards/run.sh
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
guard_init

# A two-chromosome STAR "index": chrA (120 bp) at offset 0, chrB (30 bp) at
# offset 256 (STAR pads chromosomes to a bin boundary with byte 5).
python3 - "$T" <<'PY'
import os, random, sys
T = sys.argv[1]
random.seed(3)
os.makedirs(f"{T}/idx")
A = "".join(random.choice("ACGT") for _ in range(120))
B = "ACGTN" * 6
code = {c: i for i, c in enumerate("ACGTN")}
g = bytearray([5] * 300)
g[0:120] = bytes(code[c] for c in A)
g[256:286] = bytes(code[c] for c in B)
open(f"{T}/idx/Genome", "wb").write(bytes(g))
open(f"{T}/idx/chrName.txt", "w").write("chrA\nchrB\n")
open(f"{T}/idx/chrStart.txt", "w").write("0\n256\n512\n")
open(f"{T}/idx/chrLength.txt", "w").write("120\n30\n")
open(f"{T}/A.txt", "w").write(A)
open(f"{T}/B.txt", "w").write(B)
PY
# te.bed: TE_L 0-115 on chrA (k-mers at 0,10,...,60 plus the last at 65),
# TE_S 2-22 on chrB (shorter than k), TE_X not called by any table.
printf 'chrA\t0\t115\tTE_L\t.\t+\tERVL\tLTR\tMT2_Mm\nchrB\t2\t22\tTE_S\t.\t-\tAlu\tSINE\tB1_Mm\nchrA\t0\t60\tTE_X\t.\t+\tAlu\tSINE\tB1_Mm\n' > "$T/te.bed"
printf 'gene_id\tte_id\nG1\tTE_L\n' | gzip -c > "$T/cr.tsv.gz"
printf 'transcript_id\tte_id\nT1\tTE_S,TE_GONE\n' | gzip -c > "$T/asm.tsv.gz"

if ! python3 workflow/scripts/chimera_te_mappability.py kmers --tables "$T/cr.tsv.gz" "$T/asm.tsv.gz" \
      --te "$T/te.bed" --star-index "$T/idx" --fasta-out "$T/k.fa" --regions-out "$T/reg.tsv" \
      > "$T/k.log" 2>&1; then
  echo "ERROR: kmers failed"; cat "$T/k.log"; exit 1
fi
grep -q "1 te_id(s) not in te.bed" "$T/k.log" \
  || { echo "ERROR: kmers must report te_ids missing from te.bed"; cat "$T/k.log"; FAIL=1; }

# SAM: TE_L k-mers 0-5 unique, 6 on 3 loci (NH:i:3), 7 has a secondary line
# only; TE_S's single k-mer unique.
{
  printf '@HD\tVN:1.4\n'
  for i in 0 1 2 3 4 5; do printf 'TE_L|%s\t0\tchrA\t1\t255\t50M\t*\t0\t0\t*\t*\tNH:i:1\n' $i; done
  printf 'TE_L|6\t0\tchrA\t1\t3\t50M\t*\t0\t0\t*\t*\tNH:i:3\n'
  printf 'TE_L|7\t256\tchrA\t1\t255\t50M\t*\t0\t0\t*\t*\tNH:i:1\n'
  printf 'TE_S|0\t16\tchrB\t3\t255\t20M\t*\t0\t0\t*\t*\tNH:i:1\n'
} > "$T/a.sam"
if ! python3 workflow/scripts/chimera_te_mappability.py score --regions "$T/reg.tsv" --sam "$T/a.sam" \
      --out "$T/map.tsv.gz" > "$T/s.log" 2>&1; then
  echo "ERROR: score failed"; cat "$T/s.log"; exit 1
fi

# evidence + table: G1/TE_L has a CR call; G2/TE_Z has no mappability row
printf 'event_id\tgene_id\tte_id\tchimera_type\tchimera_status\treplaces_gene_exons\tn_samples\ttotal_reads\nc1\tG1\tTE_L\tte_initiated\tnovel\tno\t1\t2\nc2\tG2\tTE_Z\tte_initiated\tnovel\tno\t1\t2\n' \
  | gzip -c > "$T/cr_calls.tsv.gz"
python3 workflow/scripts/chimera_evidence.py --junction "$T/cr_calls.tsv.gz" \
    --te-mappability "$T/map.tsv.gz" --out "$T/cand.tsv.gz" > "$T/ev.log" 2>&1 \
  || { echo "ERROR: chimera_evidence.py failed"; cat "$T/ev.log"; exit 1; }
python3 workflow/scripts/chimera_evidence.py --junction "$T/cr_calls.tsv.gz" \
    --out "$T/cand_off.tsv.gz" > "$T/ev2.log" 2>&1 \
  || { echo "ERROR: chimera_evidence.py without --te-mappability failed"; cat "$T/ev2.log"; exit 1; }
python3 workflow/scripts/chimera_candidates_table_mqc.py --evidence "$T/cand.tsv.gz" \
    --out "$T/table.json" > "$T/tbl.log" 2>&1 \
  || { echo "ERROR: chimera_candidates_table_mqc.py failed"; cat "$T/tbl.log"; exit 1; }

python3 - "$T" <<'PY' || FAIL=1
import csv, gzip, json, sys
T = sys.argv[1]
ok = True
def check(c, m):
    global ok
    if not c:
        print("ERROR:", m); ok = False
def rows(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

A, B = open(f"{T}/A.txt").read(), open(f"{T}/B.txt").read()
fa = open(f"{T}/k.fa").read().split()
seqs = dict(zip([h[1:] for h in fa[0::2]], fa[1::2]))
starts = [0, 10, 20, 30, 40, 50, 60, 65]
check([k for k in seqs if k.startswith("TE_L|")] == [f"TE_L|{i}" for i in range(8)],
      f"TE_L (115 bp) -> 50-mers at {starts}; got {list(seqs)}")
check(all(seqs.get(f"TE_L|{i}") == A[s:s + 50] for i, s in enumerate(starts)),
      "k-mer sequence must come from the Genome file at chrStart + position")
check(seqs.get("TE_S|0") == B[2:22],
      f"TE_S (20 bp, chrB at offset 256, N = byte 4) -> one 20-mer {B[2:22]}; got {seqs.get('TE_S|0')}")
check(not any(k.startswith("TE_X|") for k in seqs), "a copy no table names must not be measured")

m = {r["te_id"]: r for r in rows(f"{T}/map.tsv.gz")}
check((m["TE_L"]["n_kmers"], m["TE_L"]["n_unique"], m["TE_L"]["te_mappability"],
       m["TE_L"]["te_mappability_bin"]) == ("8", "6", "0.750", "moderate"),
      f"TE_L: 6 of 8 unique (NH:i:3 and a secondary line do not count) -> 0.750 moderate; got {m['TE_L']}")
check((m["TE_S"]["te_mappability"], m["TE_S"]["te_mappability_bin"]) == ("1.000", "unique"),
      f"TE_S: 1 of 1 -> unique; got {m['TE_S']}")

c = {(r["gene_id"], r["te_id"]): r for r in rows(f"{T}/cand.tsv.gz")}
g1, g2 = c.get(("G1", "TE_L"), {}), c.get(("G2", "TE_Z"), {})
check((g1.get("te_mappability"), g1.get("te_mappability_bin")) == ("0.750", "moderate"),
      f"candidates must carry the copy's mappability; got {g1.get('te_mappability')!r}/{g1.get('te_mappability_bin')!r}")
check((g2.get("te_mappability"), g2.get("te_mappability_bin")) == (".", "."),
      f"a copy without a measurement -> '.'; got {g2.get('te_mappability')!r}")
off = rows(f"{T}/cand_off.tsv.gz")
check(all(r["te_mappability"] == "." for r in off), "without --te-mappability the columns are '.'")

d = json.load(open(f"{T}/table.json"))
check(d["data"].get("G1 | TE_L | initiated", {}).get("TE mappability") == 0.75,
      f"Candidates table must show TE mappability; got {d['data'].get('G1 | TE_L')}")
check("TE mappability" not in d["data"].get("G2 | TE_Z | initiated", {}),
      "no measurement -> blank cell, not 0")
sys.exit(0 if ok else 1)
PY

exit $FAIL
