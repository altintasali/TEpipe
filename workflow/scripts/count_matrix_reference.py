#!/usr/bin/env python3
"""Targets for the combined count matrix (rules/count_matrix.smk): every
GENCODE transcript, a transcript model for each novel gene-TE chimera call,
and every TE locus as a single-exon transcript. STAR projects each sample's
alignments onto these (--quantMode TranscriptomeSAM) and salmon assigns every
read to one of them, so a read is counted once: on a gene, a chimera or a TE
locus.

Chimera models are built from TEpipe's own outputs, for candidates.tsv.gz rows
that are new transcripts:
  novel      junction or assembly models
  extended   the assembled transcripts (a known gene whose first or last
             exon runs on into a TE; only the assembly sees these)
  antisense  te_initiated only, the assembled transcripts: a transcript
             starting in the TE and running opposite the gene (e.g. the
             other half of a bidirectional TE promoter); antisense_overlap_
             frac in chimera_models.tsv says how much of it lies on the
             gene's exons, where an unstranded library cannot tell the two
             apart
not annotated rows (the GENCODE transcript is already a target). A row is
kept when its junctions were seen in at least --min-samples samples
(cr_max_samples / sj_max_samples) or one of its assembled transcripts is
expressed (>= --min-tpm) in that many samples (--assembly-tpm) -- the same
test as the TE transcripts below; junctions alone left out every call only
the assembly makes (retained introns, extensions). A row is one chimera
shape (gene, TE, chimera_type, chimera_status, replaces_gene_exons), and
only that shape's own events make its models, so each shape is its own
matrix row (CHIM:<chimera_id>, chimera_exon_context.chimera_id):

  assembly   every assembled transcript the row lists
             (assembly_transcript_ids), exon chain from stringtie_merge.gtf.
  junctions  rows without an assembled transcript, from their novel
             splice-junction events (the near-TE routes gene_to_te_downstream
             and te_upstream_to_gene count as gene_to_te / te_to_gene, the
             TE exon then running from the splice site into the TE) and
             chimeric-read events (same chromosome, both sides
             on the gene's strand). In the gene's sense:
               te_to_gene  TE exon (from the donor back towards the TE copy's
                           start, at most --te-exon-max bp) + gene part from
                           the acceptor on
               gene_to_te  gene part up to the donor + TE exon from the
                           acceptor towards the TE copy's end
               te_exonized rows: a gene_to_te and a te_to_gene junction,
               TE acceptor before TE donor: gene part + TE exon + gene part
             Gene part: the exons of the longest GENCODE transcript with that
             splice site; else the longest one with an exon containing the
             site, that exon cut at the site; else (site in an intron)
             --site-exon bp from the site alone.

TE-initiated transcripts with no gene (the assembly screen's novel
te_initiated calls with no matched gene, with --assembly-transcripts): each
assembled transcript at >= --min-tpm (config
chimera.assembly.merge_min_expression, the floor the assembly already used)
in >= --min-samples samples (--assembly-tpm) is a target too, summed per TE
into a TETX:<te_id> row. te_only transcripts (unspliced, inside the TE) are
not: their reads already land on the TE locus row.

Writes, in --outdir:
  chimera_models.gtf   the models (gene_id = the gene; te_id, chimera_type,
                       replaces_gene_exons, model_source)
  chimera_models.tsv   model_id, gene_id ("." for TETX), te_id, chimera_type,
                       chimera_status, replaces_gene_exons, source, n_exons,
                       antisense_overlap_frac (antisense models: share of
                       the model's exonic bases on the gene's exons; "."
                       otherwise), model_bp (exonic length), novel_bp (of
                       it, bases off the gene's annotated exons), chrom,
                       start (0-based), end, strand, te_exon (the TE
                       exon's 1-based rank in transcript order: the one the
                       assembly screen typed, or the junction model's). One model
                       carrying several shapes (an
                       assembled transcript with a retained intron and a TE
                       3' end) is one target with a row per shape
  chimera_models.bed   the models as BED12 (0-based; name
                       <chimera_id or te_id>|<model_id>), one line per model
                       and the matrix row it counts towards, for IGV
  novel_parts.tsv      model_id, chrom, strand, segments, junctions: what of
                       each model is new -- exonic stretches off the gene's
                       annotated exons, and introns no GENCODE transcript of
                       the gene has (start-end, 0-based half-open, comma
                       list; "." none). count_matrix_novel_reads.py counts
                       the reads touching them
  shape_status.tsv     every candidates.tsv.gz shape (gene_id, te_id,
                       chimera_type, chimera_status, replaces_gene_exons):
                       feature (its CHIM: row, "." for none) and reason:
                       modelled, annotated (the GENCODE transcript counts
                       it), antisense_not_te_initiated,
                       no_assembled_transcript (extended / antisense rows
                       are modelled from assembled transcripts only),
                       below_min_samples, or no_model (its junctions do not
                       make a full exon chain, e.g. a te_exonized call with
                       only one of its two junctions); evidence_locus
                       (chr:start-end, 1-based, spanning the shape's own
                       junctions and assembled transcripts)
  targets.gtf          all targets, for STAR genomeGenerate --sjdbGTFfile
  targets.fa           their sequences, for salmon
  targets.tsv          target_id -> feature (row of the count matrix:
                       gene_id, CHIM:<chimera_id> or the TE locus as
                       TElocal names it, TETX:<te_id>), kind (gene |
                       chimera | te_transcript | te); a model carrying
                       several shapes has a row per shape, and its reads
                       count towards each
"""
import argparse
import os
import re
import sys
from collections import defaultdict

import pandas as pd
import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chimera_exon_context import chimera_id
from gz_io import open_read

# splice-junction directions that make a model, as the side the TE is on;
# the near-TE routes (chimera_splice_junctions_te_downstream.py) splice a few
# hundred bp from the TE, inside the same exon
SJ_DIRECTION = {"te_to_gene": "te_to_gene", "te_upstream_to_gene": "te_to_gene",
                "gene_to_te": "gene_to_te", "gene_to_te_downstream": "gene_to_te"}
ATTR = re.compile(r'(\S+) "([^"]*)"')
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def attrs(field):
    out = {}
    for k, v in ATTR.findall(field):
        out.setdefault(k, v)
    return out


def gtf_transcripts(path, keep=None):
    """{transcript_id: dict(gene_id, chrom, strand, exons)}, exons 0-based
    half-open and sorted; only ids in keep when given."""
    tx = {}
    with open_read(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            a = attrs(f[8])
            tid = a.get("transcript_id")
            if tid is None or (keep is not None and tid not in keep):
                continue
            t = tx.setdefault(tid, {"gene_id": a.get("gene_id", tid), "chrom": f[0], "strand": f[6], "exons": []})
            t["exons"].append((int(f[3]) - 1, int(f[4])))
    for t in tx.values():
        t["exons"].sort()
    return tx


def te_loci(path):
    """TE loci of the TEtranscripts rmsk GTF, named as TElocal names them
    (te_id:subfamily:family:class)."""
    with open_read(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            a = attrs(f[8])
            te = a["transcript_id"]
            yield {"chrom": f[0], "start": int(f[3]) - 1, "end": int(f[4]), "strand": f[6], "te_id": te,
                       "name": f"{te}:{a.get('gene_id', '')}:{a.get('family_id', '')}:{a.get('class_id', '')}"}


def write_gtf(fh, tid, gene_id, chrom, strand, exons, source, extra=""):
    fh.write(f'{chrom}\t{source}\ttranscript\t{exons[0][0] + 1}\t{exons[-1][1]}\t.\t{strand}\t.\t'
             f'gene_id "{gene_id}"; transcript_id "{tid}";{extra}\n')
    for s, e in exons:
        fh.write(f'{chrom}\t{source}\texon\t{s + 1}\t{e}\t.\t{strand}\t.\t'
                 f'gene_id "{gene_id}"; transcript_id "{tid}";{extra}\n')


def read_table(path):
    if not path or not os.path.exists(path):
        return None
    return pd.read_csv(path, sep="\t", low_memory=False, dtype=str)


def build_models(a, by_gene):
    """[(key, source, chrom, strand, exons)] for the modelled calls, key =
    (gene_id, te_id, chimera_type, chimera_status, replaces_gene_exons): one
    candidates.tsv.gz row, whose models are built only from its own
    junctions/transcripts. Also {key: reason} for every candidates row: why
    it gets no model (annotated, antisense_not_te_initiated,
    no_assembled_transcript, below_min_samples), or "candidate" when it
    passed these tests (main() then tells modelled from no_model)."""
    cand = pd.read_csv(a.candidates, sep="\t", low_memory=False, dtype=str)
    if "assembly_transcript_ids" not in cand:
        cand = cand.assign(assembly_transcript_ids=".")
    asm_lists = [ids.split(",") if isinstance(ids, str) and ids not in (".", "") else []
                 for ids in cand.assembly_transcript_ids]
    # extended and antisense rows are modelled from assembled transcripts only
    has_asm = pd.Series([bool(v) for v in asm_lists], index=cand.index)
    st = cand.chimera_status
    reason = pd.Series("candidate", index=cand.index)
    if a.min_samples > 1:
        cols = [c for c in ("cr_max_samples", "sj_max_samples") if c in cand]
        ms = (cand[cols].apply(pd.to_numeric, errors="coerce").fillna(0).max(axis=1)
              if cols else pd.Series(0, index=cand.index))
        n_expr = assembly_samples_expressed(a)
        asm_ms = pd.Series([max((n_expr.get(t, 0) for t in v), default=0) for v in asm_lists],
                           index=cand.index)
        reason[(ms < a.min_samples) & (asm_ms < a.min_samples)] = "below_min_samples"
    # the most basic reason wins: checked last, so written last
    reason[(st != "novel") & ~has_asm] = "no_assembled_transcript"
    reason[(st == "antisense") & (cand.chimera_type != "te_initiated")] = "antisense_not_te_initiated"
    reason[~st.isin(["novel", "extended", "antisense"])] = st[~st.isin(["novel", "extended", "antisense"])]
    why = dict(zip(zip(cand.gene_id, cand.te_id, cand.chimera_type, st,
                       cand.replaces_gene_exons), reason))
    keep = reason == "candidate"
    asm_lists = [v for v, k in zip(asm_lists, keep) if k]
    cand = cand[keep]
    keys = list(zip(cand.gene_id, cand.te_id, cand.chimera_type, cand.chimera_status,
                    cand.replaces_gene_exons))
    pairs = set(keys)
    print(f"calls in >= {a.min_samples} samples: {len(pairs)} "
          f"{cand.chimera_status.value_counts().to_dict()}")

    asm_ids = {k: v for k, v in zip(keys, asm_lists) if v}
    asm = {}
    if asm_ids and a.assembly_gtf:
        asm = gtf_transcripts(a.assembly_gtf, keep={i for v in asm_ids.values() for i in v})
    # which exon the assembly screen typed as the TE exon, per transcript and
    # shape (te_overlap_exon_rank, 1-based in transcript order)
    asm_rank = {}
    at = read_table(a.assembly_transcripts) if asm_ids else None
    if at is not None and "te_overlap_exon_rank" in at:
        for r in at.itertuples():
            asm_rank[(r.transcript_id, r.matched_gene_id, r.te_id, r.chimera_type, r.chimera_status,
                      r.replaces_gene_exons)] = r.te_overlap_exon_rank

    want_te = {k[1] for k in pairs}
    tes = {d["te_id"]: d for d in te_loci(a.te_gtf) if d["te_id"] in want_te}

    # junctions as (direction, chrom, strand, D, A): D = 1-based first intron
    # base after the donor exon, A = 1-based last intron base before the
    # acceptor exon, both in the gene's sense
    junc = defaultdict(list)
    ev = read_table(a.sj_events)
    if ev is not None:
        ev = ev[(ev.chimera_status == "novel") & ev.direction.isin(list(SJ_DIRECTION))]
        for r in ev.itertuples():
            k = (r.gene_id, r.te_id, r.chimera_type, "novel", r.replaces_gene_exons)
            if k in pairs:
                s, e = int(r.intron_start), int(r.intron_end)
                D, A = (s, e) if r.gene_strand == "+" else (e, s)
                junc[k].append((SJ_DIRECTION[r.direction], r.chrom, r.gene_strand, D, A))
    cr = read_table(a.cr_events)
    if cr is not None:
        for r in cr.itertuples():
            k = (r.gene_id, r.te_id, r.chimera_type, "novel", r.replaces_gene_exons)
            if k not in pairs or r.chimera_status != "novel" or r.direction not in ("te_to_gene", "gene_to_te"):
                continue
            if r.donor_chrom != r.acceptor_chrom or not (r.donor_strand == r.acceptor_strand == r.gene_strand):
                continue
            junc[k].append((r.direction, r.donor_chrom, r.gene_strand,
                            int(r.donor_breakpoint), int(r.acceptor_breakpoint)))

    def exlen(t):
        return sum(e - s for s, e in t["exons"])

    def gene_part(gene, strand, site, side):
        """side 'up': exons up to the donor whose intron starts at 1-based
        D=site; side 'down': exons from the acceptor whose intron ends at
        1-based A=site."""
        exact, cut = None, None
        for t in by_gene.get(gene, ()):
            ex = t["exons"]
            for k, (s, e) in enumerate(ex):
                # the exon edge that touches the intron
                if (side == "up") == (strand == "+"):
                    hit, inside = e == site - 1, s < site - 1 < e
                    part_exact, part_cut = ex[:k + 1], ex[:k] + [(s, site - 1)]
                else:
                    hit, inside = s == site, s < site < e
                    part_exact, part_cut = ex[k:], [(site, e)] + ex[k + 1:]
                if hit and (exact is None or exlen(t) > exact[0]):
                    exact = (exlen(t), part_exact)
                elif inside and (cut is None or exlen(t) > cut[0]):
                    cut = (exlen(t), part_cut)
        if exact:
            return exact[1]
        if cut:
            return cut[1]
        w = a.site_exon
        if (side == "up") == (strand == "+"):
            return [(max(0, site - 1 - w), site - 1)]
        return [(site, site + w)]

    def te_exon(T, strand, direction, D, A):
        """The exon from the splice site into the TE, at most --te-exon-max
        bp of TE (the site is in the TE, or a near-TE route's site short of
        it)."""
        cap = a.te_exon_max
        if direction == "te_to_gene":   # TE is the donor side
            if strand == "+":
                return (max(T["start"], min(D - 1, T["end"]) - cap), D - 1)
            return (D, min(T["end"], max(D, T["start"]) + cap))
        if strand == "+":
            return (A, min(T["end"], max(A, T["start"]) + cap))
        return (max(T["start"], min(A - 1, T["end"]) - cap), A - 1)

    def te_rank(ex, tx, strand):
        """The TE exon's 1-based rank in transcript order."""
        i = ex.index(tx)
        return i + 1 if strand == "+" else len(ex) - i

    def ok(ex):
        return all(s < e for s, e in ex) and all(e1 <= s2 for (_, e1), (s2, _) in zip(ex, ex[1:]))

    models = []
    for k in sorted(pairs):
        g, te, ctype, status, _ = k
        if k in asm_ids:
            for tid in asm_ids[k]:
                t = asm.get(tid)
                if t:
                    models.append((k, "assembly", t["chrom"], t["strand"], t["exons"],
                                   asm_rank.get((tid, *k), ".")))
            continue
        if status != "novel":
            continue
        T = tes.get(te)
        js = sorted(set(junc.get(k, [])))
        if not js or T is None:
            continue
        if ctype != "te_exonized":
            for direction, chrom, strand, D, A in js:
                tx = te_exon(T, strand, direction, D, A)
                if tx[1] - tx[0] < 20:
                    continue
                part = gene_part(g, strand, A, "down") if direction == "te_to_gene" else gene_part(g, strand, D, "up")
                ex = sorted(part + [tx])
                if ok(ex):
                    models.append((k, f"junction_{direction}", chrom, strand, ex, te_rank(ex, tx, strand)))
            continue
        for _, chrom, strand, D1, A1 in (j for j in js if j[0] == "gene_to_te"):
            for _, _, _, D2, A2 in (j for j in js if j[0] == "te_to_gene"):
                # TE exon from the TE acceptor (A1) to the TE donor (D2)
                tx = (A1, D2 - 1) if strand == "+" else (D2, A1 - 1)
                if tx[1] - tx[0] < 20:
                    continue
                ex = sorted(gene_part(g, strand, D1, "up") + [tx] + gene_part(g, strand, A2, "down"))
                if ok(ex):
                    models.append((k, "junction_exonized", chrom, strand, ex, te_rank(ex, tx, strand)))
    return pairs, models, why


def assembly_samples_expressed(a):
    """{transcript_id: number of samples with TPM >= --min-tpm} from
    --assembly-tpm; empty without it."""
    if not a.assembly_tpm:
        return {}
    tpm = pd.read_csv(a.assembly_tpm, sep="\t", index_col=0)
    return (tpm >= a.min_tpm).sum(axis=1).to_dict()


def antisense_overlap_frac(exons, gene_exons):
    """Share of the model's exonic bases that lie on the gene's exons
    (gene_exons: the gene's GENCODE exons, any transcript)."""
    merged = []
    for s, e in sorted(gene_exons):
        if merged and s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    total = sum(e - s for s, e in exons)
    over = sum(max(0, min(e, ge) - max(s, gs)) for s, e in exons for gs, ge in merged)
    return round(over / total, 3) if total else 0.0


def novel_parts(exons, gene_transcripts):
    """What of a model is new: (model_bp, segments, junctions). segments: its
    exonic stretches off every annotated exon of the gene (any GENCODE
    transcript); junctions: its introns that no GENCODE transcript of the
    gene has. No gene (TETX): all of it. Coordinates 0-based half-open; a
    junction is (last base of the upstream exon + 1, first base of the next)."""
    model_bp = sum(e - s for s, e in exons)
    ann = sorted(x for t in gene_transcripts for x in t["exons"])
    introns = {(a[1], b[0]) for t in gene_transcripts
               for a, b in zip(sorted(t["exons"]), sorted(t["exons"])[1:])}
    segs = []
    for s, e in exons:
        pos = s
        for a, b in ann:
            if b <= pos or a >= e:
                continue
            if a > pos:
                segs.append((pos, a))
            pos = max(pos, b)
            if pos >= e:
                break
        if pos < e:
            segs.append((pos, e))
    ex = sorted(exons)
    junctions = [(a[1], b[0]) for a, b in zip(ex, ex[1:]) if (a[1], b[0]) not in introns]
    return model_bp, segs, junctions


def te_transcripts(a):
    """[(".", te_id, "assembly_intergenic", chrom, strand, exons, te exon rank)] for the
    assembly screen's novel te_initiated transcripts with no gene, expressed in
    enough samples."""
    if not (a.assembly_transcripts and a.assembly_gtf):
        return []
    t = pd.read_csv(a.assembly_transcripts, sep="\t", dtype=str, low_memory=False)
    t = t[(t.chimera_type == "te_initiated") & (t.chimera_status == "novel")
          & (t.matched_gene_id == ".")]
    if a.assembly_tpm and len(t):
        n = assembly_samples_expressed(a)
        t = t[t.transcript_id.map(n).fillna(0) >= a.min_samples]
    asm = gtf_transcripts(a.assembly_gtf, keep=set(t.transcript_id))
    rank = t.te_overlap_exon_rank if "te_overlap_exon_rank" in t else pd.Series(".", index=t.index)
    out = [((".", te, "te_initiated", "novel", "."), "assembly_intergenic",
            asm[tid]["chrom"], asm[tid]["strand"], asm[tid]["exons"], rk)
           for tid, te, rk in zip(t.transcript_id, t.te_id, rank) if tid in asm]
    print(f"TE-initiated intergenic transcripts in >= {a.min_samples} samples: {len(out)}")
    return out


def evidence_spans(a):
    """{shape key: "chrom:start-end"} (1-based) spanning the shape's own
    evidence, for every shape the screens report: its splice-junction
    introns, its same-chromosome chimeric-read breakpoints and its assembled
    transcripts. A locus for shapes that get no model."""
    span = {}

    def add(k, chrom, lo, hi):
        c = span.get(k)
        if c is None:
            span[k] = [chrom, lo, hi]
        elif c[0] == chrom:
            c[1], c[2] = min(c[1], lo), max(c[2], hi)

    ev = read_table(a.sj_events)
    if ev is not None:
        for r in ev.itertuples():
            add((r.gene_id, r.te_id, r.chimera_type, r.chimera_status, r.replaces_gene_exons),
                r.chrom, int(r.intron_start), int(r.intron_end))
    cr = read_table(a.cr_events)
    if cr is not None:
        for r in cr.itertuples():
            if r.donor_chrom == r.acceptor_chrom:
                d, b = int(r.donor_breakpoint), int(r.acceptor_breakpoint)
                add((r.gene_id, r.te_id, r.chimera_type, r.chimera_status, r.replaces_gene_exons),
                    r.donor_chrom, min(d, b), max(d, b))
    tx = read_table(a.assembly_transcripts)
    if tx is not None:
        for r in tx.itertuples():
            add((r.matched_gene_id, r.te_id, r.chimera_type, r.chimera_status, r.replaces_gene_exons),
                r.chrom, int(r.transcript_start), int(r.transcript_end))
    return {k: f"{c}:{lo}-{hi}" for k, (c, lo, hi) in span.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--candidates", required=True, help="results/chimera/candidates.tsv.gz")
    ap.add_argument("--sj-events", help="splice_junctions/all_events.tsv.gz (screen off: omit)")
    ap.add_argument("--cr-events", help="chimeric_reads/all_events.tsv.gz")
    ap.add_argument("--assembly-gtf", help="assembly/stringtie_merge.gtf (screen off: omit)")
    ap.add_argument("--assembly-transcripts", help="assembly/transcripts.tsv.gz (screen off: omit)")
    ap.add_argument("--assembly-tpm", help="assembly/tpm_matrix.tsv.gz")
    ap.add_argument("--min-tpm", type=float, default=1.0)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--te-gtf", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--min-samples", type=int, default=2)
    ap.add_argument("--te-exon-max", type=int, default=1000)
    ap.add_argument("--site-exon", type=int, default=300)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    gencode = gtf_transcripts(a.gtf)
    by_gene = defaultdict(list)
    for t in gencode.values():
        by_gene[t["gene_id"]].append(t)
    pairs, models, why = build_models(a, by_gene)
    models += te_transcripts(a)

    fasta = a.fasta
    if not os.path.exists(fasta + ".fai"):
        # a shared reference directory may not be writable: index a link to
        # the FASTA next to the outputs instead
        fasta = f"{a.outdir}/genome.fa"
        if os.path.lexists(fasta):
            os.remove(fasta)
        os.symlink(os.path.abspath(a.fasta), fasta)
        pysam.faidx(fasta)
    fa = pysam.FastaFile(fasta)
    chroms = set(fa.references)
    t2f = []
    with open(f"{a.outdir}/targets.fa", "w") as out, open(f"{a.outdir}/targets.gtf", "w") as gtf, \
            open(f"{a.outdir}/chimera_models.gtf", "w") as mg, \
            open(f"{a.outdir}/chimera_models.bed", "w") as bed, \
            open(f"{a.outdir}/novel_parts.tsv", "w") as parts:
        parts.write("model_id\tchrom\tstrand\tsegments\tjunctions\n")

        def put(tid, feature, kind, chrom, strand, exons):
            seq = "".join(fa.fetch(chrom, s, e) for s, e in exons).upper()
            if strand == "-":
                seq = seq.translate(COMP)[::-1]
            write_gtf(gtf, tid, feature, chrom, strand, exons, source=kind)
            out.write(f">{tid}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + "\n")
            t2f.append((tid, feature, kind))

        for tid, t in gencode.items():
            if t["chrom"] in chroms:
                put(tid, t["gene_id"], "gene", t["chrom"], t["strand"], t["exons"])
        rows = []
        seen = {}
        done = set()
        n_models = 0
        for (g, te, ctype, status, replaces), src, chrom, strand, exons, te_exon in models:
            if chrom not in chroms:
                continue
            feature = f"TETX:{te}" if g == "." else "CHIM:" + chimera_id(
                g, te, ctype, status, replaces)
            frac = "."
            if status == "antisense":
                frac = antisense_overlap_frac(
                    exons, [x for t in by_gene.get(g, ()) for x in t["exons"]])
            key = (chrom, strand, tuple(exons))
            mid = seen.get(key)
            model_bp, segs, juncs = novel_parts(exons, by_gene.get(g, ()))
            novel_bp = sum(e - s for s, e in segs)
            if mid is None:
                n_models += 1
                mid = seen[key] = f"CHIM{n_models:06d}"
                write_gtf(mg, mid, g, chrom, strand, exons, source="tepipe_model",
                          extra=f' te_id "{te}"; chimera_type "{ctype}"; '
                                f'chimera_status "{status}"; '
                                f'replaces_gene_exons "{replaces}"; model_source "{src}";')
                put(mid, feature, "te_transcript" if g == "." else "chimera",
                    chrom, strand, exons)
                parts.write(f"{mid}\t{chrom}\t{strand}\t"
                            + (",".join(f"{x}-{y}" for x, y in segs) or ".") + "\t"
                            + (",".join(f"{x}-{y}" for x, y in juncs) or ".") + "\n")
            elif (mid, feature) in done:
                continue
            else:
                # the same model carries another shape too (an assembled
                # transcript with several TE-carrying exons): one target,
                # counted towards each shape
                t2f.append((mid, feature, "te_transcript" if g == "." else "chimera"))
            done.add((mid, feature))
            # BED12, one line per model and matrix row it counts towards
            bed.write(f"{chrom}\t{exons[0][0]}\t{exons[-1][1]}\t{feature.split(':', 1)[1]}|{mid}\t0\t"
                      f"{strand}\t{exons[0][0]}\t{exons[0][0]}\t0\t{len(exons)}\t"
                      + ",".join(str(e - s) for s, e in exons) + "\t"
                      + ",".join(str(s - exons[0][0]) for s, _ in exons) + "\n")
            rows.append((mid, g, te, ctype, status, replaces, src, len(exons), frac,
                         model_bp, novel_bp, chrom, exons[0][0], exons[-1][1], strand, te_exon))
        n_te = 0
        for d in te_loci(a.te_gtf):
            # 31 bp: salmon's default k-mer size; anything shorter cannot be
            # indexed and gets no reads anyway
            if d["chrom"] in chroms and d["end"] - d["start"] >= 31:
                put(f"TE:{d['te_id']}", f"TE:{d['name']}", "te", d["chrom"], d["strand"] if d["strand"] in "+-" else "+",
                    [(d["start"], d["end"])])
                n_te += 1
    m = pd.DataFrame(rows, columns=["model_id", "gene_id", "te_id", "chimera_type",
                                    "chimera_status", "replaces_gene_exons", "source",
                                    "n_exons", "antisense_overlap_frac", "model_bp", "novel_bp",
                                    "chrom", "start", "end", "strand", "te_exon"])
    m.to_csv(f"{a.outdir}/chimera_models.tsv", sep="\t", index=False)
    # every candidates.tsv.gz shape: its matrix row, or why it has none
    modelled = set(zip(m.gene_id, m.te_id, m.chimera_type, m.chimera_status, m.replaces_gene_exons))
    ev_span = evidence_spans(a)
    shp = pd.DataFrame([(*k, "CHIM:" + chimera_id(*k) if k in modelled else ".",
                         "modelled" if k in modelled else ("no_model" if r == "candidate" else r),
                         ev_span.get(k, "."))
                        for k, r in why.items()],
                       columns=["gene_id", "te_id", "chimera_type", "chimera_status",
                                "replaces_gene_exons", "feature", "reason", "evidence_locus"])
    shp.to_csv(f"{a.outdir}/shape_status.tsv", sep="\t", index=False)
    print("candidate shapes:", shp.reason.value_counts().to_dict())
    pd.DataFrame(t2f, columns=["target_id", "feature", "kind"]).to_csv(f"{a.outdir}/targets.tsv", sep="\t", index=False)
    print(f"chimera calls modelled: "
          f"{m[m.gene_id != '.'].groupby(['gene_id', 'te_id', 'chimera_type', 'chimera_status', 'replaces_gene_exons']).ngroups}"
          f" of {len(pairs)}; "
          f"models {n_models} ({m.model_id.duplicated().sum()} also counted for another shape); GENCODE transcripts {sum(k == 'gene' for _, _, k in t2f)}; TE loci {n_te}")
    if len(m):
        print(m.source.value_counts().to_string())


if __name__ == "__main__":
    main()
