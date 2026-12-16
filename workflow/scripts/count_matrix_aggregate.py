#!/usr/bin/env python3
"""One count matrix for genes, gene-TE chimeras, TE-initiated transcripts
with no gene, and TE loci
(rules/count_matrix.smk): each sample's salmon NumReads summed per feature of
count_matrix_reference.py's targets.tsv. Every read is counted once, on a
gene, a chimera, a TE transcript or a TE locus, so the rows can go into one DESeq2/edgeR model
without a read being counted twice -- with one exception: a chimera model
that carries several shapes (an assembled transcript with, say, a retained
intron holding a TE and a TE 3' end) counts towards each of them
(n_shared_targets), so those rows are each right but not additive.

A chimera row is an isoform estimate: its model is mostly the gene's own
exons (novel_fraction), so its count moves with the gene as well as with the
chimera. --out-novel holds, for the same rows, only the fragments that touch
the model's new part (count_matrix_novel_reads.py); test that, or the
chimera against its gene, to ask whether the chimera itself changes.

Writes:
  --out       feature x sample estimated read counts (rounded to 3 decimals;
              round them for DESeq2/edgeR), every feature of the reference,
              in the order genes, chimeras (CHIM:<chimera_id>, one per
              chimera shape: gene:te:chimera_type:chimera_status
              [:replaces_exons|:keeps_exons], status novel, extended or
              antisense), TE transcripts (TETX:<te_id>), TE loci
  --out-novel chimera / TE-transcript feature x sample: fragments touching
              the row's new part only (integers; same row order). Includes
              fragments that only overlap a new stretch: pre-mRNA, the TE
              copy's own transcription, an annotated isoform's end
  --out-specific  the same rows: fragments with a read spliced across one of
              the row's new junctions, which only chimeras with that junction can produce
              (0 for a row with no new junction: see new_splices)
  --features  one row per matrix row, in the same order:
              feature, kind (gene | chimera | te_transcript | te),
              novel_bp and novel_fraction (chimera / TE-transcript rows:
              bases of the model off the gene's annotated exons, the most of
              any of the row's models, and that share of the model's length,
              averaged over its models; "." for other rows), gene_id
              (chimeras: the gene; genes: itself), gene_name, te
              (chimeras and TE transcripts: te_id; TE loci: the locus),
              te_subfamily, te_family, te_class, n_targets (GENCODE
              transcripts or chimera models summed), chimera_type (chimeras;
              te_initiated for TE transcripts), model_sources (how the
              row's models were built: assembly, assembly_intergenic,
              junction_te_to_gene, junction_gene_to_te, junction_exonized),
              n_shared_targets (of n_targets, how many also count towards
              another chimera row), antisense_overlap_frac (antisense
              rows: the highest share of a model's exonic bases on the
              gene's exons -- an unstranded library cannot tell those
              reads from the gene's; "." otherwise),
              and candidates.tsv.gz's chimera_status, replaces_gene_exons,
              splice_site, te_position, te_gene_distance_bp, te_orientation,
              te_bidirectional,
              te_mappability_bin, found_by, n_screens, shape_found_by and
              evidence_score for
              the row ("." where they do not apply).
              new_splices (chimera / TE-transcript rows with --parts: how
              many of the row's junctions no GENCODE transcript of the gene
              has; 0 = no chimera-specific read is possible).
              chimera_cluster (chimera / TE-transcript rows: CC000001, ...;
              rows linked by a shared model or a shared new junction, through
              chains, share an id: likely the same chimeric RNA, resting on
              the same reads, so count significant rows once per cluster).
              A separate table so the matrix stays numeric: join on feature.
  --out-shapes every candidates.tsv.gz shape (gene_id, te_id, chimera_type,
              chimera_status, replaces_gene_exons) with its matrix row
              (feature, "." for none), reason (count_matrix_reference.py
              shape_status.tsv: modelled or why not), mean_count and
              new_splices (the row's new junctions), mean_novel_reads
              (--out-novel, mean over samples) and
              mean_chimera_specific_reads (--out-specific, mean over samples;
              empty without a row or a new splice) and
              shares_model_with (the other CHIM: rows its models also count
              towards, ","-joined; "." none), junction_shared_with (the
              other rows with one of its new junctions: a read across it
              counts for each of them in --out-specific, while salmon gives
              it to one; ","-joined, "." none), chimera_cluster (as in
              --features), antisense_overlap_frac,
              model_locus (chr:start-end spanning its models, 1-based) and
              evidence_locus (spanning its own junctions and assembled
              transcripts, for every shape: the locus of shapes with no
              model).
              TE-initiated transcripts with no gene are rows too
              (gene_id "."; with te_subfamily, te_family, te_class, which
              the explorer cannot take from candidates.tsv.gz for them). For the candidates explorer.
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chimera_exon_context import chimera_id
from gz_io import open_write

CAND_COLS = ["chimera_status", "replaces_gene_exons", "splice_site", "te_position",
             "te_gene_distance_bp", "te_orientation", "te_bidirectional", "te_mappability_bin", "found_by",
             "n_screens", "shape_found_by", "evidence_score"]


def annotate(info, a):
    info = info.copy()
    te_name = info.te.where(info.kind == "te")
    parts = te_name.str.split(":", expand=True).reindex(columns=range(4))
    info["te_subfamily"], info["te_family"], info["te_class"] = parts[1], parts[2], parts[3]
    info["te"] = info.te.str.split(":").str[0]
    # TE-only transcripts: the TE's names from its locus row
    tx = info.kind == "te_transcript"
    if tx.any():
        loc = info[info.kind == "te"].set_index("te")
        for c in ("te_subfamily", "te_family", "te_class"):
            info.loc[tx, c] = info.te[tx].map(loc[c]).values
    info["gene_name"] = "."
    if a.gene_names:
        names = pd.read_csv(a.gene_names, sep="\t", dtype=str).set_index("gene_id").gene_name
        info["gene_name"] = info.gene_id.map(names)
    for c in ["chimera_type", "model_sources", "antisense_overlap_frac"] + CAND_COLS:
        info[c] = None
    chim = info.kind == "chimera"
    # CHIM:gene:te:chimera_type:chimera_status[:tail]
    info.loc[chim, "chimera_type"] = info.feature[chim].str.split(":").str[3]
    if chim.any() and a.candidates:
        cand = pd.read_csv(a.candidates, sep="\t", dtype=str, low_memory=False)
        cand.index = ["CHIM:" + chimera_id(*k) for k in zip(
            cand.gene_id, cand.te_id, cand.chimera_type, cand.chimera_status,
            cand.replaces_gene_exons)]
        rows = cand.reindex(info.feature[chim])
        for c in ["te_subfamily", "te_family", "te_class"] + CAND_COLS:
            if c in cand:
                info.loc[chim, c] = rows[c].values
    if a.models:
        m = pd.read_csv(a.models, sep="\t", dtype=str)
        status = m.chimera_status if "chimera_status" in m else pd.Series("novel", index=m.index)
        m["feature"] = ["TETX:" + t if g == "." else "CHIM:" + chimera_id(g, t, c, st, r)
                        for g, t, c, st, r in zip(m.gene_id, m.te_id, m.chimera_type,
                                                  status, m.replaces_gene_exons)]
        src = m.groupby("feature").source.agg(lambda v: ",".join(sorted(set(v))))
        has = chim | tx
        info.loc[has, "model_sources"] = info.feature[has].map(src).values
        if "antisense_overlap_frac" in m:
            frac = pd.to_numeric(m.antisense_overlap_frac, errors="coerce")
            info.loc[has, "antisense_overlap_frac"] = info.feature[has].map(
                frac.groupby(m.feature).max()).values
    if tx.any():
        info.loc[tx, "chimera_type"] = "te_initiated"
        info.loc[tx, "chimera_status"] = "novel"
    info["gene_name"] = info.gene_name.where(info.kind.isin(["gene", "chimera"]))
    info["novel_bp"] = info["novel_fraction"] = None
    if a.models:
        if "novel_bp" in m:
            bp = pd.to_numeric(m.novel_bp)
            frac = bp / pd.to_numeric(m.model_bp)
            info.loc[has, "novel_bp"] = info.feature[has].map(bp.groupby(m.feature).max()).values
            info.loc[has, "novel_fraction"] = info.feature[has].map(
                frac.groupby(m.feature).mean().round(3)).values
    cols = ["feature", "kind", "novel_bp", "novel_fraction", "gene_id", "gene_name", "te", "te_subfamily", "te_family", "te_class",
            "n_targets", "n_shared_targets", "chimera_type", "model_sources",
            "antisense_overlap_frac"] + CAND_COLS
    return info[cols].fillna(".")


def chimera_clusters(info, t2f, junction_shared):
    """Chimera and TE-transcript rows linked by a shared model (a target
    counted towards both) or a shared new junction, followed through chains,
    get one id (CC000001, ... in row order): rows that are likely the same
    chimeric RNA and rest on the same reads. A row with no link is a cluster
    of its own."""
    rows = list(info.feature[info.kind.isin(["chimera", "te_transcript"])])
    parent = {f: f for f in rows}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def join(x, y):
        if x in parent and y in parent:
            parent[find(x)] = find(y)

    ch = t2f[t2f.kind.isin(["chimera", "te_transcript"])]
    for fs in ch.groupby("target_id").feature.agg(list):
        for f in fs[1:]:
            join(fs[0], f)
    for f, others in junction_shared.items():
        for o in others:
            join(f, o)
    ids = {}
    for f in rows:
        ids.setdefault(find(f), f"CC{len(ids) + 1:06d}")
    return {f: ids[find(f)] for f in rows}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--targets", required=True, help="count_matrix_reference.py targets.tsv")
    ap.add_argument("--quant", nargs="+", required=True, help="salmon quant.sf, one per sample")
    ap.add_argument("--samples", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--features", required=True)
    ap.add_argument("--models", help="count_matrix_reference.py chimera_models.tsv")
    ap.add_argument("--candidates", help="results/chimera/candidates.tsv.gz")
    ap.add_argument("--gene-names", help="results/reference/gene_id_to_name.tsv.gz")
    ap.add_argument("--novel-reads", nargs="+",
                    help="count_matrix_novel_reads.py output, one per sample (--samples order)")
    ap.add_argument("--out-novel", help="fragments on the chimera rows' new parts")
    ap.add_argument("--out-specific", help="fragments spliced across the rows' new junctions")
    ap.add_argument("--parts", help="count_matrix_reference.py novel_parts.tsv (new junctions per model)")
    ap.add_argument("--shape-status", help="count_matrix_reference.py shape_status.tsv")
    ap.add_argument("--out-shapes", help="per candidate shape: matrix row, counts, reason")
    a = ap.parse_args()
    if len(a.quant) != len(a.samples):
        sys.exit("--quant and --samples differ in length")

    t2f = pd.read_csv(a.targets, sep="\t", dtype=str)
    # a target can map to several features (a chimera model carrying several
    # shapes): its reads count towards each
    t2f["shared"] = t2f.target_id.duplicated(keep=False)
    kind_of = t2f.drop_duplicates("target_id").set_index("target_id").kind
    order = {"gene": 0, "chimera": 1, "te_transcript": 2, "te": 3}
    info = t2f.groupby("feature", sort=False).agg(
        kind=("kind", "first"), n_targets=("target_id", "size"),
        n_shared_targets=("shared", "sum")).reset_index()
    info["gene_id"] = [f.split(":")[1] if k == "chimera" else (f if k == "gene" else ".")
                       for f, k in zip(info.feature, info.kind)]
    info["te"] = [f.split(":")[2] if k == "chimera" else (f.split(":", 1)[1] if k in ("te_transcript", "te")
                                                            else ".")
                  for f, k in zip(info.feature, info.kind)]
    info = info.sort_values("kind", key=lambda s: s.map(order), kind="stable")
    info = annotate(info, a)

    # new junctions per chimera / TE-transcript row (distinct, over its
    # models). A row with none (an extension, a retained intron) has no read
    # only it can produce: no chimera-specific count.
    n_new = {}
    # rows that have one of this row's new junctions: a read across it counts
    # for each of them in --out-specific (salmon gives it to one)
    junction_shared = {}
    if a.parts and a.models:
        pm = pd.read_csv(a.models, sep="\t", dtype=str)
        pm["feature"] = ["TETX:" + k[1] if k[0] == "." else "CHIM:" + chimera_id(*k) for k in zip(
            pm.gene_id, pm.te_id, pm.chimera_type, pm.chimera_status, pm.replaces_gene_exons)]
        parts = pd.read_csv(a.parts, sep="\t", dtype=str).set_index("model_id")
        pj, pc = parts.junctions, parts.chrom
        by_j = {}
        for f, mids in pm.groupby("feature").model_id:
            js = {(pc.get(mid), j) for mid in mids for j in str(pj.get(mid, ".")).split(",")
                  if j not in (".", "nan")}
            n_new[f] = len(js)
            for j in js:
                by_j.setdefault(j, set()).add(f)
        for fs in by_j.values():
            for f in fs:
                junction_shared.setdefault(f, set()).update(fs - {f})
        info["new_splices"] = info.feature.map(n_new).fillna(".").map(
            lambda v: v if v == "." else str(int(v)))
    info["chimera_cluster"] = info.feature.map(chimera_clusters(info, t2f, junction_shared)).fillna(".")
    nv = sp = None
    cols = {}
    by_kind = {}
    for s, q in zip(a.samples, a.quant):
        n = pd.read_csv(q, sep="\t", index_col=0, usecols=["Name", "NumReads"]).NumReads
        missing = n.index.difference(kind_of.index)
        if len(missing):
            sys.exit(f"{q}: {len(missing)} targets not in {a.targets} (e.g. {missing[0]})")
        cols[s] = t2f.target_id.map(n).fillna(0).groupby(t2f.feature.values).sum()
        by_kind[s] = n.groupby(kind_of.reindex(n.index).values).sum()
    m = pd.DataFrame(cols).reindex(info.feature).fillna(0).round(3)
    m.index.name = "feature"
    with open_write(a.out) as fh:
        m.to_csv(fh, sep="\t")
    if a.novel_reads:
        if len(a.novel_reads) != len(a.samples):
            sys.exit("--novel-reads and --samples differ in length")
        rows = info.feature[info.kind.isin(["chimera", "te_transcript"])]
        nr = {s: pd.read_csv(p, sep="\t", index_col=0) for s, p in zip(a.samples, a.novel_reads)}
        nv = pd.DataFrame({s: t.fragments for s, t in nr.items()}).reindex(rows).fillna(0).astype(int)
        nv.index.name = "feature"
        with open_write(a.out_novel) as fh:
            nv.to_csv(fh, sep="\t")
        sp = None
        if all("splice_fragments" in t for t in nr.values()):
            sp = pd.DataFrame({s: t.splice_fragments for s, t in nr.items()}).reindex(rows).fillna(0).astype(int)
            sp.index.name = "feature"
            if a.out_specific:
                with open_write(a.out_specific) as fh:
                    sp.to_csv(fh, sep="\t")
    with open_write(a.features) as fh:
        info.to_csv(fh, sep="\t", index=False)
    if a.shape_status and a.out_shapes:
        shp = pd.read_csv(a.shape_status, sep="\t", dtype=str, keep_default_na=False)
        # TE-initiated transcripts with no gene: a row each, gene_id "."
        tx = info[info.kind == "te_transcript"]
        shp = pd.concat([shp, pd.DataFrame({
            "gene_id": ".", "te_id": tx.te.values, "chimera_type": "te_initiated",
            "chimera_status": "novel", "replaces_gene_exons": ".",
            "feature": tx.feature.values, "reason": "modelled",
            "te_subfamily": tx.te_subfamily.values, "te_family": tx.te_family.values,
            "te_class": tx.te_class.values})], ignore_index=True)
        shp["mean_count"] = shp.feature.map(m.mean(axis=1).round(1))
        n_sp = shp.feature.map(n_new)
        shp["new_splices"] = [("." if pd.isna(v) else str(int(v))) for v in n_sp]
        shp["mean_novel_reads"] = shp.feature.map(nv.mean(axis=1).round(1)) if nv is not None else None
        shp["mean_chimera_specific_reads"] = (shp.feature.map(sp.mean(axis=1).round(1)).where(n_sp > 0)
                                              if sp is not None else None)
        shared = {}
        if a.models:
            mm = pd.read_csv(a.models, sep="\t", dtype=str)
            mm["feature"] = ["TETX:" + k[1] if k[0] == "." else "CHIM:" + chimera_id(*k) for k in zip(
                mm.gene_id, mm.te_id, mm.chimera_type, mm.chimera_status, mm.replaces_gene_exons)]
            if "chrom" in mm:
                # IGV locus spanning the row's models (1-based)
                g = mm.assign(start=pd.to_numeric(mm.start), end=pd.to_numeric(mm.end)).groupby("feature")
                span = g.chrom.first() + ":" + (g.start.min() + 1).astype(str) + "-" + g.end.max().astype(str)
                shp["model_locus"] = shp.feature.map(span)
            mm = mm[mm.gene_id != "."]
            by_model = mm.groupby("model_id").feature.agg(set)
            for fs in by_model[by_model.map(len) > 1]:
                for f in fs:
                    shared.setdefault(f, set()).update(fs - {f})
        shp["shares_model_with"] = [",".join(sorted(shared[f])) if f in shared else "."
                                    for f in shp.feature]
        shp["chimera_cluster"] = shp.feature.map(info.set_index("feature").chimera_cluster)
        shp["junction_shared_with"] = [",".join(sorted(junction_shared[f])) if junction_shared.get(f)
                                       else "." for f in shp.feature]
        shp["antisense_overlap_frac"] = shp.feature.map(
            info.set_index("feature").antisense_overlap_frac)
        if "model_locus" not in shp:
            shp["model_locus"] = None
        if "evidence_locus" not in shp:
            shp["evidence_locus"] = None
        shp = shp.fillna(".")
        with open_write(a.out_shapes) as fh:
            shp.to_csv(fh, sep="\t", index=False)
    # each read once (shared targets once), for the shares below
    tot = pd.DataFrame(by_kind).sum(axis=1)
    print(f"features: {info.kind.value_counts().to_dict()}")
    ct = info.chimera_type[info.kind.isin(["chimera", "te_transcript"])]
    if len(ct):
        print(f"chimera rows by type: {ct.value_counts().to_dict()}")
    print("share of counted reads:", (tot / tot.sum()).round(4).to_dict())


if __name__ == "__main__":
    main()
