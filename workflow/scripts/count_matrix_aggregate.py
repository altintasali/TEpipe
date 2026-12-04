#!/usr/bin/env python3
"""One count matrix for genes, gene-TE chimeras, TE-initiated transcripts
with no gene, and TE loci
(rules/count_matrix.smk): each sample's salmon NumReads summed per feature of
count_matrix_reference.py's targets.tsv. Every read is counted once, on a
gene, a chimera, a TE transcript or a TE locus, so the rows can go into one DESeq2/edgeR model
without a read being counted twice.

Writes:
  --out       feature x sample estimated read counts (rounded to 3 decimals;
              round them for DESeq2/edgeR), every feature of the reference,
              in the order genes, chimeras (CHIM:<gene_id>:<te_id>), TE
              transcripts (TETX:<te_id>), TE loci
  --features  one row per matrix row, in the same order:
              feature, kind (gene | chimera | te_transcript | te), gene_id (chimeras: the
              gene; genes: itself), gene_name, te (chimeras: te_id; TE loci:
              the locus), te_subfamily, te_family, te_class, n_targets
              (GENCODE transcripts or chimera models summed), and for chimera
              rows (TE transcripts: te_initiated_intergenic; TE loci and genes: "."):
                chimera_type   what the row's reads were counted on: the type
                               of its model(s) -- a junction model's direction
                               (te_initiated: TE exon spliced into the gene;
                               te_terminated: gene spliced into the TE;
                               te_exonized: TE exon between two gene exons),
                               an assembled transcript's assembly type (if it
                               has no te_* type, its annotated_* label: the TE
                               sits inside an annotated exon of that model)
                screen_types   every novel type the screens gave the pair
                model_sources  how the model(s) were built (assembly,
                               junction_te_to_gene, junction_gene_to_te,
                               junction_exonized)
              plus candidates.tsv.gz's te_position, te_gene_distance_bp,
              te_orientation, te_mappability_bin, found_by, n_screens,
              chimera_status and evidence_score for the pair.
              A separate table so the matrix stays numeric: join on feature.
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gz_io import open_write  # noqa: E402


# a junction model's direction -> the chimera type it represents
SOURCE_TYPE = {"junction_te_to_gene": "te_initiated", "junction_gene_to_te": "te_terminated",
               "junction_exonized": "te_exonized"}
CAND_COLS = ["te_position", "te_gene_distance_bp", "te_orientation", "te_mappability_bin",
             "found_by", "n_screens", "chimera_status", "evidence_score"]


def novel_types(*vals):
    """Comma-joined, sorted novel types (te_*) found in the given type
    lists; annotated_* labels describe known structure, not the chimera."""
    out = set()
    for v in vals:
        if isinstance(v, str):
            out.update(t for t in v.split(",") if t.startswith("te_"))
    return ",".join(sorted(out)) or "."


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
    for c in ["chimera_type", "screen_types", "model_sources"] + CAND_COLS:
        info[c] = None
    chim = info.kind == "chimera"
    if chim.any() and a.candidates:
        cand = pd.read_csv(a.candidates, sep="\t", dtype=str, low_memory=False)
        cand.index = "CHIM:" + cand.gene_id + ":" + cand.te_id
        cand = cand[~cand.index.duplicated()]
        tcols = [c for c in ("cr_chimera_types", "sj_chimera_types", "assembly_chimera_types") if c in cand]
        rows = cand.reindex(info.feature[chim])
        info.loc[chim, "screen_types"] = [novel_types(*r) for r in rows[tcols].itertuples(index=False)]
        for c in ["te_subfamily", "te_family", "te_class"] + CAND_COLS:
            if c in cand:
                info.loc[chim, c] = rows[c].values
        if a.models:
            m = pd.read_csv(a.models, sep="\t", dtype=str)
            m["feature"] = "CHIM:" + m.gene_id + ":" + m.te_id
            asm = rows.get("assembly_chimera_types", pd.Series(index=rows.index, dtype=object))
            # an assembled model with no novel type (the TE inside an annotated
            # exon) keeps the assembly's own label: the row counts that
            m["type"] = [SOURCE_TYPE.get(s) or (novel_types(asm.get(f)) if novel_types(asm.get(f)) != "."
                                                else asm.get(f) if isinstance(asm.get(f), str) else ".")
                         for s, f in zip(m.source, m.feature)]
            g = m.groupby("feature")
            info.loc[chim, "chimera_type"] = info.feature[chim].map(
                g.type.agg(lambda v: ",".join(sorted({t for x in v for t in x.split(",")} - {"."})) or ".")).values
            info.loc[chim, "model_sources"] = info.feature[chim].map(
                g.source.agg(lambda v: ",".join(sorted(set(v))))).values
    if tx.any():
        info.loc[tx, "chimera_type"] = "te_initiated_intergenic"
        info.loc[tx, "model_sources"] = "assembly_intergenic"
    info["gene_name"] = info.gene_name.where(info.kind.isin(["gene", "chimera"]))
    cols = ["feature", "kind", "gene_id", "gene_name", "te", "te_subfamily", "te_family", "te_class",
            "n_targets", "chimera_type", "screen_types", "model_sources"] + CAND_COLS
    return info[cols].fillna(".")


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
    a = ap.parse_args()
    if len(a.quant) != len(a.samples):
        sys.exit("--quant and --samples differ in length")

    t2f = pd.read_csv(a.targets, sep="\t", dtype=str)
    feat = t2f.set_index("target_id").feature
    order = {"gene": 0, "chimera": 1, "te_transcript": 2, "te": 3}
    info = t2f.groupby("feature", sort=False).agg(kind=("kind", "first"), n_targets=("target_id", "size")).reset_index()
    info["gene_id"] = [f.split(":")[1] if k == "chimera" else (f if k == "gene" else ".")
                       for f, k in zip(info.feature, info.kind)]
    info["te"] = [f.split(":", 2)[2] if k == "chimera" else (f.split(":", 1)[1] if k == "te_transcript"
                                                            else (f if k == "te" else "."))
                  for f, k in zip(info.feature, info.kind)]
    info = info.sort_values("kind", key=lambda s: s.map(order), kind="stable")
    info = annotate(info, a)

    cols = {}
    for s, q in zip(a.samples, a.quant):
        n = pd.read_csv(q, sep="\t", index_col=0, usecols=["Name", "NumReads"]).NumReads
        missing = n.index.difference(feat.index)
        if len(missing):
            sys.exit(f"{q}: {len(missing)} targets not in {a.targets} (e.g. {missing[0]})")
        cols[s] = n.groupby(feat.reindex(n.index).values).sum()
    m = pd.DataFrame(cols).reindex(info.feature).fillna(0).round(3)
    m.index.name = "feature"
    with open_write(a.out) as fh:
        m.to_csv(fh, sep="\t")
    with open_write(a.features) as fh:
        info.to_csv(fh, sep="\t", index=False)
    tot = m.sum(axis=1).groupby(info.set_index("feature").kind).sum()
    print(f"features: {info.kind.value_counts().to_dict()}")
    ct = info.chimera_type[info.kind.isin(["chimera", "te_transcript"])]
    if len(ct):
        print(f"chimera rows by type: {ct.value_counts().to_dict()}")
    print("share of counted reads:", (tot / tot.sum()).round(4).to_dict())


if __name__ == "__main__":
    main()
