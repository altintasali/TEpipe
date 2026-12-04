#!/usr/bin/env python3
"""One count matrix for genes, gene-TE chimeras and TE loci
(rules/count_matrix.smk): each sample's salmon NumReads summed per feature of
count_matrix_reference.py's targets.tsv. Every read is counted once, on a
gene, a chimera or a TE locus, so the rows can go into one DESeq2/edgeR model
without a read being counted twice.

Writes:
  --out       feature x sample estimated read counts (rounded to 3 decimals;
              round them for DESeq2/edgeR), every feature of the reference,
              in the order genes, chimeras, TE loci
  --features  feature, kind (gene | chimera | te), gene_id (chimeras: the
              gene; genes: itself), te (chimeras: te_id; TE loci: the locus),
              n_targets (GENCODE transcripts or chimera models summed)
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gz_io import open_write  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--targets", required=True, help="count_matrix_reference.py targets.tsv")
    ap.add_argument("--quant", nargs="+", required=True, help="salmon quant.sf, one per sample")
    ap.add_argument("--samples", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--features", required=True)
    a = ap.parse_args()
    if len(a.quant) != len(a.samples):
        sys.exit("--quant and --samples differ in length")

    t2f = pd.read_csv(a.targets, sep="\t", dtype=str)
    feat = t2f.set_index("target_id").feature
    order = {"gene": 0, "chimera": 1, "te": 2}
    info = t2f.groupby("feature", sort=False).agg(kind=("kind", "first"), n_targets=("target_id", "size")).reset_index()
    info["gene_id"] = [f.split(":")[1] if k == "chimera" else (f if k == "gene" else ".")
                       for f, k in zip(info.feature, info.kind)]
    info["te"] = [f.split(":", 2)[2] if k == "chimera" else (f if k == "te" else ".")
                  for f, k in zip(info.feature, info.kind)]
    info = info.sort_values("kind", key=lambda s: s.map(order), kind="stable")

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
        info[["feature", "kind", "gene_id", "te", "n_targets"]].to_csv(fh, sep="\t", index=False)
    tot = m.sum(axis=1).groupby(info.set_index("feature").kind).sum()
    print(f"features: {info.kind.value_counts().to_dict()}")
    print("share of counted reads:", (tot / tot.sum()).round(4).to_dict())


if __name__ == "__main__":
    main()
