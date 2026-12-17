#!/usr/bin/env python3
"""Structure-glyph data for the candidates explorer
(chimera_candidates_explorer.R): one JSON the page draws each count-matrix
row's sketch from, in the browser, only for the rows on screen. Written
gzipped and base64-encoded (--out), which the page unpacks with the
browser's own DecompressionStream; --out-json writes it plain as well.

  f         the matrix rows (CHIM:/TETX: features); rows[i] is f[i]'s:
  rows      [origin (1-based), the first three models' exons (relative to
            the origin), how many models, its TE copy (start, end, strand;
            relative), its new junctions (intron first-last base, as in
            new_junctions; relative), the gene exons it replaces (indices
            into its gene's exon list, as in replaced_exons)]
  genes     per gene of those rows: [strand, origin, its exons from
            exons.bed -- every transcript's, distinct, relative]
  clusters  per chimera_cluster with more than one row: [rows, pairs of
            rows that share a new junction or a model in all, up to 12 such
            pairs as [row index, row index, shared junctions (indices into
            the first row's), shared models]]

Coordinates are 1-based inclusive. Inputs are count_matrix_aggregate.py's
candidate_shapes.tsv.gz (feature, chimera_cluster, new_junctions,
replaced_exons) and count_matrix_reference.py's targets.tsv and
chimera_models.gtf, with the reference's exons.bed, genes.bed and te.bed.
"""
import argparse
import base64
import csv
import gzip
import json
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gz_io import open_read  # noqa: E402

MAX_MODELS = 3
MAX_LINKS = 12


def spans(text):
    """[(start, end)] from "chrom:start-end[:strand],..." (".", "none": [])."""
    out = []
    for k in (text or ".").split(","):
        m = re.match(r"^[^:]+:(\d+)-(\d+)", k)
        if m:
            out.append((int(m.group(1)), int(m.group(2))))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--shapes", required=True)
    ap.add_argument("--targets", required=True)
    ap.add_argument("--model-gtf", required=True)
    ap.add_argument("--exons", required=True)
    ap.add_argument("--genes-bed", required=True)
    ap.add_argument("--te-bed", required=True)
    ap.add_argument("--out", required=True, help="gzipped, base64-encoded JSON")
    ap.add_argument("--out-json", help="the same JSON, plain")
    a = ap.parse_args()

    with open_read(a.shapes) as fh:
        shp = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("feature", ".") != "."]
    feats = {r["feature"]: r for r in shp}
    genes = {r["gene_id"] for r in shp if r["gene_id"] != "."}
    tes = {r["te_id"] for r in shp}

    f2t = defaultdict(set)
    t2f = defaultdict(set)
    with open(a.targets) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["feature"] in feats:
                f2t[r["feature"]].add(r["target_id"])
                t2f[r["target_id"]].add(r["feature"])
    models = set().union(*f2t.values()) if f2t else set()
    mex = defaultdict(list)
    with open_read(a.model_gtf) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) > 8 and f[2] == "exon":
                m = re.search(r'transcript_id "([^"]+)"', f[8])
                if m and m.group(1) in models:
                    mex[m.group(1)].append((int(f[3]), int(f[4])))

    gstrand, gex = {}, defaultdict(set)
    with open(a.genes_bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 6 and f[3] in genes:
                gstrand[f[3]] = f[5]
    with open(a.exons) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4 and f[3] in genes:
                gex[f[3]].add((int(f[1]) + 1, int(f[2])))
    te = {}
    with open(a.te_bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 6 and f[3] in tes:
                te[f[3]] = (int(f[1]) + 1, int(f[2]), f[5])

    gout, gidx = {}, {}
    for g in genes:
        ex = sorted(gex.get(g, ()))
        if ex:
            o = ex[0][0]
            gout[g] = [gstrand.get(g, "."), o, [[s - o, e - o] for s, e in ex]]
            gidx[g] = {se: i for i, se in enumerate(ex)}

    names, rows = [], []
    for feat in sorted(feats):
        r = feats[feat]
        ms = sorted(m for m in f2t.get(feat, ()) if m in mex)
        exs = [sorted(mex[m]) for m in ms]
        t = te.get(r["te_id"])
        pts = [p for ex in exs for se in ex for p in se] + ([t[0], t[1]] if t else [])
        if not pts:
            continue
        o = min(pts)
        gi = gidx.get(r["gene_id"], {})
        names.append(feat)
        rows.append([
            o,
            [[[s - o, e - o] for s, e in ex] for ex in exs[:MAX_MODELS]],
            len(exs),
            [t[0] - o, t[1] - o, t[2]] if t else None,
            [[s - o, e - o] for s, e in spans(r.get("new_junctions"))],
            [gi[se] for se in spans(r.get("replaced_exons")) if se in gi],
        ])
    index = {f: i for i, f in enumerate(names)}

    by_c = defaultdict(list)
    for feat in names:
        c = feats[feat].get("chimera_cluster", ".")
        if c != ".":
            by_c[c].append(feat)
    clusters = {}
    for c, fs in by_c.items():
        if len(fs) < 2:
            continue
        links = []
        for i, x in enumerate(fs):
            jx = [k for k in feats[x].get("new_junctions", ".").split(",") if k not in (".", "")]
            for y in fs[i + 1:]:
                jy = set(feats[y].get("new_junctions", ".").split(","))
                sj = [n for n, k in enumerate(jx) if k in jy]
                sm = sorted(f2t.get(x, set()) & f2t.get(y, set()))
                if sj or sm:
                    links.append([index[x], index[y], sj, sm])
        clusters[c] = [len(fs), len(links), links[:MAX_LINKS]]

    text = json.dumps({"f": names, "rows": rows, "genes": gout, "clusters": clusters},
                      separators=(",", ":"))
    if a.out_json:
        with open(a.out_json, "w") as fh:
            fh.write(text)
    with open(a.out, "w") as fh:
        fh.write(base64.b64encode(gzip.compress(text.encode(), mtime=0)).decode())
    print(f"glyphs: {len(rows)} rows, {len(gout)} genes, {len(clusters)} multi-row clusters; "
          f"{len(text):,} bytes of JSON, {os.path.getsize(a.out):,} embedded")


if __name__ == "__main__":
    main()
