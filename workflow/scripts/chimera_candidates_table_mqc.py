#!/usr/bin/env python3
"""The report's gene-TE candidate list, as a table the reader sorts.

This is the entry point users actually want: a look at the candidates without
opening a TSV. It opens sorted by Score, candidates.tsv.gz's evidence_score
(log2(reads + 1) + log2(samples + 1) / 2, plus the assembly term; see
chimera_evidence.py) -- the same order as the file. Score ranks a pair's own
evidence; it is not a verdict, and no tier or cutoff is drawn on it. Every
signal is still its own column, and MultiQC's native table (plot_type:
"table") re-sorts on any of them.

The individual flags stay unweighted: the pipeline has had a four-tier
confidence ladder and three per-screen top-N tables removed for weighting
flags nobody had validated. Score uses none of those flags.

Columns are grouped by screen and coloured accordingly (CR = blue, SJ =
green, Assembly = orange, Support = purple) so the blocks are visible at a
glance; Gene and TE insertion are still their own columns (so the reader can
sort/filter on either alone) but hidden by default since both already
appear in the row key.

Row selection: a real cohort produces tens of thousands of pairs and MultiQC
embeds table data in the HTML, so this shows the --max-rows pairs with the
highest Score (ties by gene, then TE). The full catalogue is
candidates.tsv.gz and the candidates explorer, and the section says so.
"""
import argparse
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gz_io import open_read, open_write

PARENT_ID = "chimera"
PARENT_NAME = "Chimera"

# (column in candidates.tsv.gz, header, description, kind)
# kind: "int" -> numeric, right-aligned; "yesno" -> rendered as a yes/no
# string; "intna" / "fracna" -> integer / 0-1 fraction, left blank when the
# value is "." (not measured). "replicated" and "types" are synthetic --
# not candidates.tsv.gz fields, derived in the loop below.
#
# Grouped by block, and within a block always motif -> samples -> reads, so
# the three screens read the same way left to right: Pair, TE vs gene,
# Overview (cross-screen), then one block per screen (CR / SJ / Assembly), then
# Support (cross-cutting corroboration). The CR / SJ / Assembly header
# prefixes deliberately match found_by's own tokens (cr / sj / assembly) --
# see that column's description.
COLUMNS = [
    # Gene and TE get their own columns, not just the row key: the key is one
    # string, so without these you cannot sort by gene, and a reader scanning
    # for a specific gene has nothing to sort on. Hidden by default (see
    # HIDDEN_HEADERS below) since both already appear in the row key -- kept
    # as real columns, not dropped, so sort/filter-by-gene still works.
    ("gene_label", "Gene",
     "Gene symbol where the reference GTF provides one, otherwise the "
     "gene_id. Hidden by default -- already shown in the row key; use this "
     "column to sort or filter on gene alone.", "str"),
    ("te_id", "TE insertion",
     "The individual TE copy (transcript_id in the TE GTF), not the "
     "subfamily. Joins against TElocal rows. Hidden by default -- already "
     "shown in the row key.", "str"),
    ("te_subfamily", "TE subfamily",
     "TE annotation field from the curated TE GTF.", "str"),
    ("te_class", "TE class",
     "TE annotation field from the curated TE GTF.", "str"),
    # TE vs gene: where the TE sits relative to its gene and on which
    # strand, from the annotation alone (chimera_evidence.py).
    ("te_position", "TE position",
     "Where the TE sits relative to the gene, strand-aware: upstream (5' "
     "of the gene), intronic, exonic or downstream (3'). From the "
     "annotation, not from the reads.", "str"),
    ("te_orientation", "TE orientation",
     "sense / antisense: the TE's annotated strand vs the gene's. Needs no "
     "stranded library. Read it only together with TE position -- each "
     "position has its own background mix; see the guide.", "str"),
    ("te_gene_distance_bp", "Distance",
     "Gap in bp between the TE and the gene's annotated span; 0 when the "
     "TE overlaps the gene (intronic / exonic).", "intna"),
    ("te_mappability", "TE mappability",
     "Share of this TE copy's 50-mers STAR maps exactly once in the genome "
     "(0-1), from the reference alone. Reads from a repetitive copy (< 0.2) "
     "can belong to a near-identical one, above all when no SJ read backs "
     "the call -- a signal, not a filter; see the guide. Blank when "
     "chimera.te_mappability is off.", "fracna"),
    ("evidence_score", "Score",
     "evidence_score in candidates.tsv.gz: log2(reads + 1) + log2(samples + 1) / 2, "
     "+ 2 + log2(TE cov / intron) / 2 when the assembly screen found the "
     "pair (reads = CR reads + SJ reads; samples = the larger of CR "
     "samples / SJ samples). Junction reads, the samples they come from, "
     "an assembled transcript and its TE coverage above the introns were "
     "what separated real pairs from false ones in testing; the "
     "table opens sorted by it. A ranking of the pair's own evidence, not "
     "a verdict -- no cutoff is drawn on it.", "float"),
    ("n_screens", "Screens",
     "How many of the 3 independent detection screens (cr, assembly, sj) "
     "called this gene-TE pair, in any shape (1-3). Informational, derived "
     "from Found by.", "int"),
    ("found_by", "Found by",
     "Which screens called it, \"+\"-joined: cr (chimeric-reads screen, "
     "STAR), assembly (StringTie), sj (SJ.out.tab screen, STAR) -- e.g. "
     "\"cr+sj\". How much weight agreement between screens deserves has "
     "not been established -- see the guide. The CR / SJ / Assembly "
     "column-block headers below match these same three tokens.", "str"),
    ("shape_found_by", "Shape found by",
     "The screens that called this row's exact shape (type, status, "
     "replaces exons). Screens see different parts of a transcript, so "
     "they often type the same pair differently; Found by counts the pair.",
     "str"),
    ("chimera_type", "Type",
     "What the TE does in the transcript: te_initiated (the transcript "
     "starts in the TE), te_exonized (the TE is a new internal exon), "
     "te_intron_retained (the TE lies in an intron kept between two "
     "annotated splices; assembly only) or te_terminated (the transcript "
     "ends in the TE). One row per shape: "
     "two shapes of one gene-TE pair are separate rows.", "str"),
    ("chimera_status", "Status",
     "novel (a new splice joins the TE exon to the gene, or an internal "
     "exon carries new TE sequence), extended (known splices, but the "
     "first or last exon runs past its annotated end into the TE; "
     "assembly only), annotated (the reference annotation already has "
     "it) or antisense (the TE joined to the gene's exon on the opposite "
     "strand). See the guide.", "str"),
    ("replaces_gene_exons", "Replaces exons",
     "yes: the TE takes the place of gene exons -- a TE promoter that "
     "skips the gene's first exon(s), a TE exon standing in for internal "
     "ones, or a TE that ends the transcript before the gene's last "
     "exon(s). no: every gene exon on that side is kept. Blank for "
     "antisense.", "str"),
    ("splice_site", "Splice site",
     "Where the splice joining the TE side to the gene lies: in_te, or "
     "near_te (in the same new exon, a few hundred bp from the TE; the "
     "SJ screen's near-TE route). Blank when only the assembly screen "
     "found the row.", "str"),
    ("cr_canonical", "CR motif",
     "A recognised splice motif on at least one chimeric-junction read "
     "(STAR, chimeric-reads screen). The guide below calls this the best "
     "artifact discriminator available.", "yesno"),
    ("cr_max_anchor", "CR max anchor",
     "The best chimeric read's shorter segment, in aligned bp (STAR, "
     "chimeric-reads screen), across this pair's calls and samples. A "
     "short anchor on every read means the breakpoint is easy to produce "
     "by mis-mapping -- a signal, not a filter; see the guide. Blank when "
     "the screen did not call the pair.", "intna"),
    ("cr_max_samples", "CR samples",
     "Most samples any one chimeric junction for this pair was seen in "
     "(STAR, chimeric-reads screen).", "int"),
    ("cr_reads", "CR reads",
     "Chimeric reads supporting this pair (STAR, chimeric-reads screen), "
     "summed across every sample that saw any of this pair's junction "
     "events -- a real cohort total. The metric most inflated by "
     "artifacts -- shown last in this block on purpose.", "int"),
    ("sj_canonical", "SJ motif",
     "A recognised splice motif on at least one SJ.out.tab junction "
     "(chimera.splice_junctions screen) -- kept separate from CR motif "
     "above: a structurally independent measurement (STAR's normal-splice "
     "motif call, not the chimeric-junction one). \".\" when that screen "
     "is disabled.", "yesno"),
    ("sj_unique_fraction", "SJ unique fraction",
     "Uniquely mapping reads / all reads (unique + multi-mapping) across "
     "this pair's SJ.out.tab junction calls, from STAR. Low values mean the "
     "junction may come from mis-mapping among TE copies -- a signal, not a "
     "filter; see the guide. Blank when the SJ screen did not call the "
     "pair.", "fracna"),
    ("sj_max_overhang", "SJ max overhang",
     "Longest anchor (bp) on either side of any of this pair's SJ.out.tab "
     "junction calls, in any sample, from STAR. A short maximum means no "
     "read anchored confidently -- a signal, not a filter. Blank when the "
     "SJ screen did not call the pair.", "intna"),
    ("sj_max_samples", "SJ samples",
     "Most samples any one SJ.out.tab junction for this pair was seen in "
     "(chimera.splice_junctions screen).", "int"),
    ("sj_reads", "SJ reads",
     "STAR-reported unique reads across this pair's SJ.out.tab junctions "
     "(chimera.splice_junctions screen), summed across every sample that "
     "saw any of them -- a real cohort total, same caveat as CR reads "
     "above.", "int"),
    ("assembly_strand_match", "Assembly strand",
     "The assembled transcript's strand agrees with the gene's (StringTie, "
     "assembly screen).", "yesno"),
    ("assembly_transcripts", "Assembly transcripts",
     "Number of StringTie-assembled transcripts classified as this "
     "gene-TE chimera (StringTie, assembly screen).", "int"),
    ("assembly_te_acceptor_distance_bp", "Assembly last-exon TE distance",
     "For a TE in an assembled transcript's last exon: how far (bp) it sits "
     "from that exon's splice acceptor, smallest over the pair's calls. 0 = "
     "the TE takes the splice; small = the TE lies just past it, where it "
     "can supply the transcript's 3' end; large = a TE inside a long 3' "
     "UTR. Blank when no call has the TE in a last exon. See the guide.",
     "intna"),
    # Cross-cutting corroboration -- can fire regardless of how many screens
    # found the pair, unlike the screen-bound flags above. Not a
    # candidates.tsv.gz column: derived here from the corroboration column,
    # mirroring chimera_evidence.py's own multi_sample rule exactly (see the
    # data-population loop below) rather than re-deriving it independently.
    ("replicated", "Replicated",
     "Seen in more than one sample by either the CR or SJ screen (the "
     "greater of CR samples / SJ samples is above 1). Corroboration, not "
     "screen-bound evidence -- can fire from a single screen alone. "
     "Mirrors the multi_sample flag in candidates.tsv.gz's corroboration "
     "column.", "yesno"),
    # Reported, never counted as evidence. It is in candidates.tsv.gz and the
    # guide discusses it at length, so leaving it out of the table meant the
    # one place a reader looks did not show it -- and its absence read as the
    # column not existing rather than as a deliberate exclusion.
    ("telocal_count", "TElocal reads",
     "TElocal read count for the TE copy itself, summed across every sample "
     "(chimera_telocal_index.py builds one shared, all-samples index up "
     "front, so this is already a cohort total, not a single sample's "
     "count -- candidates_explorer.html's own \"TElocal reads\" column "
     "reaches the same number by joining "
     "counts_matrix.tsv.gz directly). Counted as corroboration when "
     "nonzero -- standing is not validated, see the guide. Blank means "
     "TElocal did not run; 0 means it ran and found nothing.", "intna"),
]

# Columns present so the reader can sort/filter on gene or TE alone, but
# hidden from the initial view since both already appear in the row key --
# same "still there, just not always-rendered" pattern used for the guide's
# detailed table (moved into helptext, not deleted).
HIDDEN_HEADERS = {"Gene", "TE insertion"}

# Colour each screen's block distinctly (only the numeric columns -- a
# background colour scale reduces a yes/no string to a single flat colour
# via MultiQC's own scale lookup, which is not useful, so those columns keep
# the table's plain default instead). Verified by rendering: MultiQC 1.33
# accepts a named ColorBrewer scale per header with no other config.
SCALE_BY_HEADER = {
    "CR samples": "Blues", "CR reads": "Blues",
    "SJ samples": "Greens", "SJ reads": "Greens",
    "Assembly transcripts": "Oranges",
    "TElocal reads": "Purples",
}

def load(path):
    with open_read(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip():
                continue
            yield dict(zip(header, line.rstrip("\n").split("\t")))


def _int(value):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return 0


def load_symbols(path):
    symbols = {}
    if not path or not os.path.exists(path):
        return symbols
    with open_read(path) as fh:
        fh.readline()
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2 and fields[1] not in (".", ""):
                symbols[fields[0]] = fields[1]
    return symbols


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--evidence", required=True,
                    help="results/chimera/candidates.tsv.gz")
    ap.add_argument("--gene-names", default=None,
                    help="gene_id_to_name.tsv.gz, to label rows by symbol")
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-rows", type=int, default=500,
                    help="Rows shown: the pairs with the highest Score.")
    ap.add_argument("--source-path", default="results/chimera/candidates.tsv.gz")
    ap.add_argument("--explorer-path",
                    default="results/chimera/candidates_explorer.html",
                    help="chimera_candidates_explorer.R's output -- the full, "
                    "sortable/filterable table, no top-N cap")
    args = ap.parse_args()

    rows = list(load(args.evidence))
    symbols = load_symbols(args.gene_names)
    for r in rows:
        r["_gene_label"] = symbols.get(r.get("gene_id", "."), r.get("gene_id", "."))

    # Highest Score first, ties by gene label then TE. candidates.tsv.gz is
    # already in this order (by gene_id); evidence_score is computed here
    # for a table written before the column existed (the formula from then,
    # without the coverage term).
    for r in rows:
        if r.get("evidence_score", ".") in (".", ""):
            reads = _int(r.get("cr_reads")) + _int(r.get("sj_reads"))
            samples = max(_int(r.get("cr_max_samples")), _int(r.get("sj_max_samples")))
            r["evidence_score"] = round(math.log2(reads + 1) + samples / 2
                                        + 2 * ("assembly" in r.get("found_by", "")), 2)
    rows.sort(key=lambda r: (-float(r["evidence_score"]), r["_gene_label"], r.get("te_id", ".")))
    top = rows[:args.max_rows]

    data = {}
    for r in top:
        gene = r["_gene_label"]
        # " | ", never " / ": MultiQC cleans table row names like filenames
        # and splits on "/", taking the basename -- which silently dropped the
        # gene and left only the TE id. Measured; guard 50 pins it.
        # one row per chimera shape, so the shape is part of the name
        shape = r.get("chimera_type", ".").replace("te_", "", 1)
        if r.get("chimera_status", "novel") != "novel":
            shape += f", {r['chimera_status']}"
        if r.get("replaces_gene_exons") == "yes":
            shape += ", replaces exons"
        key = f"{gene} | {r.get('te_id', '.')} | {shape}"
        # a duplicate key would silently drop a row; disambiguate with gene_id
        if key in data:
            key = f"{key} ({r.get('gene_id', '.')})"
        entry = {}
        for col, header, _desc, kind in COLUMNS:
            if col == "gene_label":
                value = gene
            elif col == "replicated":
                # Mirrors chimera_evidence.py's own multi_sample rule
                # exactly (max(cr_max_samples, sj_max_samples) > 1) rather
                # than recomputing it from the raw sample counts here.
                value = ("yes" if "multi_sample"
                         in r.get("corroboration", ".").split(",") else "no")
            else:
                value = r.get(col, ".")
            if kind in ("intna", "fracna"):
                # Leave the cell UNSET when the measurement was not taken.
                # _int(".") is 0, which would read as "TElocal ran and found
                # no reads" -- a different statement from "TElocal did not
                # run". MultiQC renders a missing key as an empty cell.
                if str(value) not in (".", ""):
                    entry[header] = (float(value) if kind == "fracna"
                                     else _int(value))
            else:
                entry[header] = (_int(value) if kind == "int"
                                 else float(value) if kind == "float"
                                 else str(value))
        data[key] = entry

    # placement guarantees column order regardless of dict/JSON key-order
    # quirks -- explicit rather than relying on insertion order alone.
    headers = {}
    for i, (_col, header, desc, kind) in enumerate(COLUMNS):
        h = {"title": header, "description": desc, "placement": i * 10}
        if kind == "float":
            h["format"] = "{:,.2f}"
            h["min"] = 0
        elif kind in ("int", "intna"):
            h["format"] = "{:,.0f}"
            h["min"] = 0
        elif kind == "fracna":
            h["format"] = "{:,.2f}"
            h["min"] = 0
            h["max"] = 1
        if header in HIDDEN_HEADERS:
            h["hidden"] = True
        if header in SCALE_BY_HEADER:
            h["scale"] = SCALE_BY_HEADER[header]
        headers[header] = h

    # Kept deliberately short: the full argument lives in "How to weigh this
    # evidence" one section down (see report_section_order in
    # multiqc_config.yaml: Candidates renders first). Guard 50 pins that the
    # order is disclosed as a ranking of evidence, not a verdict, and that
    # validation stays the reader's job.
    shown = (f"the <strong>{len(top):,}</strong> with the highest Score"
             if len(top) < len(rows) else f"all <strong>{len(top):,}</strong>")
    note = (
        "<p>Gene-TE pairs from <code>{src}</code>: {shown} of {n_total:,}, "
        "sorted by <strong>Score</strong> (reads, samples and an assembled "
        "transcript; hover the header). Score ranks each pair's own "
        "evidence -- it is <strong>not a verdict</strong> and no cutoff is "
        "drawn on it. <strong>Click any column header to sort</strong>; "
        "see <strong>How to weigh this evidence</strong> below, and "
        "validate candidates manually. For all <strong>{n_total:,}</strong> "
        "pairs, filterable, no MultiQC needed: <code>{explorer}</code>.</p>"
    ).format(shown=shown, n_total=len(rows), src=args.source_path,
             explorer=args.explorer_path)
    note_help = (
        "<p>Score = log2(reads + 1) + log2(samples + 1) / 2, + 2 + log2(TE cov / intron) / 2 when the assembly "
        "screen found the pair; reads = CR reads + SJ reads, samples = the "
        "larger of CR samples / SJ samples. Tested outside the pipeline: "
        "junction reads, then the samples they come from, "
        "then an assembled transcript separated confirmed pairs from the "
        "rest, and a model fitted on all the columns did no better. Support "
        "rises smoothly with Score, so no cutoff is drawn on it.</p>"
        "<p>Which rows: the --max-rows pairs with the highest Score, ties "
        "by gene then TE. The rest are in candidates.tsv.gz and the "
        "explorer.</p>"
    )

    if top:
        body = {
            "plot_type": "table",
            "pconfig": {
                "id": "chimera_candidates_table_plot",
                "title": "Gene-TE chimera candidates",
                "col1_header": "Gene | TE",
                # defaultsort is what actually sets the opening order.
                # sort_rows: False does NOT survive -- MultiQC re-populates its
                # camelCase alias sortRows from the default (True), so the rows
                # arrive alphabetised by name whatever this says. Measured.
                # Stating the intended sort explicitly is the reliable route.
                "sort_rows": False,
                "defaultsort": [
                    {"column": "Score", "direction": "desc"},
                ],
                "no_violin": True,
            },
            "headers": headers,
            "data": data,
        }
    else:
        # An empty table is a normal outcome; MultiQC crashes the whole report
        # on a plot with no data, so fall back to prose (see
        # chimera_evidence_guide_mqc.py for the same trap).
        body = {
            "plot_type": "html",
            "data": (
                "<p>No gene-TE chimera candidates were found in this run. "
                "This is not an error: it means neither screen made a call. "
                "TEcount and TElocal results are unaffected.</p>"
            ),
        }

    doc = {
        # must NOT be "chimera": a section id equal to a parent_id is picked up
        # by report_section_order's module pass and sends the group to the end.
        "id": "chimera_candidates_table",
        "parent_id": PARENT_ID,
        "parent_name": PARENT_NAME,
        "section_name": "Candidates",
        "description": note,
        "helptext": note_help,
        **body,
    }

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open_write(args.out) as fh:
        json.dump(doc, fh, indent=2)
        fh.write("\n")
    print(f"chimera candidates table: {len(top)} of {len(rows)} pairs shown "
          f"-> {args.out}")


if __name__ == "__main__":
    main()
