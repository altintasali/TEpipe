#!/usr/bin/env Rscript
# Standalone, self-contained interactive HTML explorer over the FULL gene-TE
# chimera candidate catalogue (results/chimera/candidates.tsv.gz). MultiQC's
# own "Candidates" table (chimera_candidates_table_mqc.py) caps at
# --max-rows because embedding the full catalogue there runs multiqc_report.html from a
# few MB to tens of MB and slows MultiQC's own build by an order of
# magnitude (measured directly: 2.3 MB -> 83 MB, 1.4s -> 15s build, at
# real-cohort scale of ~31k rows; a real 84-sample cohort produced 454,593
# candidate rows, at which point R alone peaked at 12.3 GiB just building
# this file -- see resources.yaml). This is the "every row, sortable,
# searchable, filterable, no MultiQC, no server" companion.
#
# DT gives per-column search boxes for free (filter = "top"): a text box for
# character columns, a two-handle numeric range slider for numeric columns,
# and (because the low-cardinality columns below are coerced to factor()) a
# dropdown for those -- all with zero hand-written JS. htmlwidgets::
# saveWidget(selfcontained = TRUE) bundles the JS/CSS/data into ONE file via
# pandoc, so the result opens in any browser with no server and no internet
# connection needed to view it. Copy/CSV/Excel export buttons (DT's Buttons
# extension) and the tooltip/font tweaks below are all bundled the same way
# -- no CDN, nothing fetched at view time.
#
# One line per gene-TE pair: the pair's count-matrix shape with the most
# reads (results/count_matrix/candidate_shapes.tsv.gz), or its strongest
# shape when none has a matrix row; the other shapes fold under it (DataTables
# child rows), and a switch lists every shape as its own row. Pairs open
# sorted by Pair score (the best evidence_score of any of their shapes, see
# chimera_evidence.py), then Gene, then TE insertion. A compact column set
# shows first; "More details" shows every evidence column. The count matrix's
# TE-initiated transcripts with no gene are lines too, gene "(no gene)".
#
# Two columns are new here and don't exist in candidates.tsv.gz: "Gene locus"
# and "TE locus", a ready-to-paste IGV coordinate ("chr:start-end") for every
# row. The existing per-sample/per-transcript IGV BED tracks
# (chimera_chimeric_reads_igv_bed / chimera_assembly_igv_bed) are keyed on a
# breakpoint-coordinate string or a StringTie transcript_id -- neither
# matches a candidate's gene_id/te_id, so a biologist could not search IGV by
# candidate name even with those tracks turned on (they default to off).
# results/reference/genes.bed and te.bed, by contrast, are keyed on exactly
# gene_id/te_id and are always written whenever any chimera screen is
# enabled -- joining against them gives a locus for every candidate with no
# extra config toggle.
#
# Two more columns join in a real cohort-total read count, when the
# corresponding screen ran: "TElocal reads" and "Assembly reads", from
# pre-summed lookup tables built by
# chimera_candidates_matrix_totals.py (see that script and the rule in
# chimera_chimeric_reads.smk for why results/telocal/counts_matrix.tsv.gz and
# results/chimera/assembly/counts_matrix.tsv.gz are never loaded directly
# here -- both can be genome/cohort-scale).
#
# Column headers reuse chimera_candidates_table_mqc.py's wording exactly
# where that table shows the same column (kept in sync by eye -- if you
# rename a header here that also appears there, rename it there too), so a
# reader moving between the two sees the same names: CR/SJ/Assembly block
# prefixes match found_by's own cr/sj/assembly tokens, and Screen evidence
# count / Corroboration count are hidden by default here for the same
# reason that table dropped them -- every flag behind them is its own
# column now, so the counts are redundant, not deleted.
#
# Usage:
#   Rscript chimera_candidates_explorer.R \
#       candidates.tsv.gz gene_id_to_name.tsv.gz genes.bed te.bed \
#       telocal_totals.tsv assembly_totals.tsv out.html
# candidate_shapes.tsv.gz (count_matrix_aggregate.py --out-shapes) and
# count_matrix.min_samples give each shape's count-matrix row or why it has
# none, and the TE-initiated transcripts with no gene; "- 0" without the
# count matrix. One line per gene-TE pair, the other shapes folded under it
# (see "one line per gene-TE pair" below).
# telocal_totals.tsv / assembly_totals.tsv may be header-only (0 data rows)
# when the corresponding screen didn't run -- every row's cohort-total join
# then resolves to NA (rendered as an empty DT cell), same convention as
# every other "not measured" cell here.
suppressMessages({
    library(DT)
    library(htmlwidgets)
})

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(7, 9, 10)) {
    stop(paste(
        "usage: chimera_candidates_explorer.R candidates.tsv.gz",
        "gene_id_to_name.tsv.gz genes.bed te.bed",
        "telocal_totals.tsv assembly_totals.tsv out.html",
        "[candidate_shapes.tsv.gz|- min_samples [glyphs.b64|-]]"
    ))
}
candidates_path <- args[1]
gene_names_path <- args[2]
genes_bed_path <- args[3]
te_bed_path <- args[4]
telocal_totals_path <- args[5]
assembly_totals_path <- args[6]
out_html <- args[7]
shapes_path <- if (length(args) >= 9) args[8] else "-"
min_samples <- if (length(args) >= 9) as.integer(args[9]) else 0L
# chimera_explorer_glyphs.py's gzipped, base64-encoded structure data
glyphs_path <- if (length(args) == 10) args[10] else "-"

# "." (or blank) -> NA, an empty DT cell -- not 0. chimera_evidence.py uses
# "." for telocal_count specifically to keep "TElocal never ran" (NA here)
# distinguishable from "ran, found nothing" (0). Coercing "." to 0 instead
# would silently erase that distinction.
int_or_na <- function(x) {
    x[x %in% c(".", "")] <- NA
    suppressWarnings(as.integer(x))
}

# Ready-to-paste IGV locus strings from a BED file keyed on column 4
# (genes.bed/te.bed: chrom, start, end, id, score, strand, ...; no header
# row -- see annotation_to_bed.py). BED start is 0-based half-open; IGV's
# locus box is 1-based inclusive, hence the +1 on start only.
read_bed_loci <- function(path) {
    bed <- read.delim(path, header = FALSE, colClasses = "character",
                       check.names = FALSE)
    setNames(
        sprintf("%s:%d-%s", bed[[1]], as.integer(bed[[2]]) + 1L, bed[[3]]),
        bed[[4]]
    )
}

# chimera_candidates_matrix_totals.py's output: key <TAB> total. Empty (or
# header-only, when the screen was off) reads as a zero-length named vector,
# so every lookup below naturally resolves to NA.
read_totals <- function(path) {
    d <- read.delim(path, colClasses = "character", check.names = FALSE)
    if (nrow(d) == 0) {
        return(setNames(numeric(0), character(0)))
    }
    setNames(as.numeric(d$total), d$key)
}

# assembly_transcript_ids is comma-joined (a candidate can be backed by
# several assembled transcripts) -- sum whichever of those transcript_ids
# have a total, NA (not 0) when none do (covers both "assembly didn't run"
# and "ids present but none matched", the same "not measured" convention
# used throughout this table).
sum_assembly_totals <- function(ids_str, totals) {
    vapply(ids_str, function(s) {
        if (is.na(s) || s %in% c(".", "")) {
            return(NA_real_)
        }
        vals <- totals[strsplit(s, ",", fixed = TRUE)[[1]]]
        if (all(is.na(vals))) NA_real_ else sum(vals, na.rm = TRUE)
    }, numeric(1), USE.NAMES = FALSE)
}

candidates <- read.delim(candidates_path, colClasses = "character",
                          check.names = FALSE)

symbols <- tryCatch({
    s <- read.delim(gene_names_path, colClasses = "character",
                     check.names = FALSE)
    setNames(s$gene_name, s$gene_id)
}, error = function(e) character())
gene_label <- unname(symbols[candidates$gene_id])
unresolved <- is.na(gene_label) | gene_label %in% c(".", "")
gene_label[unresolved] <- candidates$gene_id[unresolved]

# column 6 of the same BED files: each gene's and TE copy's strand
read_bed_strand <- function(path) {
    bed <- read.delim(path, header = FALSE, colClasses = "character", check.names = FALSE)
    if (ncol(bed) < 6) return(setNames(character(0), character(0)))
    setNames(bed[[6]], bed[[4]])
}
gene_strands <- read_bed_strand(genes_bed_path)
te_strands <- read_bed_strand(te_bed_path)
gene_loci <- read_bed_loci(genes_bed_path)
te_loci <- read_bed_loci(te_bed_path)
gene_locus <- unname(gene_loci[candidates$gene_id])
gene_locus[is.na(gene_locus)] <- "."
te_locus <- unname(te_loci[candidates$te_id])
te_locus[is.na(te_locus)] <- "."

telocal_totals <- read_totals(telocal_totals_path)
assembly_totals <- read_totals(assembly_totals_path)
telocal_cohort_total <- unname(telocal_totals[candidates$telocal_locus])
assembly_cohort_total <- sum_assembly_totals(candidates$assembly_transcript_ids,
                                              assembly_totals)

# multi_sample mirrored exactly from chimera_evidence.py's own rule
# (max(cr_max_samples, sj_max_samples) > 1) via the corroboration column it
# already wrote, not recomputed from the raw sample counts here -- same
# derivation chimera_candidates_table_mqc.py uses for its own Replicated
# column.
replicated <- factor(ifelse(
    grepl("(^|,)multi_sample(,|$)", candidates$corroboration), "yes", "no"
))

# "." for a column an older candidates.tsv.gz does not carry yet.
col_or_dot <- function(name) {
    if (name %in% names(candidates)) candidates[[name]]
    else rep(".", nrow(candidates))
}

# Columns are grouped by block, in the same order and vocabulary as
# chimera_candidates_table_mqc.py: Pair, Overview, CR, SJ, Assembly,
# Support -- with this table's own explorer-only extras (loci, event
# counts, transcript IDs, flag strings) folded into
# whichever block they belong to.
# evidence_score from candidates.tsv.gz; computed for a table written before
# the column existed (chimera_evidence.py's formula from then, without the
# coverage term)
score <- if ("evidence_score" %in% names(candidates)) {
    suppressWarnings(as.numeric(candidates$evidence_score))
} else {
    reads <- as.numeric(candidates$cr_reads) + as.numeric(candidates$sj_reads)
    samples <- pmax(as.numeric(candidates$cr_max_samples), as.numeric(candidates$sj_max_samples))
    round(log2(reads + 1) + samples / 2 + 2 * grepl("assembly", candidates$found_by, fixed = TRUE), 2)
}

# CR/SJ values only where that screen found the shape: the candidates table has 0 for a screen
# that did not, which read as "found in 0 samples" next to an assembly-only shape (no
# shape_found_by column, from older runs: values kept as they are).
shape_screens <- strsplit(if ("shape_found_by" %in% names(candidates)) candidates$shape_found_by
                          else rep("cr+sj", nrow(candidates)), "+", fixed = TRUE)
by_screen <- function(screen) {
    found <- vapply(shape_screens, function(s) screen %in% s, logical(1))
    function(x) replace(x, !found, NA)
}
by_cr <- by_screen("cr")
by_sj <- by_screen("sj")

df <- data.frame(
    "Gene" = gene_label,
    "gene_id" = candidates$gene_id,
    "TE insertion" = candidates$te_id,
    "Gene locus" = gene_locus,
    "TE locus" = te_locus,
    "TE subfamily" = candidates$te_subfamily,
    "TE family" = candidates$te_family,
    "TE class" = factor(candidates$te_class),
    "TE position" = factor(col_or_dot("te_position")),
    "TE orientation" = factor(col_or_dot("te_orientation")),
    "TE bidirectional" = factor(col_or_dot("te_bidirectional")),
    "Distance" = int_or_na(col_or_dot("te_gene_distance_bp")),
    "TE mappability" = suppressWarnings(as.numeric(
        replace(col_or_dot("te_mappability"),
                col_or_dot("te_mappability") %in% c(".", ""), NA))),
    "Score" = score,
    "Screens" = int_or_na(candidates$n_screens),
    "Found by" = factor(candidates$found_by),
    "Shape found by" = factor(col_or_dot("shape_found_by")),
    "Type" = factor(col_or_dot("chimera_type")),
    "Status" = factor(col_or_dot("chimera_status")),
    "Replaces exons" = factor(col_or_dot("replaces_gene_exons")),
    "Splice site" = factor(col_or_dot("splice_site")),
    "Screen evidence flags" = candidates$screen_evidence,
    "Screen evidence count" = int_or_na(candidates$n_screen_evidence),
    "Corroboration flags" = candidates$corroboration,
    "Corroboration count" = int_or_na(candidates$n_corroboration),
    "CR motif" = factor(candidates$cr_canonical),
    "CR max anchor" = int_or_na(col_or_dot("cr_max_anchor")),
    "CR samples" = by_cr(int_or_na(candidates$cr_max_samples)),
    "CR reads" = by_cr(int_or_na(candidates$cr_reads)),
    "CR events" = by_cr(int_or_na(candidates$cr_events)),
    "SJ motif" = factor(candidates$sj_canonical),
    "SJ unique fraction" = suppressWarnings(as.numeric(
        replace(col_or_dot("sj_unique_fraction"),
                col_or_dot("sj_unique_fraction") %in% c(".", ""), NA))),
    "SJ max overhang" = int_or_na(col_or_dot("sj_max_overhang")),
    "SJ samples" = by_sj(int_or_na(candidates$sj_max_samples)),
    "SJ reads" = by_sj(int_or_na(candidates$sj_reads)),
    "SJ events" = by_sj(int_or_na(candidates$sj_events)),
    "Assembly strand" = factor(candidates$assembly_strand_match),
    "Assembly transcripts" = int_or_na(candidates$assembly_transcripts),
    "Assembly last-exon TE distance" = int_or_na(col_or_dot("assembly_te_acceptor_distance_bp")),
    "Assembly TE vs intron depth" = suppressWarnings(as.numeric(replace(col_or_dot("assembly_te_cov_vs_intron"), col_or_dot("assembly_te_cov_vs_intron") %in% c(".", ""), NA))),
    "Assembly reads" = assembly_cohort_total,
    "Assembly transcript IDs" = candidates$assembly_transcript_ids,
    "Replicated" = replicated,
    "TElocal active" = factor(candidates$telocal_active),
    "TElocal reads" = telocal_cohort_total,
    check.names = FALSE,
    stringsAsFactors = FALSE
)
# Row order is left as chimera_evidence.py wrote it (-evidence_score,
# gene_id, te_id); DT's initial "order" below sorts the view the same way by
# Score, Gene label and TE.

# One description per column, IN THE SAME ORDER as data.frame() above --
# rendered as a hover tooltip on the header (see `sketch` below). Reused
# verbatim from chimera_candidates_table_mqc.py's own COLUMNS descriptions
# for every column that table also shows, so the two views agree on wording
# there too, not just on header text.
descriptions <- c(
    "Gene symbol where the reference GTF provides one, otherwise the gene_id.",
    "Stable reference gene ID (GTF).",
    paste("The individual TE copy (transcript_id in the TE GTF), not the",
          "subfamily. Joins against TElocal rows."),
    "Genomic coordinates ready to paste into IGV (genes.bed).",
    "Genomic coordinates ready to paste into IGV (te.bed).",
    "TE annotation field from the curated TE GTF.",
    "TE annotation field from the curated TE GTF.",
    "TE annotation field from the curated TE GTF.",
    paste("Where the TE sits relative to the gene, strand-aware: upstream",
          "(5' of the gene), intronic, exonic or downstream (3'). From the",
          "annotation, not from the reads."),
    paste("sense / antisense: the TE's annotated strand vs the gene's.",
          "Needs no stranded library. Read it only together with TE",
          "position -- each position has its own background mix; see the",
          "report's guide."),
    paste("yes when this TE copy starts transcripts on both strands (a",
          "sense te_initiated row and an antisense one): a bidirectional",
          "TE promoter. Set on te_initiated rows only."),
    paste("Gap in bp between the TE and the gene's annotated span; 0 when",
          "the TE overlaps the gene (intronic / exonic)."),
    paste("Share of this TE copy's 50-mers STAR maps exactly once in the",
          "genome (0-1), from the reference alone. Reads from a repetitive",
          "copy (< 0.2) can belong to a near-identical one, above all when",
          "no SJ read backs the call -- a signal, not a",
          "filter; see the report's guide. Blank when",
          "chimera.te_mappability is off."),
    paste("evidence_score in candidates.tsv.gz: log2(reads + 1) + log2(samples + 1) / 2,",
          "+ 2 + log2(TE cov / intron) / 2 when the assembly screen found the",
          "pair (reads = CR reads + SJ reads; samples = the larger of CR",
          "samples / SJ samples). The table",
          "opens sorted by it. A ranking of the pair's own evidence, not a",
          "verdict -- no cutoff is drawn on it."),
    paste("How many of the 3 independent detection screens called this",
          "gene-TE pair, in any shape (1-3). Informational, derived from",
          "Found by."),
    paste("Which screens called it, \"+\"-joined: cr (chimeric-reads",
          "screen, STAR), assembly (StringTie), sj (SJ.out.tab screen,",
          "STAR) -- e.g. \"cr+sj\". How much weight agreement between",
          "screens deserves has not been established -- see the report's",
          "guide. The CR / SJ / Assembly column-block headers below match",
          "these same three tokens."),
    paste("The screens that called this row's exact shape (type, status,",
          "replaces exons). Screens see different parts of a transcript, so",
          "they often type the same pair differently; Found by counts the",
          "pair."),
    paste("What the TE does in the transcript: te_initiated (the",
          "transcript starts in the TE), te_exonized (a new internal exon),",
          "te_intron_retained (in an intron kept between two annotated",
          "splices; assembly only) or te_terminated (the transcript ends in",
          "it). One row per shape:",
          "two shapes of one gene-TE pair are separate rows."),
    paste("novel (a new splice joins the TE exon to the gene, or an",
          "internal exon carries new TE sequence), extended (known splices,",
          "but the first or last exon runs past its annotated end into the",
          "TE; assembly only), annotated (the",
          "reference annotation already has it) or antisense (the TE",
          "joined to the gene's exon on the opposite strand). See the",
          "report's guide."),
    paste("yes: the TE takes the place of gene exons, from any of the gene's",
          "transcripts -- te_initiated: every gene exon wholly upstream of the",
          "exon the TE splices into; te_terminated: wholly downstream of the",
          "exon that splices into the TE; te_exonized: in the introns on either",
          "side of the TE exon. The exon the TE overlaps does not count. no:",
          "none is lost. \".\" for antisense. Which exons: hover the cell (orange in",
          "Structure); replaced_exons in candidate_shapes.tsv.gz."),
    paste("Where the splice joining the TE side to the gene lies: in_te,",
          "or near_te (in the same new exon, a few hundred bp from the TE;",
          "the SJ screen's near-TE route). \".\" when only the assembly",
          "screen found the row."),
    paste("Screen-bound quality signals this pair carries -- see Screen",
          "evidence count. Each one can only be set if its own screen",
          "found the pair. Hidden by default: every flag here is now its",
          "own column below."),
    paste("How many screen-bound quality flags this pair carries (0-3).",
          "Can never exceed Screens (each flag needs its own screen to",
          "have found the pair). A count, not a score -- the flags are",
          "unweighted. Hidden by default, same reason as the flags column."),
    paste("Cross-cutting corroboration signals this pair carries -- see",
          "Corroboration count. Unlike Screen evidence flags, these do NOT",
          "require any particular screen. Hidden by default: every flag",
          "here is now its own column below."),
    paste("How many cross-cutting corroboration flags this pair carries",
          "(0-2: replicate support, TElocal expression). Deliberately NOT",
          "bounded by Screens -- a pair found by only one screen can",
          "still carry both. Hidden by default, same reason as the flags",
          "column."),
    paste("A recognised splice motif on at least one chimeric-junction",
          "read (STAR, chimeric-reads screen). The best artifact",
          "discriminator available."),
    paste("The best chimeric read's shorter segment, in aligned bp (STAR,",
          "chimeric-reads screen), across this pair's calls and samples. A",
          "short anchor on every read means the breakpoint is easy to",
          "produce by mis-mapping -- a signal, not a filter. Blank when the",
          "screen did not call the pair."),
    "Most samples any one chimeric junction for this pair was seen in (STAR, chimeric-reads screen).",
    paste("Chimeric reads supporting this pair (STAR, chimeric-reads",
          "screen), summed across every sample that saw any of this",
          "pair's junction events -- a real cohort total, not a",
          "per-sample figure. The metric most inflated by artifacts --",
          "shown last in this block on purpose."),
    "Distinct chimeric junction events backing this pair (STAR, chimeric-reads screen).",
    paste("A recognised splice motif on at least one SJ.out.tab junction",
          "(chimera.splice_junctions screen) -- kept separate from CR",
          "motif above: a structurally independent measurement (STAR's",
          "normal-splice motif call, not the chimeric-junction one).",
          "\".\" when that screen is disabled."),
    paste("Uniquely mapping reads / all reads (unique + multi-mapping)",
          "across this pair's SJ.out.tab junction calls, from STAR. Low",
          "values mean the junction may come from mis-mapping among TE",
          "copies -- a signal, not a filter. Blank when the SJ screen did",
          "not call the pair."),
    paste("Longest anchor (bp) on either side of any of this pair's",
          "SJ.out.tab junction calls, in any sample, from STAR. A short",
          "maximum means no read anchored confidently -- a signal, not a",
          "filter. Blank when the SJ screen did not call the pair."),
    paste("Most samples any one SJ.out.tab junction for this pair was seen",
          "in (chimera.splice_junctions screen)."),
    paste("STAR-reported unique reads across this pair's SJ.out.tab",
          "junctions (chimera.splice_junctions screen), summed across",
          "every sample that saw any of them -- a real cohort total, same",
          "caveat as CR reads above."),
    "Distinct SJ.out.tab junction events backing this pair (chimera.splice_junctions screen).",
    "The assembled transcript's strand agrees with the gene's (StringTie, assembly screen).",
    "Number of StringTie-assembled transcripts classified as this gene-TE chimera (StringTie, assembly screen).",
    paste("For a TE in an assembled transcript's last exon: how far (bp) it",
          "sits from that exon's splice acceptor, smallest over the pair's",
          "calls. 0 = the TE takes the splice; small = just past it, where it",
          "can supply the 3' end; large = inside a long 3' UTR. Empty when no",
          "call has the TE in a last exon. See the report's guide."),
    paste("Read depth over the TE part of the assembled exon divided by",
          "depth over the gene's nearby intronic sequence (its pre-mRNA",
          "level), in the sample with most TE reads; best of the pair's",
          "transcripts. Near 1: the TE is covered no more than the introns,",
          "as pre-mRNA would give. Empty without an assembly call."),
    paste("Sum of this pair's assembled transcript(s) estimated read count",
          "across every sample -- a real cohort total, same caveat as CR",
          "reads / SJ reads above",
          "(results/chimera/assembly/counts_matrix.tsv.gz; StringTie)."),
    "StringTie transcript_id(s) backing this pair.",
    paste("Seen in more than one sample by either the CR or SJ screen (the",
          "greater of CR samples / SJ samples is above 1). Corroboration,",
          "not screen-bound evidence -- can fire from a single screen",
          "alone. Mirrors the multi_sample flag in Corroboration flags",
          "above."),
    "Whether TElocal called this TE locus expressed in at least one sample.",
    paste("Sum of this TE locus's TElocal read count across every sample",
          "(results/telocal/counts_matrix.tsv.gz). Counted as",
          "corroboration when nonzero. Blank means TElocal did not run.")
)
stopifnot(length(descriptions) == ncol(df))

names(descriptions) <- colnames(df)

# --- count matrix: each shape's matrix row, or why it has none --------------
# results/count_matrix/candidate_shapes.tsv.gz (count_matrix_aggregate.py),
# "-" when the count matrix did not run.
reason_label <- c(
    modelled = "in matrix",
    annotated = "annotated",
    antisense_not_te_initiated = "antisense, not TE-initiated",
    no_assembled_transcript = "no assembled transcript",
    below_min_samples = sprintf("in < %d samples", min_samples),
    no_model = "no model"
)
fac_cols <- names(df)[vapply(df, is.factor, logical(1))]
df[fac_cols] <- lapply(df[fac_cols], as.character)
num_or_na <- function(x) suppressWarnings(as.numeric(replace(x, x %in% c(".", ""), NA)))
shape_key <- function(g, t, ty, st, r) paste(g, t, ty, st, r, sep = "\t")

have_cm <- shapes_path != "-" && file.exists(shapes_path)
cm_status <- rep(if (have_cm) "." else "not run", nrow(df))
cm_row <- cm_locus <- cm_shared <- cm_jshared <- cm_cluster <- cm_newj <- cm_models <- rep(".", nrow(df))
cm_mean <- cm_novel <- cm_anti <- rep(NA_real_, nrow(df))
tetx <- NULL
if (have_cm) {
    shp <- read.delim(shapes_path, colClasses = "character", check.names = FALSE)
    is_tx <- shp$gene_id == "."
    tetx <- shp[is_tx, , drop = FALSE]
    shp <- shp[!is_tx, , drop = FALSE]
    i <- match(shape_key(candidates$gene_id, candidates$te_id, col_or_dot("chimera_type"),
                         col_or_dot("chimera_status"), col_or_dot("replaces_gene_exons")),
               shape_key(shp$gene_id, shp$te_id, shp$chimera_type, shp$chimera_status,
                         shp$replaces_gene_exons))
    lab <- unname(reason_label[shp$reason[i]])
    cm_status <- ifelse(is.na(lab), ".", lab)
    cm_row <- ifelse(is.na(i), ".", shp$feature[i])
    cm_mean <- num_or_na(shp$mean_count[i])
    # -1: the shape has no new splice, so no read only it can produce
    if (!"new_splices" %in% names(shp)) shp$new_splices <- "."
    cm_novel <- ifelse(shp$new_splices[i] %in% "0", -1,
                       num_or_na(shp$mean_chimera_specific_reads[i]))
    cm_anti <- num_or_na(shp$antisense_overlap_frac[i])
    cm_shared <- ifelse(is.na(i), ".", shp$shares_model_with[i])
    if (!"junction_shared_with" %in% names(shp)) shp$junction_shared_with <- "."
    cm_jshared <- ifelse(is.na(i), ".", shp$junction_shared_with[i])
    if (!"chimera_cluster" %in% names(shp)) shp$chimera_cluster <- "."
    cm_cluster <- ifelse(is.na(i), ".", shp$chimera_cluster[i])
    if (!"new_junctions" %in% names(shp)) shp$new_junctions <- "."
    cm_newj <- ifelse(is.na(i), ".", shp$new_junctions[i])
    if (!"models" %in% names(shp)) shp$models <- "."
    cm_models <- ifelse(is.na(i), ".", shp$models[i])
    # the model's span; for a shape with no model, its own evidence's
    ev_locus <- if ("evidence_locus" %in% names(shp)) shp$evidence_locus[i] else rep(".", length(i))
    cm_locus <- ifelse(is.na(i), ".",
                       ifelse(shp$model_locus[i] %in% c(".", ""), ev_locus, shp$model_locus[i]))
}
extra <- data.frame(
    "Samples" = pmax(df[["CR samples"]], df[["SJ samples"]], na.rm = TRUE),
    "Count matrix" = cm_status,
    "Mean count" = cm_mean,
    "Chimera-specific reads" = cm_novel,
    "Chimera cluster" = cm_cluster,
    "Antisense on gene exons" = cm_anti,
    "Shape locus" = cm_locus,
    "Matrix row" = cm_row,
    "Shares model with" = cm_shared,
    "Junction shared with" = cm_jshared,
    # drawn from Matrix row's sketch data; the cell itself carries only a flag
    "Structure" = ifelse(cm_row == ".", "", "y"),
    "New junctions" = cm_newj,
    "Models" = cm_models,
    "Gene strand" = unname(ifelse(is.na(gene_strands[candidates$gene_id]), ".",
                                  gene_strands[candidates$gene_id])),
    "TE strand" = unname(ifelse(is.na(te_strands[candidates$te_id]), ".",
                                te_strands[candidates$te_id])),
    "Pair clusters" = ".",
    check.names = FALSE, stringsAsFactors = FALSE
)
df <- cbind(df, extra)
descriptions <- c(descriptions,
    "Samples" = "The larger of CR samples / SJ samples; blank when neither screen found the shape (assembly only).",
    "Count matrix" = paste(
        "Whether this shape has a row in results/count_matrix/ (in matrix), or",
        "why not: annotated (the GENCODE transcript already counts it);",
        "antisense, not TE-initiated / no assembled transcript (antisense and",
        "extended shapes are modelled from assembled transcripts only);",
        sprintf("in < %d samples (count_matrix.min_samples);", min_samples),
        "no model (its junctions do not make a full exon chain, e.g. a",
        "te_exonized call with only one of its two junctions). \"not run\"",
        "without the count matrix."),
    "Mean count" = paste(
        "Salmon count of the shape's matrix row, mean over samples. Long",
        "models (extended shapes) carry the gene's body and its reads; compare",
        "Chimera-specific reads."),
    "Chimera-specific reads" = paste(
        "Reads only chimeras with these junctions can produce: fragments with a read spliced across",
        "one of its new junctions (the TE-gene splice, or a splice the gene's",
        "annotation does not have), mean over samples",
        "(chimera_specific_reads_matrix.tsv.gz). Direct evidence the chimera is",
        "expressed. \"no new splice\": the shape adds no junction (an extension,",
        "a retained intron), so its reads cannot be told from pre-mRNA or the",
        "TE's own transcription. \"shared\": another matrix row has one of these",
        "junctions too (Junction shared with); a read across it counts for each",
        "of them, while salmon (Mean count) gives it to one."),
    "Chimera cluster" = paste(
        "Matrix rows linked by a shared transcript model or a shared new",
        "junction (through chains) share a cluster: likely the same chimeric",
        "RNA, seen as different shapes, and resting on the same reads. Count",
        "significant rows once per cluster. Filter on it to see the cluster."),
    "Antisense on gene exons" = paste(
        "Antisense shapes: share of the model's exonic bases on the gene's",
        "exons. On an unstranded library those reads cannot be told from the",
        "gene's, so a high value means the count is partly the gene's."),
    "Shape locus" = paste(
        "Where the shape is, ready to paste into IGV: the span of its",
        "transcript model(s) when it has a matrix row (exons in",
        "results/count_matrix/reference/chimera_models.bed), otherwise the span",
        "of its own junctions and assembled transcripts."),
    "Matrix row" = "The shape's row name in results/count_matrix/counts_matrix.tsv.gz.",
    "Shares model with" = paste(
        "Other matrix rows built from the same transcript model: salmon",
        "counts its reads towards each, so these counts are not independent."),
    "Junction shared with" = paste(
        "Other matrix rows with one of this shape's new junctions: a read",
        "across it counts towards Chimera-specific reads of each of them."),
    "Structure" = paste(
        "A sketch of the shape's matrix row, genome left to right. Top: its",
        "transcript models (up to three; the part inside the TE in pink) with",
        "their new junctions as arcs above. Below: the gene's exons, every",
        "transcript merged, with the exons the shape replaces in orange; a",
        "dashed line marks where the TE junction joins the gene. Bottom: the",
        "direction of transcription. Blank for a shape with no matrix row."),
    "New junctions" = paste(
        "The shape's junctions that no GENCODE transcript of the gene has, as",
        "chrom:intron start-intron end:strand (1-based, as in STAR's",
        "SJ.out.tab): the same key in any run on the same reference."),
    "Models" = paste(
        "The shape's transcript model ids (results/count_matrix/reference/",
        "chimera_models.gtf and .bed, targets.tsv)."),
    "Gene strand" = "", "TE strand" = "", "Pair clusters" = ""
)

# TE-initiated transcripts with no gene: a line each
if (!is.null(tetx) && nrow(tetx) > 0) {
    tx <- as.data.frame(setNames(rep(list(rep(NA, nrow(tetx))), ncol(df)), names(df)),
                        check.names = FALSE)
    tx[["Gene"]] <- "(no gene)"
    tx[["gene_id"]] <- "."
    tx[["TE insertion"]] <- tetx$te_id
    tx[["Gene locus"]] <- "."
    tl <- unname(te_loci[tetx$te_id])
    tx[["TE locus"]] <- ifelse(is.na(tl), ".", tl)
    tx[["TE subfamily"]] <- tetx$te_subfamily
    tx[["TE family"]] <- tetx$te_family
    tx[["TE class"]] <- tetx$te_class
    tx[["TE position"]] <- "intergenic"
    tx[["Found by"]] <- "assembly"
    tx[["Shape found by"]] <- "assembly"
    tx[["Type"]] <- "te_initiated"
    tx[["Status"]] <- "novel"
    tx[["Replaces exons"]] <- "."
    tx[["Count matrix"]] <- "in matrix"
    tx[["Mean count"]] <- num_or_na(tetx$mean_count)
    if (!"new_splices" %in% names(tetx)) tetx$new_splices <- rep(".", nrow(tetx))
    tx[["Chimera-specific reads"]] <- ifelse(tetx$new_splices %in% "0", -1,
                                            num_or_na(tetx$mean_chimera_specific_reads))
    tx[["Shape locus"]] <- tetx$model_locus
    tx[["Matrix row"]] <- tetx$feature
    tx[["Shares model with"]] <- "."
    if (!"junction_shared_with" %in% names(tetx)) tetx$junction_shared_with <- rep(".", nrow(tetx))
    tx[["Junction shared with"]] <- tetx$junction_shared_with
    if (!"chimera_cluster" %in% names(tetx)) tetx$chimera_cluster <- rep(".", nrow(tetx))
    tx[["Chimera cluster"]] <- tetx$chimera_cluster
    tx[["Structure"]] <- "y"
    tx[["New junctions"]] <- if ("new_junctions" %in% names(tetx)) tetx$new_junctions else "."
    tx[["Models"]] <- if ("models" %in% names(tetx)) tetx$models else "."
    tx[["Gene strand"]] <- "."
    ts <- unname(te_strands[tetx$te_id])
    tx[["TE strand"]] <- ifelse(is.na(ts), ".", ts)
    tx[["Pair clusters"]] <- "."
    df <- rbind(df, tx)
}

# --- one line per gene-TE pair -------------------------------------------------
# The line is the pair's matrix shape with the most reads (by Score when its
# matrix shapes have none); without one, its strongest shape. The pair's other
# shapes fold under it: matrix shapes first, then by Score. Pairs sort by the
# best Score of any of their shapes.
pair <- paste(df$gene_id, df[["TE insertion"]], sep = "|")
# every chimera cluster of the pair: the explorer notes a shape whose pair has
# others ("same gene x TE, separate cluster")
df[["Pair clusters"]] <- ave(df[["Chimera cluster"]], pair, FUN = function(v) {
    u <- sort(unique(v[!is.na(v) & !v %in% c(".", "")]))
    rep(if (length(u)) paste(u, collapse = ",") else ".", length(v))
})
in_m <- df[["Count matrix"]] == "in matrix"
neg <- function(x) -ifelse(is.na(x), -Inf, x)
o <- order(pair, !in_m, neg(ifelse(in_m, df[["Mean count"]], NA)), neg(df$Score))
df <- df[o, , drop = FALSE]
pair <- pair[o]
in_m <- in_m[o]
runs <- rle(pair)$lengths
rank <- sequence(runs)
pair_id <- rep(seq_along(runs), runs)
n_shapes <- rep(runs, runs)
n_in <- ave(as.integer(in_m), pair_id, FUN = sum)
pair_score <- ave(ifelse(is.na(df$Score), -Inf, df$Score), pair_id, FUN = max)
pair_score[!is.finite(pair_score)] <- NA
shapes_txt <- ifelse(rank > 1, "", ifelse(
    n_shapes == 1, if (have_cm) ifelse(n_in == 1, "1 shape, in matrix", "1 shape") else "1 shape",
    if (have_cm) sprintf("%d shapes, %d in matrix", n_shapes, n_in) else sprintf("%d shapes", n_shapes)))
# the folded shapes' text, so the search box finds a pair by them too
fold_text <- tapply(
    paste(df$Type, df$Status, df[["Count matrix"]], df[["Shape found by"]], df[["Chimera cluster"]],
          df[["Matrix row"]], df[["Models"]], df[["New junctions"]])[rank > 1],
    pair_id[rank > 1], paste, collapse = " ")
fold <- ifelse(rank == 1, unname(fold_text[as.character(pair_id)]), "")
fold[is.na(fold)] <- ""
df <- cbind(
    data.frame(" " = ifelse(rank == 1 & n_shapes > 1, paste("▸", n_shapes - 1), ""),
               "Pair score" = pair_score, "Shapes" = shapes_txt,
               check.names = FALSE, stringsAsFactors = FALSE),
    df,
    data.frame(".pair" = pair_id, ".rank" = rank, ".folded" = fold,
               check.names = FALSE, stringsAsFactors = FALSE)
)
descriptions <- c(
    " " = "Click to show the pair's other shapes.",
    "Pair score" = paste(
        "The best Score among the pair's shapes. Hidden: pairs are ordered by",
        "it, while each line's Score is that shape's own. A ranking of the",
        "pair's own evidence, not a verdict -- no cutoff is drawn on it."),
    "Shapes" = "How many shapes the pair has, and how many of them have a count-matrix row.",
    descriptions,
    ".pair" = "", ".rank" = "", ".folded" = "")
stopifnot(identical(names(descriptions), names(df)))
# What the shape is, in one cell (its parts stay as Type / Status / Replaces exons)
df[["Shape"]] <- paste(as.character(df$Type), as.character(df$Status), sep = " \u00b7 ")
descriptions[["Shape"]] <- paste(
    "Type and status of the shape, and below them whether it replaces gene exons",
    "(hover for the rule and which exons). Type, Status and Replaces exons are",
    "also their own columns under \"More details\".")

# Column groups, in reading order, each under a header band. The first six
# are the default view; "More details" adds every other column. A column not named here joins
# "Annotation"; the helpers stay hidden.
groups <- list(
    " " = " ",
    "Pair" = c("Gene", "TE insertion"),
    "Shape" = c("Shape", "Structure"),
    "Evidence" = c("Score", "Shape found by", "Samples"),
    "Expression" = c("Mean count", "Chimera-specific reads", "Chimera cluster"),
    "Locus" = "Shape locus",
    "IDs" = "Matrix row",
    "Annotation" = c("Gene locus", "TE locus", "TE subfamily", "TE family", "TE class",
                     "TE position", "TE orientation", "TE bidirectional", "Distance",
                     "TE mappability", "Type", "Status", "Replaces exons", "Splice site"),
    "Screens" = c("Shapes", "Screens", "Found by", "Pair score", "Screen evidence flags",
                  "Screen evidence count", "Corroboration flags", "Corroboration count"),
    "CR screen" = grep("^CR ", names(df), value = TRUE),
    "SJ screen" = grep("^SJ ", names(df), value = TRUE),
    "Assembly" = grep("^Assembly ", names(df), value = TRUE),
    "Support" = c("Replicated", "TElocal active", "TElocal reads"),
    "Count matrix" = c("Count matrix", "Models", "New junctions", "Shares model with",
                       "Junction shared with", "Antisense on gene exons"),
    "  " = c("gene_id", "Gene strand", "TE strand", "Pair clusters", ".pair", ".rank", ".folded")
)
groups <- lapply(groups, function(g) intersect(g, names(df)))
left <- setdiff(names(df), unlist(groups))
groups[["Annotation"]] <- c(groups[["Annotation"]], left)
groups <- groups[lengths(groups) > 0]
ord <- unlist(groups, use.names = FALSE)
df <- df[, ord, drop = FALSE]
descriptions <- descriptions[ord]
stopifnot(identical(names(descriptions), names(df)))
df[fac_cols[fac_cols %in% names(df)]] <- lapply(df[fac_cols[fac_cols %in% names(df)]], factor)
df[["Count matrix"]] <- factor(df[["Count matrix"]])

heads <- df[df$.rank == 1, , drop = FALSE]
kids <- df[df$.rank > 1, , drop = FALSE]
# one array per folded shape, same columns as the table; grouped by pair in JS
kids_json <- jsonlite::toJSON(kids, dataframe = "values", na = "null",
                              digits = 4, factor = "string")

col0 <- function(name) which(colnames(df) == name) - 1L
compact <- unlist(groups[intersect(c("Pair", "Shape", "Evidence", "Expression", "Locus", "IDs"),
                                     names(groups))], use.names = FALSE)
# the pair's other shapes open from the Gene cell; Pair score is the pairs'
# sort key (each line shows its own Score)
always_hidden <- c(" ", "gene_id", "Screen evidence flags", "Screen evidence count",
                   "Corroboration flags", "Corroboration count", "Pair score",
                   "Gene strand", "TE strand", "Pair clusters",
                   ".pair", ".rank", ".folded")
if (!have_cm) {
    always_hidden <- c(always_hidden, groups[["Count matrix"]], "Mean count",
                       "Chimera-specific reads", "Shape locus", "Matrix row",
                       "Chimera cluster", "Structure")
}
# without the count matrix the screens' read totals are the reads
if (!have_cm) compact <- c(compact, intersect(c("CR reads", "SJ reads"), names(df)))
details <- setdiff(colnames(df), c(compact, always_hidden))
idx <- function(names) vapply(names, col0, integer(1), USE.NAMES = FALSE)

# two header rows: the group bands, then the columns (DataTables narrows a
# band's colspan as its columns are hidden)
sketch <- htmltools::withTags(table(
    class = "hover tp-table",
    thead(
        tr(class = "tp-bands", lapply(names(groups), function(g) {
            th(class = if (g == "Pair") "tp-band tp-pin" else "tp-band",
               colspan = length(groups[[g]]), trimws(g))
        })),
        tr(lapply(seq_along(colnames(df)), function(i) {
            th(colnames(df)[i], title = unname(descriptions[i]))
        }))
    )
))

js_cfg <- sprintf(
    "window.TEPIPE = {kidRows: %s, pairCol: %d, rankCol: %d, toggleCol: %d, foldCol: %d, pairOrder: %s, details: [%s], flat: false, exportAll: false, more: false};",
    kids_json, col0(".pair"), col0(".rank"), col0(" "), col0(".folded"),
    sprintf("[[%d,'desc'],[%d,'asc'],[%d,'asc'],[%d,'asc']]", col0("Pair score"),
            col0("Gene"), col0("TE insertion"), col0(".rank")),
    paste(idx(details), collapse = ","))
# Cell display: formatted numbers, the count-matrix status as a pill,
# monospace ids and loci. Sorting, filtering and export see the raw values.
cols_js <- function(names) paste(idx(intersect(names, colnames(df))), collapse = ",")
js_cfg <- paste0(js_cfg, sprintf("
(function(T) {
  var num2 = [%s], num1 = [%s], ints = [%s], pct = [%s], pill = [%s], mono = [%s], bold = [%s], jsh = %d, spec = %d;
  function esc(v) { return String(v).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;'); }
  function fmt(v, d) { return Number(v).toLocaleString('en-US', {minimumFractionDigits: d, maximumFractionDigits: d}); }
  T.cell = function(c, v, row) {
    if (T.special && T.special[c]) return T.special[c](v, row);
    if (v === null || v === undefined || v === '' || v === 'NA') return '';
    if (num2.indexOf(c) >= 0) return fmt(v, 2);
    if (num1.indexOf(c) >= 0) {
      if (v < 0) return '<span class=\"tp-muted\">no new splice</span>';
      var sh = c === spec && row ? row[jsh] : null;
      if (!sh || sh === '.') return fmt(v, 1);
      var n = String(sh).split(',').length;
      return '<span class=\"tp-shared\" title=\"A junction of this shape is also in ' + n +
        ' other matrix row' + (n > 1 ? 's' : '') + ' (Junction shared with; same Chimera cluster): its reads count for each\">shared</span> ' + fmt(v, 1);
    }
    if (ints.indexOf(c) >= 0) return fmt(v, 0);
    if (pct.indexOf(c) >= 0) return Math.round(100 * v) + '%%';
    if (pill.indexOf(c) >= 0) {
      if (v === '.' || v === 'not run') return esc(v);
      return '<span class=\"tp-pill ' + (v === 'in matrix' ? 'tp-in' : 'tp-out') + '\">' + esc(v) + '</span>';
    }
    if (mono.indexOf(c) >= 0) return '<span class=\"tp-mono\">' + esc(v) + '</span>';
    if (bold.indexOf(c) >= 0) return '<span class=\"tp-gene\">' + esc(v) + '</span>';
    return esc(v);
  };
})(window.TEPIPE);",
    cols_js(c("Pair score", "Score", "TE mappability", "SJ unique fraction",
              "Assembly TE vs intron depth")),
    cols_js(c("Mean count", "Chimera-specific reads", "TElocal reads", "Assembly reads")),
    cols_js(c("CR reads", "SJ reads", "CR events", "SJ events", "Distance")),
    cols_js("Antisense on gene exons"),
    cols_js("Count matrix"),
    cols_js(c("TE insertion", "Gene locus", "TE locus", "Shape locus", "Matrix row", "Chimera cluster",
              "Found by", "Shape found by", "gene_id", "Assembly transcript IDs")),
    cols_js("Gene"), col0("Junction shared with"), col0("Chimera-specific reads")))

# Structure sketches, the Replaces exons / Chimera cluster / New junctions
# cells and the strands after Gene and TE insertion (T.special, by column).
# The sketch data (chimera_explorer_glyphs.py) is embedded gzipped and
# unpacked by the browser once the table is up; the cells redraw then.
ci <- function(name) if (name %in% colnames(df)) col0(name) else -1L
geo_b64 <- if (glyphs_path != "-" && file.exists(glyphs_path))
    paste(readLines(glyphs_path, warn = FALSE), collapse = "") else ""
js_cfg <- paste0(js_cfg, sprintf(
    "\nwindow.TEPIPE.cols = %s;\nwindow.TEPIPE.geoB64 = %s;\n",
    jsonlite::toJSON(list(
        structure = ci("Structure"), mrow = ci("Matrix row"), repl = ci("Replaces exons"), locus = ci("Shape locus"),
        type = ci("Type"), cluster = ci("Chimera cluster"), pairCl = ci("Pair clusters"),
        gene = ci("Gene"), geneId = ci("gene_id"), te = ci("TE insertion"),
        gstrand = ci("Gene strand"), tstrand = ci("TE strand"), newj = ci("New junctions"),
        shape = ci("Shape"), status = ci("Status"), found = ci("Shape found by"),
        tesub = ci("TE subfamily"), tecls = ci("TE class"), tepos = ci("TE position"),
        mean = ci("Mean count"), cm = ci("Count matrix"), mrowc = ci("Matrix row"),
        models = ci("Models"), shares = ci("Shares model with"), jshared = ci("Junction shared with")),
        auto_unbox = TRUE),
    jsonlite::toJSON(geo_b64, auto_unbox = TRUE)),
r"---(
(function(T) {
  var C = T.cols;
  function esc(v) { return String(v).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;'); }
  function q(v) { return esc(v).replace(/"/g, '&quot;'); }
  // a cell with an explanation shown on hover/focus (one floating box, so a
  // cell at the table's edge is not clipped by the scrolling wrapper)
  function tip(inner, html) { return '<span class="tp-tip" tabindex="0" data-tip="' + q(html) + '">' + inner + '</span>'; }
  T.loadGeo = function(b64, done) {
    if (!b64 || typeof DecompressionStream === 'undefined') return;
    var bin = atob(b64), u = new Uint8Array(bin.length);
    for (var i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i);
    new Response(new Blob([u]).stream().pipeThrough(new DecompressionStream('gzip'))).text()
      .then(function(t) {
        var g = JSON.parse(t); g.idx = {};
        g.f.forEach(function(f, i) { g.idx[f] = i; });
        T.geo = g; if (done) done();
      }).catch(function(e) { if (window.console) console.warn('TEpipe: structure data', e); });
  };
  function strand(row, col) { var s = row && col >= 0 ? row[col] : '.'; return s === '+' || s === '-' ? s : ''; }
  function featLabel(f) {
    var p = String(f).split(':');
    if (p[0] === 'TETX') return p[1] + ' TE transcript';
    return p[2] + ' ' + p[3] + ' ' + p[4] + (p[5] === 'replaces_exons' ? ' replaces' : '');
  }
  var RULE = {
    te_initiated: ['upstream gene exon', 'every gene exon wholly upstream of the exon the TE splices into'],
    te_terminated: ['downstream gene exon', 'every gene exon wholly downstream of the exon that splices into the TE'],
    te_exonized: ['skipped gene exon', 'gene exons in the introns on either side of the TE exon'],
    te_intron_retained: ['skipped gene exon', 'gene exons in the introns on either side of the TE exon']
  };
  function glyph(v, row) {
    var g = T.geo; if (!g) return '<span class="tp-muted">…</span>';
    var i = g.idx[v]; if (i === undefined) return '';
    var R = g.rows[i], o = R[0], gid = C.geneId >= 0 ? row[C.geneId] : '.', G = g.genes[gid];
    var gs = G ? G[0] : (R[3] ? R[3][2] : '+'), te = R[3] ? [R[3][0] + o, R[3][1] + o] : null;
    var ge = G ? G[2].map(function(e) { return [e[0] + G[1], e[1] + G[1]]; }) : [];
    var rep = {}; R[5].forEach(function(k) { rep[k] = 1; });
    var ms = R[1].map(function(m) { return m.map(function(e) { return [e[0] + o, e[1] + o]; }); });
    var lo = Infinity, hi = -Infinity;
    function ext(a, b) { if (a < lo) lo = a; if (b > hi) hi = b; }
    ms.forEach(function(m) { m.forEach(function(e) { ext(e[0], e[1]); }); });
    ge.forEach(function(e) { ext(e[0], e[1]); });
    if (te) ext(te[0], te[1]);
    if (!(hi > lo)) return '';
    var W = 270, L = 44, Rr = 4, x = function(p) { return L + (p - lo) / (hi - lo) * (W - L - Rr); };
    var w = function(a, b) { return Math.max(1.5, x(b) - x(a)); };
    var yM = 16, yI = yM + ms.length * 10 + 7, yD = (ge.length ? yI + 16 : yI + 4), H = yD + 6;
    var s = '<svg class="tp-g" width="' + W + '" height="' + H + '" viewBox="0 0 ' + W + ' ' + H + '" role="img" aria-label="structure sketch">';
    s += '<text x="0" y="' + (yM + 6) + '">chimera</text>';
    ms.forEach(function(m, k) {
      var y = yM + k * 10;
      s += '<line class="tp-ln" x1="' + x(m[0][0]) + '" x2="' + x(m[m.length - 1][1]) + '" y1="' + (y + 3) + '" y2="' + (y + 3) + '"/>';
      m.forEach(function(e) {
        s += '<rect class="tp-gx" x="' + x(e[0]) + '" y="' + y + '" width="' + w(e[0], e[1]) + '" height="6" rx="1"/>';
        if (te) { var a = Math.max(e[0], te[0]), b = Math.min(e[1], te[1]);
          if (b > a) s += '<rect class="tp-tx" x="' + x(a) + '" y="' + y + '" width="' + w(a, b) + '" height="6" rx="1"/>'; }
      });
    });
    if (ge.length) {
      s += '<line class="tp-sep" x1="' + L + '" x2="' + (W - Rr) + '" y1="' + (yI - 4) + '" y2="' + (yI - 4) + '"/>';
      s += '<text x="0" y="' + (yI + 6) + '">gene</text>';
      s += '<line class="tp-ln tp-faint" x1="' + x(ge[0][0]) + '" x2="' + x(Math.max.apply(null, ge.map(function(e) { return e[1]; }))) + '" y1="' + (yI + 3) + '" y2="' + (yI + 3) + '"/>';
      ge.forEach(function(e, k) { if (!rep[k]) s += '<rect class="tp-an" x="' + x(e[0]) + '" y="' + yI + '" width="' + w(e[0], e[1]) + '" height="6" rx="1"/>'; });
      ge.forEach(function(e, k) { if (rep[k]) s += '<rect class="tp-rp" x="' + x(e[0]) + '" y="' + yI + '" width="' + w(e[0], e[1]) + '" height="6" rx="1"/>'; });
    }
    var inTE = function(p) { return te && p >= te[0] && p <= te[1]; }, guides = {}, type = C.type >= 0 ? String(row[C.type]) : '';
    R[4].forEach(function(j) {
      var a = j[0] + o - 1, b = j[1] + o + 1, xa = x(a), xb = x(b), h = Math.min(12, 3 + (xb - xa) / 10), t = inTE(a) || inTE(b);
      s += '<path class="' + (t ? 'tp-ja' : 'tp-jb') + '" d="M' + xa + ' ' + (yM - 1) + ' Q' + ((xa + xb) / 2) + ' ' + (yM - 1 - 2 * h) + ' ' + xb + ' ' + (yM - 1) + '"/>';
      if (t && ge.length && type !== 'te_exonized' && type !== 'te_intron_retained') guides[inTE(a) ? xb : xa] = 1;
    });
    Object.keys(guides).forEach(function(gx) { s += '<line class="tp-guide" x1="' + gx + '" x2="' + gx + '" y1="' + (yM - 1) + '" y2="' + (yI + 7) + '"/>'; });
    var minus = gs === '-', x1 = L + 12, x2 = W - Rr - 12, tp = minus ? x1 : x2, bs = minus ? tp + 5 : tp - 5;
    s += '<line class="tp-ln" x1="' + x1 + '" x2="' + x2 + '" y1="' + yD + '" y2="' + yD + '"/><polygon class="tp-arw" points="' + bs + ',' + (yD - 3) + ' ' + tp + ',' + yD + ' ' + bs + ',' + (yD + 3) + '"/>';
    s += '<text x="' + L + '" y="' + (yD + 3) + '">' + (minus ? '3′' : '5′') + '</text><text x="' + (W - Rr) + '" y="' + (yD + 3) + '" text-anchor="end">' + (minus ? '5′' : '3′') + '</text>';
    s += '</svg>';
    if (R[2] > 3) s += '<div class="tp-small">+' + (R[2] - 3) + ' more models</div>';
    return s;
  }
  function repl(v, row) {
    if (v === null || v === undefined) return '';
    var type = C.type >= 0 ? String(row[C.type]) : '', r = RULE[type];
    if (!r || (v !== 'yes' && v !== 'no')) return esc(v);
    // which exons: from the sketch data (replaced_exons in candidate_shapes.tsv.gz)
    var ex = [], known = false, g = T.geo, i = g && C.mrow >= 0 ? g.idx[row[C.mrow]] : undefined;
    if (i !== undefined) {
      known = true;
      var G = g.genes[row[C.geneId]], chrom = C.locus >= 0 ? String(row[C.locus] || '').split(':')[0] : '';
      if (G) ex = g.rows[i][5].map(function(k) { return chrom + ':' + (G[2][k][0] + G[1]) + '-' + (G[2][k][1] + G[1]); });
    }
    var why = 'Replaced: ' + r[1] + ', from any of the gene\'s transcripts. The exon the TE overlaps does not count.';
    if (v === 'yes') {
      var more = ex.length ? ' Here (orange in Structure):' + ex.map(function(e) { return '<div class="tp-mono">' + esc(e) + '</div>'; }).join('')
        : (known ? ' This row\'s models do not reproduce the call, so no exon is marked.' : '');
      return tip('<span class="tp-rep">yes</span>' + (ex.length ? ' <span class="tp-small">' + ex.length + ' ' + r[0] + (ex.length > 1 ? 's' : '') + '</span>' : ''), why + more);
    }
    return tip('no <span class="tp-small">none lost</span>', why + ' This shape has no such exon.');
  }
  function cluster(v, row) {
    if (v === null || v === undefined || v === '.' || v === '') return '';
    var g = T.geo, c = g && g.clusters[v], head, pop;
    if (!g) { head = ''; pop = ''; }
    else if (!c) { head = '1 row'; pop = 'This row shares no new junction and no transcript model with another matrix row.'; }
    else {
      var nj = {}, nm = {};
      c[2].forEach(function(l) {
        var ja = g.rows[l[0]];
        l[2].forEach(function(k) { nj[(ja[4][k][0] + ja[0]) + '-' + (ja[4][k][1] + ja[0])] = 1; });
        l[3].forEach(function(m) { nm[m] = 1; });
      });
      var nJ = Object.keys(nj).length, nM = Object.keys(nm).length;
      head = c[0] + ' rows' + (nJ || nM ? ' \u00b7 ' + [nJ ? nJ + ' shared junction' + (nJ > 1 ? 's' : '') : '',
        nM ? nM + ' shared model' + (nM > 1 ? 's' : '') : ''].filter(Boolean).join(', ') : '');
      pop = 'Rows are linked when they share a new junction or a transcript model: their reads overlap, so count the cluster once.' +
        c[2].map(function(l) {
          var a = g.f[l[0]], b = g.f[l[1]], ja = g.rows[l[0]], o = ja[0];
          var js = l[2].map(function(k) { var j = ja[4][k]; return (j[0] + o) + '-' + (j[1] + o); });
          return '<div class="tp-link">' + esc(featLabel(a)) + ' ↔ ' + esc(featLabel(b)) +
            (js.length ? '<div>junctions <span class="tp-mono">' + esc(js.join(', ')) + '</span></div>' : '') +
            (l[3].length ? '<div>models <span class="tp-mono">' + esc(l[3].join(', ')) + '</span></div>' : '') + '</div>';
        }).join('') + (c[1] > c[2].length ? '<div class="tp-link">and ' + (c[1] - c[2].length) + ' more linked pairs</div>' : '');
    }
    var sib = C.pairCl >= 0 ? String(row[C.pairCl] || '.').split(',').filter(function(k) { return k !== '.' && k !== v; }) : [];
    var id = '<button type="button" class="tp-cl" data-c="' + q(v) + '" title="List this cluster\'s rows">' + esc(v) + '</button>';
    var out = id + (head ? '<div class="tp-small">' + (pop ? tip(head, pop + ' Click the cluster id to list its rows.') : head) + '</div>' : '');
    if (sib.length) out += '<div class="tp-note">Same gene × TE as ' + esc(sib.join(', ')) + ': separate, no shared junction or model.</div>';
    return out;
  }
  function newj(v) {
    if (v === null || v === undefined || v === '.' || v === '') return '';
    var ks = String(v).split(',');
    return tip('<span class="tp-mono">' + esc(ks[0]) + '</span>' + (ks.length > 1 ? ' <span class="tp-small">+' + (ks.length - 1) + '</span>' : ''),
      ks.length + ' new junction' + (ks.length > 1 ? 's' : '') + ' (chrom:intron start-end:strand):' +
      ks.map(function(k) { return '<div class="tp-mono">' + esc(k) + '</div>'; }).join(''));
  }
  T.special = {};
  T.kids = {};
  T.kidRows.forEach(function(r) { (T.kids[r[T.pairCol]] = T.kids[r[T.pairCol]] || []).push(r); });
  if (C.structure >= 0) T.special[C.structure] = function(v, row) { return v === 'y' && C.mrow >= 0 ? glyph(row[C.mrow], row) : ''; };
  if (C.repl >= 0) T.special[C.repl] = repl;
  if (C.cluster >= 0) T.special[C.cluster] = cluster;
  if (C.newj >= 0) T.special[C.newj] = newj;
  function copyBtn(v, what) { return '<button type="button" class="tp-copy" data-c="' + q(v) + '" aria-label="Copy ' + what + '">Copy</button>'; }
  function moreText(p) { var n = (T.kids[p] || []).length; return n + ' more shape' + (n > 1 ? 's' : ''); }
  T.moreText = moreText;
  if (C.gene >= 0) T.special[C.gene] = function(v, row) {
    var s = strand(row, C.gstrand), gid = C.geneId >= 0 ? row[C.geneId] : '.', kid = row[T.rankCol] > 1;
    var out = (kid && !T.flat ? '<span class="tp-branch">└</span> ' : '') +
      '<span class="tp-gene">' + esc(v) + '</span>' + (s ? ' <span class="tp-small">(' + s + ')</span>' : '');
    if (gid && gid !== '.') out += '<div class="tp-small tp-mono">' + esc(gid) + '</div>';
    if (!kid && !T.flat && T.kids[row[T.pairCol]]) out += '<div><span class="tp-togl" role="button" tabindex="0">▸ ' + moreText(row[T.pairCol]) + '</span></div>';
    return out;
  };
  if (C.te >= 0) T.special[C.te] = function(v, row) {
    var s = strand(row, C.tstrand), sub = [C.tesub, C.tecls, C.tepos].map(function(k) { return k >= 0 ? row[k] : null; })
      .filter(function(x) { return x && x !== '.'; }).join(' · ');
    return '<span class="tp-mono">' + esc(v) + '</span>' + (s ? ' <span class="tp-small">(' + s + ')</span>' : '') +
      (sub ? '<div class="tp-small">' + esc(sub) + '</div>' : '');
  };
  if (C.shape >= 0) T.special[C.shape] = function(v, row) {
    var r = C.repl >= 0 ? repl(row[C.repl], row) : '';
    return esc(v) + (r && r !== '.' ? '<div class="tp-small">' + r + '</div>' : '');
  };
  if (C.found >= 0) T.special[C.found] = function(v) {
    if (!v || v === '.') return '';
    return String(v).split('+').map(function(x) { return '<span class="tp-chip">' + esc(x === 'assembly' ? 'asm' : x) + '</span>'; }).join('');
  };
  if (C.mean >= 0) T.special[C.mean] = function(v, row) {
    var st = C.cm >= 0 ? String(row[C.cm]) : 'in matrix';
    if (st !== 'in matrix' && st !== '.' && st !== 'not run') return '<span class="tp-pill tp-nm">not in count matrix · ' + esc(st) + '</span>';
    return v === null || v === undefined || v === '' ? '' : Number(v).toLocaleString('en-US', {minimumFractionDigits: 1, maximumFractionDigits: 1});
  };
  [C.locus, C.mrowc].forEach(function(k, n) {
    if (k >= 0) T.special[k] = function(v) {
      if (!v || v === '.') return '';
      return '<span class="tp-mono' + (n ? ' tp-rid' : '') + '">' + esc(v) + '</span>' + copyBtn(v, n ? 'matrix row id' : 'locus');
    };
  });
  // other matrix rows, one per line, styled like Matrix row
  [C.shares, C.jshared].forEach(function(k) {
    if (k >= 0) T.special[k] = function(v) {
      if (!v || v === '.') return '';
      return String(v).split(',').map(function(f) { return '<div class="tp-mono tp-rid">' + esc(f) + '</div>'; }).join('');
    };
  });
  if (C.models >= 0) T.special[C.models] = function(v) {
    if (!v || v === '.') return '';
    return String(v).split(',').map(function(m) { return '<span class="tp-mono">' + esc(m) + '</span>'; }).join(' ');
  };
  // the floating explanation box
  function setup() {
    var box = document.createElement('div'); box.className = 'tp-pop'; box.setAttribute('role', 'tooltip'); document.body.appendChild(box);
    function show(el) {
      box.innerHTML = el.getAttribute('data-tip'); box.style.display = 'block';
      var r = el.getBoundingClientRect(), bw = box.offsetWidth, bh = box.offsetHeight;
      var left = Math.max(8, Math.min(r.left, window.innerWidth - bw - 8));
      var top = r.bottom + 6 + bh > window.innerHeight - 8 ? r.top - bh - 6 : r.bottom + 6;
      box.style.left = left + 'px'; box.style.top = Math.max(8, top) + 'px';
    }
    function hide() { box.style.display = 'none'; }
    document.addEventListener('mouseover', function(e) { var t = e.target.closest && e.target.closest('.tp-tip'); if (t) show(t); });
    document.addEventListener('mouseout', function(e) { var t = e.target.closest && e.target.closest('.tp-tip'); if (t) hide(); });
    document.addEventListener('focusin', function(e) { var t = e.target.closest && e.target.closest('.tp-tip'); if (t) show(t); });
    document.addEventListener('focusout', hide);
    window.addEventListener('scroll', hide, true);
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', setup); else setup();
})(window.TEPIPE);
)---")

# Folded shapes are DataTables child rows, built from window.TEPIPE.kids with
# one <td> per visible column, so they line up with the pair's line and stay
# under it whatever the sort. "One line per shape" adds them as ordinary
# rows (every column filter then sees them); export can take every shape.
callback <- DT::JS(r"---(
var T = window.TEPIPE;
// one table, scrolled by its wrapper: DataTables' scrollX draws the header as
// a second table whose widths go stale (fonts loading, column toggles)
$(table.table().node()).wrap('<div class="tp-scroll"></div>');
if (T.geoB64) T.loadGeo(T.geoB64, function() { table.rows().invalidate('data').draw(false); reopen(); });
function kidRows(p) {
  var vis = table.columns().visible().toArray();
  // each column's own classes (right-aligned numbers, pinned columns), so
  // the folded rows line up with the pair's line
  var cls = table.settings()[0].aoColumns.map(function(col) { return col.sClass || ''; });
  return (T.kids[p] || []).map(function(r) {
    var tr = $('<tr class="tp-kid"></tr>');
    for (var c = 0; c < r.length; c++) if (vis[c]) tr.append($('<td></td>').addClass(cls[c]).html(T.cell(c, r[c], r)));
    return tr;
  });
}
function toggleText(row, open) {
  $('.tp-togl', row.node()).text((open ? '▾ ' : '▸ ') + T.moreText(row.data()[T.pairCol]));
}
// Gene and TE insertion stay in view when the table scrolls sideways
function pin() {
  var w = $(table.table().header()).find('tr').last().find('th.tp-pin').first().outerWidth() || 0;
  $(table.table().node()).find('.tp-pin2').css('left', w + 'px');
}
function openRow(row) {
  var d = row.data(); if (!d || d[T.rankCol] > 1 || !T.kids[d[T.pairCol]]) return;
  row.child(kidRows(d[T.pairCol])).show();
  $(row.node()).addClass('tp-open'); toggleText(row, true); pin();
}
function closeRow(row) {
  row.child.hide(); $(row.node()).removeClass('tp-open'); toggleText(row, false);
}
function reopen() {
  table.rows('.tp-open').every(function() { this.child(kidRows(this.data()[T.pairCol])).show(); });
  pin();
}
T.allKids = function() { return T.kidRows; };
T.setFlat = function(on) {
  if (on === T.flat) return;
  table.rows('.tp-open').every(function() { closeRow(this); });
  if (on) table.rows.add(T.allKids());
  else table.rows(function(i, d) { return d[T.rankCol] > 1; }).remove();
  T.flat = on;
  // one line per shape: each pair's lines together, its leading shape first
  if (on) table.order(T.pairOrder);
  table.rows().invalidate('data');
  table.draw();
};
T.setMore = function(on) { table.columns(T.details).visible(on); reopen(); };
T.setGlyph = function(hide) { if (T.cols.structure >= 0) table.column(T.cols.structure).visible(!hide); reopen(); };
table.on('click keydown', 'tbody .tp-togl', function(e) {
  if (e.type === 'keydown' && e.key !== 'Enter' && e.key !== ' ') return;
  e.preventDefault();
  var tr = $(this).closest('tr'); if (tr.hasClass('tp-kid') || T.flat) return;
  var row = table.row(tr); if (row.child.isShown()) closeRow(row); else openRow(row);
});
table.on('click', 'tbody .tp-copy', function() {
  var b = $(this), t = b.attr('data-c');
  var done = function() { b.text('Copied'); setTimeout(function() { b.text('Copy'); }, 1200); };
  if (navigator.clipboard) navigator.clipboard.writeText(t).then(done, function() { b.text('Copy blocked'); });
});
// a cluster id lists that cluster's rows (the search box also opens folded shapes)
table.on('click', 'tbody .tp-cl', function() { table.search($(this).attr('data-c')).draw(); });
table.on('column-visibility.dt', pin);
// a search that matches a folded shape opens its pair
table.on('draw', function() {
  pin();
  var q = table.search().toLowerCase(); if (!q || T.flat) return;
  table.rows({page: 'current'}).every(function() {
    var d = this.data(); if (d[T.foldCol] && String(d[T.foldCol]).toLowerCase().indexOf(q) >= 0 && !this.child.isShown()) openRow(this);
  });
});
)---")

# copy / CSV / Excel: the lines the filters keep, or every shape when the
# export switch says so (the folded shapes are added for the export, then
# removed)
export_btn <- function(kind) {
    list(extend = kind, exportOptions = list(columns = ":not(.tp-helper)"),
         action = DT::JS(sprintf(
             "function(e, dt, node, config) {
                var T = window.TEPIPE, tmp = T.exportAll && !T.flat;
                if (tmp) T.setFlat(true);
                $.fn.dataTable.ext.buttons.%s.action.call(this, e, dt, node, config);
                if (tmp) T.setFlat(false);
              }", c(copy = "copyHtml5", csv = "csvHtml5", excel = "excelHtml5")[[kind]])))
}
switch_btn <- function(text_off, text_on, js_set, class = "") {
    # extend = "": a plain button (DT's R side needs the field on every button)
    list(extend = "", text = text_off, className = class, action = DT::JS(sprintf(
        "function(e, dt, node) {
           var on = !$(node).hasClass('tp-on'); $(node).toggleClass('tp-on', on);
           dt.button(node).text(on ? %s : %s);
           %s(on);
         }", jsonlite::toJSON(text_on, auto_unbox = TRUE),
        jsonlite::toJSON(text_off, auto_unbox = TRUE), js_set)))
}
# view switches, then the export group (its scope switch and the three exports)
buttons <- c(
    if (have_cm) list(switch_btn("Hide structure", "Show structure", "window.TEPIPE.setGlyph")),
    list(switch_btn("More details", "Fewer details", "window.TEPIPE.setMore"),
         switch_btn("One line per shape", "One line per pair", "window.TEPIPE.setFlat"),
         list(extend = "", text = "Export", className = "tp-exp-label", action = DT::JS("function() {}")),
         switch_btn("Lines shown", "All shapes", "(function(on){window.TEPIPE.exportAll = on;})"),
         export_btn("copy"), export_btn("csv"), export_btn("excel"))
)

n_pairs <- nrow(heads)
widget <- DT::datatable(
    heads,
    container = sketch,
    rownames = FALSE,
    # escaped by window.TEPIPE.cell (the display renderer for every column)
    escape = FALSE,
    filter = "top",
    extensions = "Buttons",
    callback = callback,
    options = list(
        pageLength = 25,
        lengthMenu = list(c(25, 50, 100, 500, -1), c("25", "50", "100", "500", "All")),
        order = list(list(col0("Pair score"), "desc"), list(col0("Gene"), "asc"),
                     list(col0("TE insertion"), "asc")),
        # Large-table performance: deferRender skips per-row work until a
        # row is actually displayed; autoWidth off skips DataTables'
        # automatic column-width measurement pass across every row/column.
        deferRender = TRUE,
        autoWidth = FALSE,
        columnDefs = list(
            list(visible = FALSE, targets = idx(c(always_hidden, details))),
            list(className = "tp-helper", targets = idx(intersect(c(" ", ".pair", ".rank", ".folded",
                                                                     "Structure"), colnames(df)))),
            list(className = "tp-pin", targets = col0("Gene")),
            list(className = "tp-pin tp-pin2", targets = col0("TE insertion")),
            list(orderable = FALSE, searchable = FALSE, targets = idx(intersect("Structure", colnames(df)))),
            list(className = "dt-right", targets = idx(intersect(c(
                "Pair score", "Score", "CR reads", "SJ reads", "Samples", "Mean count",
                "Chimera-specific reads", "Antisense on gene exons"), colnames(df)))),
            list(targets = "_all", render = DT::JS(
                "function(d, t, r, m) { return t === 'display' ? window.TEPIPE.cell(m.col, d, r) : d; }"))
        ),
        dom = "Blfrtip",
        buttons = buttons
    )
)

header <- htmltools::div(
    class = "tp-head",
    htmltools::h1("TEpipe · gene-TE chimera candidates"),
    htmltools::div(class = "tp-count", sprintf("%s gene-TE pairs, %s shapes",
                          format(n_pairs, big.mark = ","), format(nrow(df), big.mark = ","))),
    htmltools::tags$details(class = "tp-help",
    htmltools::tags$summary("Navigation help"),
    htmltools::p(
        "One line per pair: its count-matrix shape with the most reads, or its",
        "strongest shape when none has a matrix row. Click \"▸ N more shapes\" under",
        "the gene for the pair's other shapes; \"One line per shape\" lists them all",
        "as rows. Columns come in groups (Pair, Shape, Evidence, Expression, Locus,",
        "IDs); Gene and TE insertion stay in view when you scroll sideways. \"More",
        "details\" shows every other column. Score is each shape's own; pairs",
        "are ordered by their best shape's Score (hover a header for what a column",
        "means). It ranks each pair's own evidence and is not a verdict. The search",
        "box also finds folded shapes and any id: gene ids, matrix rows (CHIM:...),",
        "model ids, junctions, clusters (click a cluster id to list its rows).",
        "Dotted cells explain themselves on hover. Export: Copy, CSV and Excel take",
        "the lines shown, or every shape with \"All shapes\"."),
    htmltools::p(class = "tp-src", htmltools::code(candidates_path)),
    htmltools::div(
    class = "tp-legend",
    htmltools::div(htmltools::strong("Count matrix:"), if (have_cm) paste(
        "in matrix, or why the shape has no row: annotated (the GENCODE transcript",
        "already counts it) ·", sprintf("in < %d samples", min_samples),
        "(count_matrix.min_samples) · antisense, not TE-initiated / no assembled",
        "transcript (modelled from assembled transcripts only) · no model (its",
        "junctions do not make a full exon chain).") else
        "not run in this pipeline run (count_matrix.enabled: false)."),
    htmltools::div(htmltools::strong("Mean count"), "is the salmon count of the shape's",
        "matrix row, mean over samples: the whole transcript model, so it includes",
        "reads on the gene's own exons. Chimera-specific reads counts only",
        "fragments spliced across one of the chimera's new junctions, which only",
        "chimeras with that junction can produce. A read counts for every row",
        "that has its junction (marked \"shared\"), while salmon gives it to one,",
        "so a shared row can show more chimera-specific reads than its mean count.",
        "Rows that share a junction or a model form one Chimera cluster: count",
        "significant rows once per cluster.",
        "Gene, TE and Shape locus are ready to paste into IGV."),
    if (have_cm) htmltools::div(htmltools::strong("Structure:"),
        "the shape's matrix row, genome left to right:",
        htmltools::span(class = "tp-sw", style = "background:var(--te)"), "model exon inside the TE",
        htmltools::span(class = "tp-sw", style = "background:var(--gx)"), "other model exon",
        htmltools::span(class = "tp-sw", style = "background:var(--an)"), "gene exons, all transcripts merged",
        htmltools::span(class = "tp-sw", style = "background:var(--rp)"), "gene exon the shape replaces.",
        "Arcs: new junctions (pink when one end is in the TE). Dashed line: where the TE",
        "junction joins the gene; the exons it replaces lie on the TE's side of it.",
        "5\u2032 \u25b8 3\u2032: direction of transcription."),
    htmltools::div(htmltools::strong("Acronyms:"), "TE = transposable element; cr =",
        "chimeric-reads screen (STAR), sj = SJ.out.tab screen (STAR), assembly =",
        "StringTie screen. A blank CR or SJ cell: that screen did not find the shape.")
)))

font_face <- function(file, family, weight) {
    sprintf("@font-face{font-family:'%s';font-weight:%d;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,%s) format('woff2');}",
            family, weight, jsonlite::base64_enc(readBin(file, "raw", file.info(file)$size)))
}
# IBM Plex, embedded (workflow/resources/fonts): the page fetches nothing
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
font_dir <- file.path(dirname(normalizePath(sub("^--file=", "", script_arg[1]))), "..",
                      "resources", "fonts")
fonts <- if (dir.exists(font_dir)) paste0(
    font_face(file.path(font_dir, "ibm-plex-sans-latin-400-normal.woff2"), "IBM Plex Sans", 400),
    font_face(file.path(font_dir, "ibm-plex-sans-latin-600-normal.woff2"), "IBM Plex Sans", 600),
    font_face(file.path(font_dir, "ibm-plex-mono-latin-400-normal.woff2"), "IBM Plex Mono", 400)
) else ""

css <- paste0(fonts, "
:root { --bg:#f7f8f7; --panel:#ffffff; --fg:#1d2320; --muted:#5d6862; --line:#dfe4e1; --line2:#eef1ef;
  --accent:#1f6f5c; --accent-soft:#e2f0eb; --child:#f4f7f5; --out:#8a5a14; --out-soft:#f7ecda;
  --te:#b0417f; --gx:#2f6f9f; --an:#a9b3bd; --rp:#c8661a;
  --sans:'IBM Plex Sans',-apple-system,'Segoe UI','Helvetica Neue',Helvetica,Arial,sans-serif;
  --mono:'IBM Plex Mono',ui-monospace,SFMono-Regular,Menlo,monospace; }
@media (prefers-color-scheme: dark) { :root { --bg:#131715; --panel:#1a1f1c; --fg:#e4e9e6; --muted:#9aa6a0;
  --line:#2d3531; --line2:#232a26; --accent:#6cc4a8; --accent-soft:#1f3a31; --child:#161b18;
  --out:#e0b36a; --out-soft:#3a2e1b; --te:#e07ab4; --gx:#6aa9d8; --an:#56606a; --rp:#e8944f;
  color-scheme: dark; } }
html, body { background: var(--bg) !important; color: var(--fg); }
body { margin: 0; padding: 24px max(16px, 2vw) 40px; font-family: var(--sans); font-size: 14px; line-height: 1.45; }
body, table.dataTable, .dataTables_wrapper { font-family: var(--sans) !important; color: var(--fg); }
.tp-head { display: grid; gap: 6px; max-width: 1280px; margin-bottom: 14px; }
.tp-head h1 { font-size: 24px; font-weight: 600; margin: 0; }
.tp-count { color: var(--muted); font-size: 14px; }
.tp-help summary { cursor: pointer; color: var(--accent); font-size: 13px; width: max-content; }
.tp-help[open] { display: grid; gap: 8px; }
.tp-help[open] summary { margin-bottom: 2px; }
.tp-head p { margin: 0; color: var(--muted); max-width: 90ch; }
.tp-tag { font-family: var(--mono); font-size: 11px; letter-spacing: .06em; text-transform: uppercase; color: var(--muted); }
.tp-src code { font-family: var(--mono); font-size: 12px; }
.tp-legend { display: grid; gap: 6px; color: var(--muted); font-size: 13px; max-width: 90ch; }
.tp-legend strong { color: var(--fg); font-weight: 600; }
.dataTables_wrapper .dt-buttons { display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 10px; }
.dataTables_wrapper .dt-buttons .dt-button { font: inherit; font-size: 13px; margin: 0; padding: 6px 12px;
  border: 1px solid var(--line) !important; border-radius: 6px !important; background: var(--panel) !important;
  color: var(--fg) !important; box-shadow: none !important; }
.dataTables_wrapper .dt-buttons .dt-button:hover { background: var(--line2) !important; }
.dataTables_wrapper .dt-buttons .dt-button.tp-on { background: var(--accent-soft) !important; color: var(--accent) !important;
  border-color: var(--accent) !important; font-weight: 600; }
.dataTables_wrapper .dataTables_filter input, .dataTables_wrapper .dataTables_length select,
table.dataTable thead input, table.dataTable thead select { font: inherit; font-size: 13px; padding: 5px 8px;
  border: 1px solid var(--line); border-radius: 6px; background: var(--panel); color: var(--fg); }
.dataTables_wrapper .dataTables_info, .dataTables_wrapper .dataTables_length,
.dataTables_wrapper .dataTables_filter { color: var(--muted) !important; font-size: 13px; }
.tp-scroll { clear: both; overflow-x: auto; border: 1px solid var(--line); border-radius: 8px; background: var(--panel); margin: 6px 0; }
table.dataTable.tp-table { width: auto !important; margin: 0 !important; }
table.dataTable { border-collapse: collapse !important; font-size: 13px; background: var(--panel); }
table.dataTable thead th { background: var(--panel); color: var(--muted); font-size: 12px; font-weight: 600;
  border-bottom: 1px solid var(--line) !important; padding: 8px 10px !important; white-space: nowrap; }
table.dataTable thead td { background: var(--panel); border-bottom: 1px solid var(--line) !important; }
table.dataTable tbody td { padding: 7px 10px !important; border-top: 1px solid var(--line2) !important;
  white-space: nowrap; font-variant-numeric: tabular-nums; }
table.dataTable tbody tr { background: var(--panel) !important; color: var(--fg); }
table.dataTable.hover tbody tr:hover, table.dataTable tbody tr:hover > td { background: var(--line2) !important; }
table.dataTable tbody tr.tp-kid td { background: var(--child) !important; }
th.tp-band { font-size: 10.5px !important; letter-spacing: .08em; text-transform: uppercase; color: var(--fg) !important;
  background: var(--line2) !important; border-left: 1px solid var(--line); padding: 4px 10px !important; }
.tp-pin { position: sticky; left: 0; z-index: 2; background: var(--panel); }
table.dataTable tbody tr.tp-kid td.tp-pin { background: var(--child) !important; }
table.dataTable thead th.tp-pin { z-index: 3; }
.tp-pin2 { box-shadow: inset -1px 0 0 var(--line), 6px 0 8px -6px rgba(0,0,0,.18); }
.tp-togl { cursor: pointer; color: var(--accent); font-size: 12px; font-weight: 600; }
.tp-togl:focus-visible, .tp-cl:focus-visible, .tp-copy:focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; }
.tp-chip { display: inline-block; font-family: var(--mono); font-size: 11px; border: 1px solid var(--line);
  border-radius: 4px; padding: 0 5px; margin-right: 3px; }
.tp-pill.tp-nm { background: var(--line2); color: var(--muted); }
.tp-cl { font: inherit; font-family: var(--mono); font-size: 12px; background: none; border: 0; padding: 0;
  color: var(--fg); border-bottom: 1px dotted var(--muted); cursor: pointer; }
.tp-copy { font: inherit; font-size: 11px; margin-left: 6px; padding: 0 6px; border: 1px solid var(--line);
  border-radius: 4px; background: var(--panel); color: var(--muted); cursor: pointer; }
.tp-rid { font-size: 11.5px; color: var(--muted); }
.dataTables_wrapper .dt-buttons .dt-button.tp-exp-label { margin-left: 12px !important; border: 0 !important;
  border-left: 1px solid var(--line) !important; border-radius: 0 !important; background: none !important;
  color: var(--muted) !important; font-size: 11px; text-transform: uppercase; letter-spacing: .06em; cursor: default; }
.tp-branch { color: var(--muted); font-weight: 400; padding-left: 4px; }
.tp-pill { display: inline-block; font-size: 11px; padding: 1px 8px; border-radius: 999px; white-space: nowrap; }
.tp-in { background: var(--accent-soft); color: var(--accent); font-weight: 600; }
.tp-out { background: var(--out-soft); color: var(--out); }
.tp-mono { font-family: var(--mono); font-size: 12px; }
.tp-gene { font-weight: 600; }
.tp-muted { color: var(--muted); font-style: italic; }
.tp-shared { display: inline-block; font-size: 10px; padding: 0 6px; margin-right: 4px; border-radius: 999px;
  background: var(--out-soft); color: var(--out); font-weight: 600; cursor: help; }
.tp-g { display: block; }
.tp-g text { fill: var(--muted); font-size: 9px; font-family: var(--sans); }
.tp-g .tp-ln { stroke: var(--muted); stroke-width: 1; } .tp-g .tp-faint { opacity: .5; }
.tp-g .tp-gx { fill: var(--gx); } .tp-g .tp-tx { fill: var(--te); } .tp-g .tp-an { fill: var(--an); }
.tp-g .tp-rp { fill: var(--rp); } .tp-g .tp-sep { stroke: var(--line); }
.tp-g .tp-ja { fill: none; stroke: var(--te); stroke-width: 1; }
.tp-g .tp-jb { fill: none; stroke: var(--gx); stroke-width: .8; opacity: .7; }
.tp-g .tp-guide { stroke: var(--fg); stroke-width: .8; stroke-dasharray: 2 2; opacity: .55; }
.tp-g .tp-arw { fill: var(--muted); }
.tp-small { color: var(--muted); font-size: 11.5px; }
.tp-rep { color: var(--rp); font-weight: 600; }
.tp-note { color: var(--rp); font-size: 11.5px; white-space: normal; max-width: 240px; margin-top: 2px; }
.tp-tip { cursor: help; border-bottom: 1px dotted var(--muted); }
.tp-tip:focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; }
.tp-pop { display: none; position: fixed; z-index: 1000; max-width: 380px; padding: 8px 10px; border-radius: 6px;
  background: var(--fg); color: var(--bg); font-size: 12px; line-height: 1.45; white-space: normal;
  box-shadow: 0 2px 10px rgba(0,0,0,.2); }
.tp-pop .tp-mono { font-size: 11.5px; } .tp-pop .tp-link { margin-top: 5px; }
.tp-legend .tp-sw { display: inline-block; width: 16px; height: 7px; border-radius: 2px; vertical-align: middle; margin: 0 4px 0 8px; }
.dataTables_wrapper .dataTables_paginate .paginate_button { color: var(--fg) !important; border-radius: 6px; }
.dataTables_wrapper .dataTables_paginate .paginate_button.current { background: var(--accent-soft) !important;
  color: var(--accent) !important; border: 1px solid var(--accent) !important; }
")

widget <- htmlwidgets::prependContent(widget, htmltools::tags$script(htmltools::HTML(js_cfg)),
                                      htmltools::tags$style(htmltools::HTML(css)), header)

htmlwidgets::saveWidget(widget, out_html, selfcontained = TRUE,
                         title = "Gene-TE chimera candidates")
cat(sprintf("chimera candidates explorer: %d pairs, %d shapes -> %s\n",
            n_pairs, nrow(df), out_html))
