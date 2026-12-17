# The count matrix: genes, chimeras and TE copies

On by default (`count_matrix.enabled: false` skips it). TEpipe builds a transcript
model for each new chimera call (`novel`, `extended`, antisense
`te_initiated`) seen in at least `count_matrix.min_samples` samples (2 by
default): junction reads in that many samples, or an assembled transcript
expressed there. It maps the reads once more with the same STAR settings onto
GENCODE + the models + every TE copy, and salmon assigns each read to one of
them. This costs a second STAR index (about 30 GB on disk for mouse, deleted
afterwards) and one more STAR pass per sample.

With fewer samples than `count_matrix.min_samples`, no chimera call qualifies,
and the matrix holds genes and TE copies only (the run log says so). It is
skipped, with a warning, when `chimera.chimeric_reads.enabled` is false: the
models come from the candidates table that screen builds; and with an
external STAR index (`star.build_index: false`) when `ref.fasta` is not set,
since its own index needs the genome FASTA.

Output, in `results/count_matrix/`:

| File | Contents |
|---|---|
| `counts_matrix.tsv.gz` | one row per gene, chimera shape, TE-initiated transcript and TE copy; one column per sample |
| `features.tsv.gz` | what each row is (below) |
| `chimera_novel_reads_matrix.tsv.gz` | for the chimera and TETX rows, only the fragments touching the new part. Includes fragments that only overlap a new stretch: pre-mRNA, the TE copy's own transcription |
| `chimera_specific_reads_matrix.tsv.gz` | the same rows: only fragments spliced across one of the row's new junctions, which only chimeras with that junction can produce. A fragment counts for every row with its junction (`junction_shared_with` in `candidate_shapes.tsv.gz`). 0 for rows with no new junction (`new_splices` 0 in `features.tsv.gz`: extensions, retained introns) |
| `candidate_shapes.tsv.gz` | every shape in `results/chimera/candidates.tsv.gz` (and every TETX row): its matrix row, or why it has none (`annotated`, `antisense_not_te_initiated`, `no_assembled_transcript`, `below_min_samples`, `no_model`), its mean count, its reads over the new part and its chimera-specific reads, the rows it shares a model or a new junction with, its `chimera_cluster`, its `new_junctions` and `replaced_exons` (as in `features.tsv.gz`), and the model's locus. The candidates explorer reads it |
| `reference/chimera_models.bed` | the transcript models as BED12 (name `<row>\|<model_id>`), for IGV |

## Rows

| `kind` | Row name | What it is |
|---|---|---|
| `gene` | `ENSMUSG…` (the GTF gene_id) | every annotated gene, summed over its transcripts |
| `chimera` | `CHIM:<gene>:<te>:<type>:<status>:replaces_exons` or `…:keeps_exons` | one new gene-TE shape; status `novel`, `extended`, or `antisense` (a transcript starting in the TE and running opposite the gene) |
| `te_transcript` | `TETX:<te_id>` | a spliced transcript the assembly found starting in a TE, with no gene; the gene-less counterpart of a `te_initiated` chimera |
| `te` | `TE:<te_id>:<subfamily>:<family>:<class>` | one annotated TE copy, unspliced |

`replaces_exons` or `keeps_exons` says whether the chimera leaves out exons
of its gene. The exons are every transcript's in the annotation
(`exons.bed`), and the exon the TE itself overlaps does not count:

| Type | Replaced exons |
|---|---|
| `te_initiated` | every gene exon wholly upstream of the exon the TE splices into (a TE in intron 3 spliced to exon 4 replaces exons 1-3) |
| `te_terminated` | every gene exon wholly downstream of the exon that splices into the TE |
| `te_exonized` | gene exons in the introns on either side of the TE exon |

`features.tsv.gz` lists them (`replaced_exons`, 1-based; `none` for a
`keeps_exons` row; `.` when the row's models do not reproduce its call: an
assembled transcript whose TE overlaps several exons can be typed on another
one). `new_junctions` lists each chimera row's new junctions as
`chrom:intron_start-intron_end:strand`, 1-based intron coordinates as STAR's
`SJ.out.tab` writes them: the same key in any run on the same reference.

Each read is counted once, except that an assembled transcript carrying two
shapes counts towards both (`n_shared_targets`). Stacking the TElocal and
chimera matrices instead counts a chimera's reads in its gene row too. Reads
that fit no gene, model or TE copy (intronic, intergenic) are not counted.

`features.tsv.gz` annotates each row: gene name, TE subfamily / family /
class, and for chimera rows the classification plus the candidate's TE
position, distance, orientation, mappability, screens and evidence score. For
an antisense row, `antisense_overlap_frac` is the share of the transcript on
the gene's exons: on an unstranded library salmon cannot tell those reads from
the gene's.

**`TE:` rows are not TE expression.** A fragment counts towards a TE copy only
if it lies wholly inside it. Fragments that run from an intron or exon into
the TE fit neither, and are left out. Short copies (SINEs) keep almost no
reads. These rows are there so reads inside TEs do not inflate the gene and
chimera rows. For TE expression per copy or family, use `results/telocal/` or
`results/tecount/`.

## Which counts to test

**A chimera row is an isoform estimate.** Its model is mostly the gene's own
exons (`novel_fraction` in `features.tsv.gz`; the median is 7-36% depending on
the type), so its count can change because the gene changes, not the chimera.
`chimera_novel_reads_matrix.tsv.gz` has, for the same rows, only the
fragments touching the new part (the TE exon, an extension, a retained intron
or a new splice), which the gene's annotated transcripts cannot explain. Not
all of them are the chimera's: a fragment that only overlaps a new stretch can
be pre-mRNA running into an intron or the TE copy's own transcription.
`chimera_specific_reads_matrix.tsv.gz` keeps only the fragments spliced across
a new junction, which only chimeras with that junction can produce: fewer
reads, but no pre-mRNA or TE background. Rows with no new junction
(`new_splices` 0) have none. A fragment counts for every row that has its
junction, while salmon gives it to one transcript; so a row whose junction is
also in another row (`junction_shared_with`) can have more chimera-specific
reads than salmon reads, and the two rows are not independent tests.
`chimera_cluster` (in `features.tsv.gz` and `candidate_shapes.tsv.gz`) links
rows that share a new junction or a transcript model, through chains: likely
the same chimeric RNA seen as different shapes. Test rows as they are, but
count significant rows once per cluster (for example, report the row with the
lowest FDR and list the others under it).

- *Does the chimera change?* Test `chimera_novel_reads_matrix.tsv.gz`
  (DESeq2 or edgeR, `~ group`), with size factors or library sizes from the
  whole `counts_matrix.tsv.gz`. It counts reads directly, so it does not move
  when only the gene changes, and does not depend on how salmon splits reads
  the chimera shares with the gene's isoforms: that split can differ between
  two runs on the same reads, most for chimera rows. With short single-end
  reads fewer fragments reach the new part, and the salmon rows divided by
  their overdispersion (below) find more changes.
- *Does it change apart from its gene?* Test the chimera row against its gene
  row: both rows' counts per sample, with a factor `kind` (`gene` or
  `chimera`, the `kind` column of `features.tsv.gz`) saying which row each
  count is from, `~ sample + kind + group:kind` (DEXSeq's model), the
  `group:kind` term: a change in the chimera's share of its gene between
  groups. Splice-usage tests that compare a feature with the gene's total
  (edgeR `diffSpliceDGE`, DEXSeq on transcripts) include the chimera in that
  total and miss changes in a chimera that carries most of its gene's reads.
- To test the salmon rows themselves, set
  `count_matrix.salmon_extra: "--numGibbsSamples 30"` and divide the counts by
  their quantification overdispersion (edgeR `catchSalmon` on
  `results/count_matrix/salmon/<sample>`, the chimera row = its models).
  Undivided salmon rows give more false changes.
