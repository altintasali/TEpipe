# TEpipe

![CI](https://img.shields.io/github/actions/workflow/status/altintasali/TEpipe/ci.yml?label=CI)
![License](https://img.shields.io/github/license/altintasali/TEpipe?color=blue)
![Platform](https://img.shields.io/badge/platform-Python-blue)
![Version](https://img.shields.io/badge/version-0.16.0-blue)

*Formerly TEtranscripts-pipe.*

**TEpipe finds TE-gene chimeras in RNA-seq.** One Snakemake run takes FASTQ
files to gene + transposable element (TE) counts
([TEcount](https://github.com/mhammell-laboratory/TEtranscripts) per family,
TElocal per copy) and to gene-TE chimeric transcripts from three independent
screens, all summarised in one MultiQC report.

```mermaid
flowchart LR
    reads["Raw reads"] --> trim["Trim (optional)"]
    trim --> align["STAR alignment"]
    align --> quant["Gene + TE quantification<br/>(TEcount / TElocal)"]
    align --> rdev["Chimeras: split reads"]
    align --> asm["Chimeras: assembly<br/>(2nd STAR pass + StringTie)"]
    align --> sjdev["Chimeras: splice junctions"]
    rdev --> cand["Gene-TE candidates<br/>(evidence + one score)"]
    asm --> cand
    sjdev --> cand
    quant --> report["MultiQC report"]
    cand --> report
```

*(Simplified: every rule and optional stage is in the
[full pipeline flowchart](https://github.com/altintasali/TEpipe/wiki/Full-Pipeline-Flowchart).)*

## Install

Pre-built environment (recommended; Linux x86_64, needs only `bash`/`curl`/`tar`):

```bash
git clone https://github.com/altintasali/TEpipe.git && cd TEpipe
./workflow/scripts/install-env.sh          # latest release into ~/software/tepipe-env
source workflow/scripts/activate-env.sh
```

Or with conda: `conda env create -f workflow/environment.yaml && conda activate tepipe`.
Custom install paths, pinned releases and upgrading: [Installation](https://github.com/altintasali/TEpipe/wiki/Installation).

## Quick start

```bash
snakemake --configfile config/test.yaml -n           # dry run: prints the plan
snakemake --configfile config/test.yaml --cores 4    # tiny bundled test dataset

cp config/config.example.yaml input/config.yaml      # your analysis
cp config/samples.example.csv input/samples.csv      # (input/ is gitignored)
# edit both: reference paths in config.yaml, one row per sample in samples.csv
snakemake --cores 16
```

The sample sheet has `sample`, `fastq_1`, `fastq_2`, `strandedness` and
`condition` columns; an nf-core/rnaseq sample sheet works as-is.

## What you get

- **Gene + TE counts:** `results/tecount/` (per TE family) and
  `results/telocal/` (per TE copy). Each has a `counts_matrix.tsv.gz` ready for
  DESeq2 or edgeR.
- **Chimera candidates:** `results/chimera/candidates.tsv.gz` lists every
  gene-TE chimera, one row per shape (below), with the evidence from all
  screens, sorted by `evidence_score`
  (junction reads, samples, assembled transcript and its TE coverage; see
  `docs/chimera-evidence.md`). `candidates_explorer.html` is the same table,
  searchable and sortable in the browser.
- **Chimera counts:** `gene_te_chimera_counts_matrix.tsv.gz` in
  `results/chimera/assembly/` and `results/chimera/splice_junctions/`, one
  column per sample, also ready for differential analysis with DESeq2 or edgeR.
- **One matrix for genes, chimeras and TE loci** (`count_matrix.enabled`, off
  by default): `results/count_matrix/counts_matrix.tsv.gz` has a row per gene,
  per new chimera shape (`CHIM:<gene>:<te>:<type>:<status>:replaces_exons` or
  `:keeps_exons`; status `novel`, `extended`, or `antisense` for a transcript
  starting in the TE and running opposite the gene), per TE-initiated
  transcript with no gene (`TETX:<te_id>`) and per TE copy
  (`TE:<te_id>:<subfamily>:<family>:<class>`), and counts each
  read once -- except that an assembled transcript carrying two shapes counts
  towards both (`n_shared_targets`). Stacking the TElocal and chimera
  matrices above instead counts a chimera's reads in its gene row too.
  `features.tsv.gz` annotates each row: gene name, TE subfamily / family /
  class, and for chimera rows the classification below plus the candidate's
  TE position, distance, orientation, mappability, screens and evidence score.
  For an antisense row, `antisense_overlap_frac` is the share of the
  transcript on the gene's exons: on an unstranded library salmon cannot tell
  those reads from the gene's.
  **A chimera row is an isoform estimate.** Its model is mostly the gene's
  own exons (`novel_fraction`, the second column after `kind` in
  `features.tsv.gz`; the median is 7-36% depending on the type), so its count
  can change because the gene changes, not the chimera.
  `chimera_novel_reads_matrix.tsv.gz` has, for the same rows, only the
  fragments touching the new part (the TE exon, an extension, a retained
  intron or a new splice), which the gene's annotated transcripts cannot
  explain. Which counts to test depends on the question:
  - *Does the chimera change?* Test `chimera_novel_reads_matrix.tsv.gz`
    (DESeq2 or edgeR, `~ group`), with size factors or library sizes from
    the whole `counts_matrix.tsv.gz`. It counts reads directly, so it does
    not move when only the gene changes, and does not depend on how salmon
    splits reads the chimera shares with the gene's isoforms: that split can
    differ between two runs on the same reads, most for chimera rows. With
    short single-end reads fewer fragments reach the new part, and the
    salmon rows divided by their overdispersion (below) find more changes.
  - *Does it change apart from its gene?* Test the chimera row against its
    gene row: both rows' counts per sample, with a factor `kind` (`gene` or
    `chimera`, the `kind` column of `features.tsv.gz`) saying which row each
    count is from, `~ sample + kind + group:kind` (DEXSeq's model), the
    `group:kind` term: a change in the chimera's share of its gene between
    groups. Splice-usage tests that compare
    a feature with the gene's total (edgeR `diffSpliceDGE`, DEXSeq on
    transcripts) include the chimera in that total and miss changes in a
    chimera that carries most of its gene's reads.
  - To test the salmon rows themselves, set
    `count_matrix.salmon_extra: "--numGibbsSamples 30"` and divide the
    counts by their quantification overdispersion (edgeR `catchSalmon` on
    `results/count_matrix/salmon/<sample>`, the chimera row = its models).
    Undivided salmon rows give more false changes.
- **QC report:** `results/qc/multiqc_report.html` with alignment,
  strandedness, sample PCA/clustering, chimera summaries and tool versions.

TEpipe does **not** run differential expression and does **not** score or rank
chimeras: candidates are evidence to sort, filter and check by eye.

## The three chimera screens

| Screen | Tool | Catches | Misses |
|---|---|---|---|
| Split reads (`chimera.chimeric_reads`) | STAR chimeric output | a read split between a gene and a TE; needs no annotation | chimeras spliced through a normal intron |
| Assembly (`chimera.assembly`) | StringTie on its own STAR pass | whole transcripts: where the TE sits | transcripts with too few reads |
| Splice junctions (`chimera.splice_junctions`) | STAR `SJ.out.tab` | exact TE-exon joins; GT...AG gives the strand | the rest of the transcript |

Every call is classified the same way by all three screens:

| Column | Values | Answers |
|---|---|---|
| `chimera_type` | `te_initiated`, `te_exonized`, `te_terminated`; from assembly also `te_intron_retained` (the TE lies in an intron kept between two GTF splices) and `te_only` (an unspliced transcript in a TE) | what the TE does in the transcript |
| `chimera_status` | `novel`, `extended`, `annotated`, `antisense` | is it new (below) |
| `replaces_gene_exons` | `yes`, `no` | does the TE take the place of gene exons (skipping the gene's first exons, internal ones or last ones), or is every gene exon kept |
| `splice_site` | `in_te`, `near_te` | is the splice joining the TE side to the gene inside the TE, or in the same new exon a few hundred bp away |

`chimera_status` asks two questions about the TE exon: is every splice
joining it to the gene a GTF intron, and is its TE sequence already in an
annotated exon? Yes to both is `annotated`; a new splice is `novel`. Known
splices with new TE sequence are `novel` for an internal exon (a
`te_intron_retained` call) and `extended` for a first or last exon whose end
runs past the annotated one into the TE: a longer UTR or an earlier start, or
read-through and pre-mRNA stretching the assembled end. `annotated` calls get
no chimera row in the count matrix; their reads stay on the gene. The
junction screens see splices only, so they never call `extended` or
`te_intron_retained`: those two rest on the assembled transcript alone. A
`te_intron_retained` row also takes pre-mRNA reads that cover the intron.

The assembly screen reports every exon of an assembled transcript that holds
a TE, so one transcript can give several rows (a TE start, a retained intron,
a TE in the 3' UTR). A last exon that runs past the annotated end is split:
a TE in the annotated part is `annotated`, the TE at the new 3' end
`extended`. `te_bidirectional` in the candidates table marks a TE copy that
starts transcripts on both strands (a sense `te_initiated` row and an
antisense one), e.g. an LTR promoter firing both ways.

A chimera's shape is its gene, TE, type, status and `replaces_gene_exons`;
two shapes of one gene-TE pair are separate rows in the tables and matrices.

Rows with `shape_found_by` = `assembly` (no junction screen saw that shape)
are the least certain. Every `extended` and `te_intron_retained` row is
one, along with assembly-only `te_exonized` and `te_terminated` rows.
StringTie builds them from coverage, so pre-mRNA, read-through and isoform
noise can produce them. They are reported and counted like every other row.
For a stricter list, drop rows whose `shape_found_by` is `assembly`.
`assembly_te_cov_vs_intron` helps rank them: depth over the TE divided by
the gene's nearby intronic depth. Near 1, the TE is covered no more than
pre-mRNA covers the introns; such calls are confirmed by long reads far less
often than calls well above it.

How the screens work and
how to read their output: [Chimera Detection](https://github.com/altintasali/TEpipe/wiki/Chimera-Detection)
and [Interpreting Your Results](https://github.com/altintasali/TEpipe/wiki/Interpreting-Your-Results).

## Examples

**From a folder of FASTQs, in one command.** The `tepipe` CLI writes the config
and sample sheet for you, then runs snakemake:

```bash
workflow/scripts/tepipe run --fasta genome.fa.gz --gtf genes.gtf.gz \
    --te-gtf te.gtf.gz --reads fastq/ --cores 16
```

**On a SLURM cluster.** Each rule runs as its own job
([HPC and SLURM](https://github.com/altintasali/TEpipe/wiki/HPC-and-SLURM)):

```bash
workflow/scripts/tepipe run --config input/config.yaml --profile workflow/profiles/slurm
```

**TE quantification only.** In `input/config.yaml`, set `enabled: false`
under all three screens: `chimera.chimeric_reads`, `chimera.assembly` and
`chimera.splice_junctions`.

**Faster chimera screen.** The assembly screen costs a second STAR pass
(about twice the alignment time and peak disk). It pays off on well-annotated
genomes such as human and mouse. On poorly annotated TEs, or to save time, set
`chimera.assembly.enabled: false` and keep the other two screens.

**Genes, chimeras and TE loci in one count matrix.** Set
`count_matrix.enabled: true`. TEpipe builds a transcript model for each new
call (`novel`, `extended`, antisense `te_initiated`) seen in at least
`count_matrix.min_samples` samples (2 by default): junction reads in that many
samples, or an assembled transcript expressed there. It maps
the reads once more with the same STAR settings, onto GENCODE + the models +
every TE copy, and lets salmon assign each read to one of them. It costs a
second STAR index (about 30 GB on disk for mouse, deleted afterwards) and one
more STAR pass per sample. Reads that fit no gene, model or TE copy (intronic,
intergenic) are not counted.

## Documentation

Everything else is in the **[wiki](https://github.com/altintasali/TEpipe/wiki)**:

- **Running:** [Installation](https://github.com/altintasali/TEpipe/wiki/Installation) · [Configuration Reference](https://github.com/altintasali/TEpipe/wiki/Configuration-Reference) · [Command-Line Interface](https://github.com/altintasali/TEpipe/wiki/Command-Line-Interface) · [Running the Pipeline](https://github.com/altintasali/TEpipe/wiki/Running-the-Pipeline) · [HPC and SLURM](https://github.com/altintasali/TEpipe/wiki/HPC-and-SLURM) · [Resource Usage and Reports](https://github.com/altintasali/TEpipe/wiki/Resource-Usage-and-Reports)
- **How it works:** [Strandedness and STAR 2-pass](https://github.com/altintasali/TEpipe/wiki/Strandedness-and-STAR-2-pass) · [TEcounts Sample-QC](https://github.com/altintasali/TEpipe/wiki/TEcounts-Sample-QC) · [TElocal](https://github.com/altintasali/TEpipe/wiki/TElocal) · [Chimera Detection](https://github.com/altintasali/TEpipe/wiki/Chimera-Detection)
- **Results:** [Interpreting Your Results](https://github.com/altintasali/TEpipe/wiki/Interpreting-Your-Results) · [Output Layout](https://github.com/altintasali/TEpipe/wiki/Output-Layout) · [Chimera evidence measurements](docs/chimera-evidence.md) (what has been measured about each signal, and what hasn't)

## Notes

- Memory: STAR indexing and TEtranscripts are memory-hungry (TEtranscripts: about 20-30 GB for human).
- Gzipped FASTQs and references (`.fa.gz`, `.gtf.gz`) work directly.
- A finished run directory can be moved or renamed without triggering reruns.
