# -----------------------------------------------------------------------------
# Combined count matrix: genes, novel gene-TE chimeras and TE loci in one
# table, every read counted once (config count_matrix, on by default).
#
# TElocal counts genes and TE loci; each chimera screen counts its own calls.
# Stacking those tables puts the same read in a gene row and a chimera row, so
# a chimera that changes makes its gene look changed too. Here each read goes
# to one row.
#
#   count_matrix_reference   GENCODE transcripts + a model per novel chimera
#                            call in >= min_samples samples + every TE locus
#                            (count_matrix_reference.py)
#   count_matrix_star_index  STAR index of the genome with those targets (and
#                            the cohort's pass-1 junctions) as annotation
#   count_matrix_star_align  per sample, TEpipe's own STAR settings (star.extra,
#                            same reads) projected onto the targets
#                            (--quantMode TranscriptomeSAM)
#   count_matrix_salmon      per sample, salmon in alignment mode: one EM over
#                            genes, chimeras and TE loci together
#   count_matrix_novel_reads per sample, fragments touching each chimera
#                            model's new part (TE exon, extension, retained
#                            intron, new splice), from the genome BAM
#   count_matrix_aggregate   feature x sample matrix + feature table, and the
#                            chimera-specific reads (new part) for the chimera rows
#
# Reads that fit no target (intronic, intergenic outside TE loci) are not
# counted. Needs the chimera candidates table, so it is skipped (with a
# warning) when chimera.chimeric_reads is off; the SJ and assembly screens add
# models when they are on.
# -----------------------------------------------------------------------------
import os

COUNT_MATRIX = config["count_matrix"]
KEEP_COUNT_MATRIX_INDEX = bool(COUNT_MATRIX.get("keep_index", False))

if len(SAMPLES) < int(COUNT_MATRIX["min_samples"]):
    logger.warning(
        f"count_matrix: {len(SAMPLES)} sample(s), fewer than "
        f"count_matrix.min_samples ({COUNT_MATRIX['min_samples']}), so no chimera "
        "call qualifies for a model: results/count_matrix/ will hold genes and "
        "TE copies only. Lower count_matrix.min_samples to model chimeras."
    )

# The genome FASTA, uncompressed (STAR reads it directly; samtools-style
# random access for the target sequences). FASTA is set when TEpipe builds its
# own STAR index; with an external index (star.build_index: false) ref.fasta
# is otherwise unused, so it is taken as given here.
if FASTA is not None:
    COUNT_MATRIX_FASTA = FASTA
else:
    COUNT_MATRIX_FASTA = (config["ref"].get("fasta") or "").strip()
    if not COUNT_MATRIX_FASTA or COUNT_MATRIX_FASTA.endswith(".gz"):
        raise WorkflowError(
            "count_matrix.enabled with star.build_index: false needs ref.fasta "
            "set to the uncompressed genome FASTA the external STAR index was "
            f"built from (got: {COUNT_MATRIX_FASTA or 'nothing'})."
        )
    if not os.path.exists(COUNT_MATRIX_FASTA):
        raise WorkflowError(f"ref.fasta: {COUNT_MATRIX_FASTA} does not exist")

COUNT_MATRIX_REF = "results/count_matrix/reference"
COUNT_MATRIX_INDEX = "results/count_matrix/star_index"


def all_count_matrix_outputs():
    return [
        "results/count_matrix/counts_matrix.tsv.gz",
        "results/count_matrix/features.tsv.gz",
        "results/count_matrix/chimera_novel_reads_matrix.tsv.gz",
    ]


rule count_matrix_reference:
    input:
        # Declared so that EDITING the script re-runs the rule.
        # Snakemake's code trigger hashes the shell command STRING,
        # not the file it names, so without this an edit to the
        # script leaves stale outputs in place silently.
        script=f"{SCRIPTS_DIR}/count_matrix_reference.py",
        # local modules the script imports -- editing them must re-run this
        helper=f"{SCRIPTS_DIR}/chimera_exon_context.py",
        gz_io=f"{SCRIPTS_DIR}/gz_io.py",
        candidates="results/chimera/candidates.tsv.gz",
        cr_events="results/chimera/chimeric_reads/all_events.tsv.gz",
        **({"sj_events": "results/chimera/splice_junctions/all_events.tsv.gz"}
           if CHIMERA_SPLICE_JUNCTIONS_ENABLED else {}),
        **({"assembly_gtf": "results/chimera/assembly/stringtie_merge.gtf",
            "assembly_transcripts": "results/chimera/assembly/transcripts.tsv.gz",
            "assembly_tpm": "results/chimera/assembly/tpm_matrix.tsv.gz"}
           if CHIMERA_ASSEMBLY_ENABLED else {}),
        # The GTFs as configured (possibly .gz, read directly): see GTF_SOURCE
        # in common/refs.smk for why not the decompressed temp() copies.
        gtf=GTF_SOURCE,
        te_gtf=TE_GTF_SOURCE,
        fasta=ancient(COUNT_MATRIX_FASTA),
    output:
        fa=temp(f"{COUNT_MATRIX_REF}/targets.fa"),
        gtf=temp(f"{COUNT_MATRIX_REF}/targets.gtf"),
        targets=f"{COUNT_MATRIX_REF}/targets.tsv",
        models_gtf=f"{COUNT_MATRIX_REF}/chimera_models.gtf",
        models_bed=f"{COUNT_MATRIX_REF}/chimera_models.bed",
        models=f"{COUNT_MATRIX_REF}/chimera_models.tsv",
        shape_status=f"{COUNT_MATRIX_REF}/shape_status.tsv",
        parts=f"{COUNT_MATRIX_REF}/novel_parts.tsv",
    params:
        outdir=COUNT_MATRIX_REF,
        min_samples=COUNT_MATRIX["min_samples"],
        te_exon_max=COUNT_MATRIX["te_exon_max"],
        site_exon=COUNT_MATRIX["site_exon"],
        sj=lambda wc, input: f"--sj-events {input.sj_events}" if "sj_events" in input.keys() else "",
        assembly=lambda wc, input: (
            f"--assembly-gtf {input.assembly_gtf} --assembly-transcripts {input.assembly_transcripts} "
            f"--assembly-tpm {input.assembly_tpm}"
            if "assembly_gtf" in input.keys() else ""
        ),
        # the expression floor the assembly merge already used
        min_tpm=config["chimera"]["assembly"].get("merge_min_expression", 1),
    threads: get_resources("count_matrix_reference")["threads"]
    resources:
        mem_mb=get_scaled_mem_mb("count_matrix_reference"),
        runtime=get_resources("count_matrix_reference")["runtime"],
    benchmark:
        "results/pipeline_info/benchmarks/count_matrix_reference/count_matrix_reference.txt",
    log:
        "results/pipeline_info/logs/count_matrix/reference.log",
    shell:
        "python3 {input.script} "
        "--candidates {input.candidates} --cr-events {input.cr_events} {params.sj} {params.assembly} "
        "--gtf {input.gtf} --te-gtf {input.te_gtf} --fasta {input.fasta} "
        "--min-samples {params.min_samples} --min-tpm {params.min_tpm} --te-exon-max {params.te_exon_max} "
        "--site-exon {params.site_exon} --outdir {params.outdir} > {log} 2>&1"


rule count_matrix_star_index:
    # The genome with the targets as its annotation, so STAR can project each
    # alignment onto them. With star.two_pass: cohort the pooled pass-1
    # junctions go in here too, once, instead of being inserted into the
    # index again by every sample's alignment.
    input:
        fasta=ancient(COUNT_MATRIX_FASTA),
        gtf=f"{COUNT_MATRIX_REF}/targets.gtf",
        **({"merged_sj": "results/star_pass1/merged_SJ.out.tab"}
           if STAR_TWO_PASS == "cohort" else {}),
    output:
        _maybe_temp(directory(COUNT_MATRIX_INDEX), KEEP_COUNT_MATRIX_INDEX),
    params:
        sjdb_overhang=SJDB_OVERHANG,
        extra=lambda wildcards: config["star"].get("index_extra", ""),  # a function: braces in the string are not wildcards
        sj=lambda wc, input: (
            f"--sjdbFileChrStartEnd {input.merged_sj}" if "merged_sj" in input.keys() else ""
        ),
        tmpdir=os.path.join(STAR_TMPDIR, "count_matrix_star_index"),
    threads: get_resources("count_matrix_star_index")["threads"]
    resources:
        mem_mb=get_resources("count_matrix_star_index")["mem_mb"],
        runtime=get_resources("count_matrix_star_index")["runtime"],
    benchmark:
        "results/pipeline_info/benchmarks/count_matrix_star_index/count_matrix_star_index.txt",
    log:
        "results/pipeline_info/logs/count_matrix/star_index.log",
    conda:
        STAR_ENV
    shell:
        # Same benign-exit-crash tolerance as star_index (rules/ref.smk).
        "mkdir -p {output} && T={params.tmpdir}.$$ && rm -rf $T && "
        "trap 'rm -rf $T' EXIT; "
        "(STAR --runMode genomeGenerate "
        "--genomeDir {output} "
        "--genomeFastaFiles {input.fasta} "
        "--sjdbGTFfile {input.gtf} "
        "--sjdbOverhang {params.sjdb_overhang} "
        "{params.sj} "
        "--outTmpDir $T "
        "--outFileNamePrefix {output}/ "
        "--runThreadN {threads} "
        "{params.extra} "
        "> {log} 2>&1 "
        "|| (echo 'STAR exited non-zero; checking whether the index was "
        "actually written anyway (see star_index)' >> {log}; "
        "test -s {output}/SA && test -s {output}/SAindex && test -s {output}/Genome))"


rule count_matrix_star_align:
    # TEpipe's own alignment settings (star.extra: multi-mappers, filters) on
    # the same reads as star_align, so the counts follow the alignments the
    # rest of the pipeline uses. Only the projection onto the targets is
    # written (--outSAMtype None); BanSingleEnd_ExtendSoftclip keeps pairs
    # whole and lets soft-clipped ends count, as salmon expects.
    input:
        unpack(star_input),
        idx=COUNT_MATRIX_INDEX,
    output:
        bam=temp("results/count_matrix/star/{sample}_Aligned.toTranscriptome.out.bam"),
        log_final="results/count_matrix/star/{sample}_Log.final.out",
    params:
        reads=star_reads_param,
        read_command=star_read_command_param,
        prefix=lambda wc: f"results/count_matrix/star/{wc.sample}_",
        tmpdir=lambda wc: os.path.join(STAR_TMPDIR, f"star_count_matrix_{wc.sample}"),
        # cohort: the pooled junctions are already in the index
        two_pass="--twopassMode Basic" if STAR_TWO_PASS == "per_sample" else "",
        extra=lambda wildcards: config["star"]["extra"],  # a function: braces in the string are not wildcards
    threads: get_resources("count_matrix_star_align")["threads"]
    resources:
        mem_mb=get_resources("count_matrix_star_align")["mem_mb"],
        runtime=get_resources("count_matrix_star_align")["runtime"],
    benchmark:
        "results/pipeline_info/benchmarks/count_matrix_star_align/{sample}.txt",
    log:
        "results/pipeline_info/logs/count_matrix/star/{sample}.log",
    conda:
        STAR_ENV
    shell:
        # Same benign-exit-crash tolerance as star_align (rules/align.smk).
        "mkdir -p results/count_matrix/star && "
        "T={params.tmpdir}.$$ && rm -rf $T && "
        "trap 'rm -rf $T' EXIT; "
        "(STAR --runThreadN {threads} "
        "--genomeDir {input.idx} "
        "--readFilesIn {params.reads} "
        "{params.read_command} "
        "--outFileNamePrefix {params.prefix} "
        "--outTmpDir $T "
        "--outSAMtype None "
        "--quantMode TranscriptomeSAM "
        "--quantTranscriptomeSAMoutput BanSingleEnd_ExtendSoftclip "
        "{params.two_pass} "
        "{params.extra} "
        "> {log} 2>&1 "
        "|| (echo 'STAR exited non-zero; checking whether alignment output "
        "is actually complete anyway (see star_align)' >> {log}; "
        "if test -s {output.bam} && test -s {output.log_final} && "
        "grep -q 'ALL DONE!' {output.log_final}; then :; else "
        "echo '-- STAR failed for real; log tail --' >&2; "
        "tail -n 60 {log} >&2; exit 1; fi)); "
        "rm -rf {params.prefix}_STARgenome {params.prefix}_STARpass1"


rule count_matrix_salmon:
    # One EM per sample over every target at once: a read that fits a gene's
    # transcript, a chimera model and a TE locus is split by their abundances
    # instead of being counted for each. -l A: salmon infers the library
    # type itself (lib_format_counts.json records what it found).
    input:
        bam="results/count_matrix/star/{sample}_Aligned.toTranscriptome.out.bam",
        fa=f"{COUNT_MATRIX_REF}/targets.fa",
    output:
        "results/count_matrix/salmon/{sample}/quant.sf",
    params:
        outdir=lambda wc: f"results/count_matrix/salmon/{wc.sample}",
        extra=COUNT_MATRIX.get("salmon_extra", ""),
    threads: get_resources("count_matrix_salmon")["threads"]
    resources:
        mem_mb=get_resources("count_matrix_salmon")["mem_mb"],
        runtime=get_resources("count_matrix_salmon")["runtime"],
    benchmark:
        "results/pipeline_info/benchmarks/count_matrix_salmon/{sample}.txt",
    log:
        "results/pipeline_info/logs/count_matrix/salmon/{sample}.log",
    conda:
        SALMON_ENV
    shell:
        "salmon quant -t {input.fa} -l A -a {input.bam} -p {threads} "
        "{params.extra} -o {params.outdir} > {log} 2>&1"


rule count_matrix_novel_reads:
    # A chimera row's salmon count is an isoform estimate for a model that is
    # mostly the gene's exons, so it moves with the gene too. This counts
    # only the fragments that cannot be the gene's annotated transcript.
    input:
        script=f"{SCRIPTS_DIR}/count_matrix_novel_reads.py",
        bam="results/star/{sample}_Aligned.sortedByCoord.out.bam",
        bai="results/star/{sample}_Aligned.sortedByCoord.out.bam.bai",
        parts=f"{COUNT_MATRIX_REF}/novel_parts.tsv",
        targets=f"{COUNT_MATRIX_REF}/targets.tsv",
        strandedness=strandedness_input,
    output:
        temp("results/count_matrix/novel_reads/{sample}.tsv"),
    params:
        # a plain value, so a changed sample-sheet strandedness reruns the job
        declared_strandedness=declared_strandedness,
        library=get_strandedness_param,
    threads: get_resources("count_matrix_aggregate")["threads"]
    resources:
        mem_mb=get_resources("count_matrix_aggregate")["mem_mb"],
        runtime=get_resources("count_matrix_aggregate")["runtime"],
    benchmark:
        "results/pipeline_info/benchmarks/count_matrix_novel_reads/{sample}.txt",
    log:
        "results/pipeline_info/logs/count_matrix/novel_reads/{sample}.log",
    shell:
        "python3 {input.script} --bam {input.bam} --parts {input.parts} "
        "--targets {input.targets} --library {params.library} "
        "--out {output} > {log} 2>&1"


rule count_matrix_aggregate:
    input:
        # Declared so that EDITING the script re-runs the rule.
        # Snakemake's code trigger hashes the shell command STRING,
        # not the file it names, so without this an edit to the
        # script leaves stale outputs in place silently.
        script=f"{SCRIPTS_DIR}/count_matrix_aggregate.py",
        # local modules the script imports -- editing them must re-run this
        helper=f"{SCRIPTS_DIR}/chimera_exon_context.py",
        gz_io=f"{SCRIPTS_DIR}/gz_io.py",
        targets=f"{COUNT_MATRIX_REF}/targets.tsv",
        models=f"{COUNT_MATRIX_REF}/chimera_models.tsv",
        shape_status=f"{COUNT_MATRIX_REF}/shape_status.tsv",
        candidates="results/chimera/candidates.tsv.gz",
        gene_names="results/reference/gene_id_to_name.tsv.gz",
        quant=expand("results/count_matrix/salmon/{sample}/quant.sf", sample=SAMPLES),
        novel=expand("results/count_matrix/novel_reads/{sample}.tsv", sample=SAMPLES),
        parts=f"{COUNT_MATRIX_REF}/novel_parts.tsv",
        # replaced_exons: the models' exons, judged on the gene's exons as
        # the screens judge their calls
        model_gtf=f"{COUNT_MATRIX_REF}/chimera_models.gtf",
        exons="results/reference/exons.bed",
        genes_bed="results/reference/genes.bed",
        te_bed="results/reference/te.bed",
    output:
        matrix="results/count_matrix/counts_matrix.tsv.gz",
        features="results/count_matrix/features.tsv.gz",
        novel="results/count_matrix/chimera_novel_reads_matrix.tsv.gz",
        specific="results/count_matrix/chimera_specific_reads_matrix.tsv.gz",
        shapes="results/count_matrix/candidate_shapes.tsv.gz",
    params:
        samples=SAMPLES,
    threads: get_resources("count_matrix_aggregate")["threads"]
    resources:
        mem_mb=get_scaled_mem_mb("count_matrix_aggregate"),
        runtime=get_resources("count_matrix_aggregate")["runtime"],
    benchmark:
        "results/pipeline_info/benchmarks/count_matrix_aggregate/count_matrix_aggregate.txt",
    log:
        "results/pipeline_info/logs/count_matrix/aggregate.log",
    shell:
        "python3 {input.script} --targets {input.targets} "
        "--quant {input.quant} --samples {params.samples} "
        "--models {input.models} --candidates {input.candidates} "
        "--gene-names {input.gene_names} --novel-reads {input.novel} "
        "--out {output.matrix} --features {output.features} "
        "--out-novel {output.novel} --out-specific {output.specific} --parts {input.parts} "
        "--shape-status {input.shape_status} "
        "--model-gtf {input.model_gtf} --exons {input.exons} "
        "--genes-bed {input.genes_bed} --te-bed {input.te_bed} "
        "--out-shapes {output.shapes} > {log} 2>&1"
