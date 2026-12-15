# -----------------------------------------------------------------------------
# Optional fastp step after Trim Galore! (trimming.fastp, off by default).
#
# Generic on purpose: the pipeline only supplies inputs, outputs, threads and
# report paths, and every fastp option comes from trimming.fastp.args. The
# default args (-A -Q -G -l 20) switch off fastp's own adapter, quality and
# poly-G trimming and keep the 20 bp minimum length, so turning the step on
# without args barely changes the reads. Typical uses: the low-complexity
# filter (-y), a second adapter pass (--adapter_sequence / --adapter_fasta),
# poly-G or poly-X trimming. See config/config.example.yaml for the SMART-seq
# setup.
#
# It reads Trim Galore!'s output (or the merged/raw fastqs when trimming is
# off), STAR reads its output, and FastQC runs on that output for the report.
#
# Sample names in MultiQC: the fastp module takes the name from -R
# (--report_title) when the command has one, so the rule passes -R {sample}
# rather than letting MultiQC use the input file name. The FastQC reports are
# named after the output files: {sample} for single-end, {sample}_R1/_R2 for
# paired-end (mapped by multiqc_sample_names.py).
#
# Two rules, like trimming.smk: paired and single-end outputs differ. Each
# is limited to its own samples (wildcard_constraints).
# -----------------------------------------------------------------------------


def _fastp_inputs(wildcards):
    d = {"r1": pre_fastp_fastq(wildcards.sample, 1)}
    if _is_paired(wildcards.sample):
        d["r2"] = pre_fastp_fastq(wildcards.sample, 2)
    return d


def _sample_regex(paired):
    """Wildcard constraint matching only the paired (or single-end) samples.
    Both rules write {sample}.fastp.json/.html, so each must be limited to
    its own samples or Snakemake cannot choose between them. A regex that
    never matches when there are none."""
    names = [re.escape(s) for s in SAMPLES if _is_paired(s) == paired]
    return "|".join(names) if names else "(?!)"


_FASTP_SHELL = (
    "fastp {params.io} --thread {threads} -R {wildcards.sample} "
    "{params.args} "
    "-j {output.json} -h {output.html} "
    "> {log} 2>&1 && "
    "fastqc -q -t {threads} -o results/fastp {params.outs} >> {log} 2>&1 && "
    "python3 workflow/scripts/check_nonempty_fastq.py {params.outs}"
)


rule fastp_pe:
    wildcard_constraints:
        sample=_sample_regex(True),
    input:
        unpack(_fastp_inputs),
    output:
        fq1=_maybe_temp("results/fastp/{sample}_R1.fastq.gz", KEEP_TRIMMED_FASTQ),
        fq2=_maybe_temp("results/fastp/{sample}_R2.fastq.gz", KEEP_TRIMMED_FASTQ),
        json="results/fastp/{sample}.fastp.json",
        html="results/fastp/{sample}.fastp.html",
        fq1_fastqc="results/fastp/{sample}_R1_fastqc.zip",
        fq2_fastqc="results/fastp/{sample}_R2_fastqc.zip",
    params:
        io=lambda wildcards, input, output: (
            f"-i {input.r1} -I {input.r2} -o {output.fq1} -O {output.fq2}"
        ),
        outs=lambda wildcards, output: f"{output.fq1} {output.fq2}",
        args=lambda wildcards: FASTP_ARGS,  # a function: braces in the string are not wildcards
    threads: get_resources("fastp_pe")["threads"]
    resources:
        mem_mb=get_resources("fastp_pe")["mem_mb"],
        runtime=get_resources("fastp_pe")["runtime"],
    benchmark:
        "results/pipeline_info/benchmarks/fastp_pe/{sample}.txt",
    log:
        "results/pipeline_info/logs/fastp/{sample}.log",
    conda:
        FASTP_ENV
    shell:
        _FASTP_SHELL


rule fastp_se:
    wildcard_constraints:
        sample=_sample_regex(False),
    input:
        unpack(_fastp_inputs),
    output:
        fq=_maybe_temp("results/fastp/{sample}.fastq.gz", KEEP_TRIMMED_FASTQ),
        json="results/fastp/{sample}.fastp.json",
        html="results/fastp/{sample}.fastp.html",
        fastqc="results/fastp/{sample}_fastqc.zip",
    params:
        io=lambda wildcards, input, output: f"-i {input.r1} -o {output.fq}",
        outs=lambda wildcards, output: output.fq,
        args=lambda wildcards: FASTP_ARGS,  # a function: braces in the string are not wildcards
    threads: get_resources("fastp_se")["threads"]
    resources:
        mem_mb=get_resources("fastp_se")["mem_mb"],
        runtime=get_resources("fastp_se")["runtime"],
    benchmark:
        "results/pipeline_info/benchmarks/fastp_se/{sample}.txt",
    log:
        "results/pipeline_info/logs/fastp/{sample}.se.log",
    conda:
        FASTP_ENV
    shell:
        _FASTP_SHELL
