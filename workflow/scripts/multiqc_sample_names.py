#!/usr/bin/env python3
"""MultiQC --replace-names table: per-read report names -> sample.

Raw FastQC reports and TrimGalore!'s cutadapt reports are named after the
staged {sample}_R1 / {sample}_R2 fastqs, so MultiQC would show them as
"{sample}_R1" / "{sample}_R2" rows. Stripping a bare "_R1"/"_R2" with
extra_fn_clean_exts merged them, but MultiQC applies that at the FIRST match
anywhere in a name, so samples named X_R1, X_R2, X_R3 collapsed into X and
overwrote each other in every section. This maps each known per-read name
exactly (multiqc_config.yaml sets sample_names_replace_exact), so a
replicate tag inside a sample name is never touched. A per-read name that is
itself a sample name is left alone.

Usage: multiqc_sample_names.py OUT.tsv SAMPLE [SAMPLE ...]
"""
import sys


def mapping(samples):
    names = set(samples)
    rows = []
    for s in sorted(names):
        for r in (1, 2):
            key = f"{s}_R{r}"
            if key not in names:
                rows.append((key, s))
    return rows


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    with open(argv[0], "w") as fh:
        for key, s in mapping(argv[1:]):
            fh.write(f"{key}\t{s}\n")


if __name__ == "__main__":
    main(sys.argv[1:])
