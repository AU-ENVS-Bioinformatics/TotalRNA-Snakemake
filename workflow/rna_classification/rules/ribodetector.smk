rule ribodetector:
    message:
        "[RiboDetector] Running RiboDetector for {wildcards.sample}"

    conda:
        str(RNA_ENVS_DIR / "ribodetector.yaml")

    input:
        cleaned_r1=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R1.cleaned.fastq.gz",
        cleaned_r2=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R2.cleaned.fastq.gz",

    output:
        nonrna_r1=f"{RNA_CLASSIFIED_DIR}/{{sample}}/non_rRNA/{{sample}}_non_rRNA_1.fastq.gz",
        nonrna_r2=f"{RNA_CLASSIFIED_DIR}/{{sample}}/non_rRNA/{{sample}}_non_rRNA_2.fastq.gz",
        rna_r1=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/ribodetector/rRNA/{{sample}}_rRNA_1.fastq.gz",
        rna_r2=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/ribodetector/rRNA/{{sample}}_rRNA_2.fastq.gz",

    params:
        options=config["RNA_classification"]["ribodetector"]["options"],
        read_len=150

    threads:
        config["RNA_classification"]["ribodetector"]["threads"]

    log:
        stdout=f"{RNA_CLASSIFIED_DIR}/{{sample}}/logs/ribodetector_nonrRNA.log"

    benchmark:
        f"{RNA_CLASSIFIED_DIR}/{{sample}}/benchmarks/ribodetector_nonrRNA.tsv"

    shell:
        r"""
        set -euo pipefail

        ribodetector_cpu \
            --input {input.cleaned_r1:q} {input.cleaned_r2:q} \
            --output {output.nonrna_r1:q} {output.nonrna_r2:q} \
            --rrna {output.rna_r1:q} {output.rna_r2:q} \
            --threads {threads} \
            --len {params.read_len} \
            {params.options} \
            --log {log.stdout:q} 2>&1
        """
