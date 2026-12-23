rule bbmap:
    message:
        "[BBMap] Running BBMap for {wildcards.sample}"

    conda:
        str(RNA_ENVS_DIR / "bbmap.yaml")

    input:
        cleaned_r1=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R1.cleaned.fastq.gz",
        cleaned_r2=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R2.cleaned.fastq.gz",
        ref=config["RNA_classification"]["databases"]["sortmeRNA_ssu_lsu"]

    output:
        all_RNA_reads_bam=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/bbmap/RNA/{{sample}}_all_reads.bam",

    params:
        options=config["RNA_classification"]["bbmap"]["options"]

    threads:
        config["RNA_classification"]["bbmap"]["threads"]

    log:
        stdout=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/logs/bbmap_RNA.log"

    benchmark:
        f"{RNA_INTERMEDIATE_DIR}/{{sample}}/benchmarks/bbmap_RNA.tsv"

    shell:
        r"""
        set -euo pipefail

        bbmap.sh \
            in={input.cleaned_r1:q} \
            in2={input.cleaned_r2:q} \
            ref={input.ref:q} \
            out={output.all_RNA_reads_bam:q} \
            threads={threads} \
            {params.options} \
            > {log.stdout:q} 2>&1
        """
