rule sortmerna_combined:
    message:
        "[SortMeRNA] Separate reads for {wildcards.sample} using the combined database"

    conda:
        str(RNA_ENVS_DIR / "sortmerna.yaml")

    input:
        cleaned_r1=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R1.cleaned.fastq.gz",
        cleaned_r2=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R2.cleaned.fastq.gz",
        db=config["RNA_classification"]["databases"]["sortmeRNA_ssu_lsu"],
        db_idx=config["RNA_classification"]["databases"]["sortmeRNA_ssu_lsu_idx"]

    output:
        sam=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/combined/{{sample}}_ssu_lsu.aligned.sam"

    params:
        workdir=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/combined",
        aligned_prefix=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/combined/{{sample}}_ssu_lsu.aligned",
        options=config["RNA_classification"]["sortmerna_combined"]["options"]

    threads:
        config["RNA_classification"]["sortmerna_combined"]["threads"]

    log:
        stdout=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/logs/sortmerna_combined.log"

    benchmark:
        f"{RNA_INTERMEDIATE_DIR}/{{sample}}/benchmarks/sortmerna_combined.tsv"

    shell:
        r"""
        set -euo pipefail

        sortmerna \
            --ref {input.db:q} \
            --idx-dir {input.db_idx:q} \
            --workdir {params.workdir:q} \
            --threads {threads} \
            --reads {input.cleaned_r1:q} \
            --reads {input.cleaned_r2:q} \
            --aligned {params.aligned_prefix:q} \
            {params.options} \
            > {log.stdout:q} 2>&1
        rm -rf -- {params.workdir:q}/kvdb || true
        rm -rf -- {params.workdir:q}/readb || true
        """
