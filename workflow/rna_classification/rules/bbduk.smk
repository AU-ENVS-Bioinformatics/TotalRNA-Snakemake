rule bbduk_ssu:
    message:
        "[BBDuk] Extracting SSU reads for {wildcards.sample}"

    conda:
        str(RNA_ENVS_DIR / "bbmap.yaml")

    input:
        rRNA_r1=rules.ribodetector.output.rna_r1,
        rRNA_r2=rules.ribodetector.output.rna_r2,
        ref=config["RNA_classification"]["databases"]["sortmeRNA_ssu"]

    output:
        rRNA_ssu_r1=f"{RNA_CLASSIFIED_DIR}/{{sample}}/SSU/{{sample}}_SSU_1.fastq.gz",
        rRNA_ssu_r2=f"{RNA_CLASSIFIED_DIR}/{{sample}}/SSU/{{sample}}_SSU_2.fastq.gz",
        rRNA_non_ssu_r1=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/ribodetector/non_SSU/{{sample}}_non_SSU_1.fastq.gz",
        rRNA_non_ssu_r2=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/ribodetector/non_SSU/{{sample}}_non_SSU_2.fastq.gz",

    params:
        options=config["RNA_classification"]["bbduk"]["options"]

    threads:
        config["RNA_classification"]["bbduk"]["threads"]

    log:
        stdout=f"{RNA_CLASSIFIED_DIR}/{{sample}}/logs/bbduk_ssu.log"

    benchmark:
        f"{RNA_CLASSIFIED_DIR}/{{sample}}/benchmarks/bbduk_ssu.tsv"

    shell:
        r"""
        set -euo pipefail

        bbduk.sh \
            in={input.rRNA_r1:q} \
            in2={input.rRNA_r2:q} \
            outm={output.rRNA_ssu_r1:q} \
            outm2={output.rRNA_ssu_r2:q} \
            out={output.rRNA_non_ssu_r1:q} \
            out2={output.rRNA_non_ssu_r2:q} \
            ref={input.ref:q} \
            threads={threads} \
            {params.options} \
            > {log.stdout:q} 2>&1
        """
