rule bbduk_its_candidates:
    message:
        "[BBDuk] Extracting ITS candidate reads for {wildcards.sample}"

    conda:
        str(RNA_ENVS_DIR / "bbmap.yaml")

    input:
        cleaned_r1=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R1.cleaned.fastq.gz",
        cleaned_r2=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R2.cleaned.fastq.gz",
        ref=config["RNA_classification"]["ITS"]["Fungi_UNITE_db"]

    output:
        its_r1=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/ITS_candidates/{{sample}}_ITS_candidates_1.fastq.gz",
        its_r2=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/ITS_candidates/{{sample}}_ITS_candidates_2.fastq.gz",

    params:
        options=config["RNA_classification"]["ITS"]["bbduk"]["options"]

    threads:
        config["RNA_classification"]["ITS"]["bbduk"]["threads"]

    log:
        stdout=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/logs/bbduk_its.log"

    benchmark:
        f"{RNA_INTERMEDIATE_DIR}/{{sample}}/benchmarks/bbduk_its.tsv"

    shell:
        r"""
        set -euo pipefail

        bbduk.sh \
            in={input.cleaned_r1:q} \
            in2={input.cleaned_r2:q} \
            outm={output.its_r1:q} \
            outm2={output.its_r2:q} \
            ref={input.ref:q} \
            threads={threads} \
            {params.options} \
            > {log.stdout:q} 2>&1
        """
