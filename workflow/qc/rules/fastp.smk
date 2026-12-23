rule fastp:
    message:
        "[FastP] nucleotide quality trimming {wildcards.sample}"

    conda:
        str(QC_ENVS_DIR / "fastp.yaml")

    input:
        r1=lambda wc: raw_r1(wc, samplesheet=samplesheet),
        r2=lambda wc: raw_r2(wc, samplesheet=samplesheet),

    output:
        r1=f"{QC_DIR}/{{sample}}/trimmed/{{sample}}_R1.fastq.gz",
        r2=f"{QC_DIR}/{{sample}}/trimmed/{{sample}}_R2.fastq.gz",
        json=f"{QC_DIR}/{{sample}}/trimmed/{{sample}}_fastp.json",
        html=f"{QC_DIR}/{{sample}}/trimmed/{{sample}}_fastp.html",

    params:
        options=config["qc"]["fastp"]["options"]

    threads:
        config["qc"]["fastp"].get("threads", 2)

    log:
        stdout=f"{QC_DIR}/{{sample}}/logs/fastp.log"

    benchmark:
        f"{QC_DIR}/{{sample}}/benchmarks/fastp.tsv"

    shell:
        r"""
        set -euo pipefail

        fastp \
            -i {input.r1:q} \
            -I {input.r2:q} \
            -o {output.r1:q} \
            -O {output.r2:q} \
            --json {output.json:q} \
            --html {output.html:q} \
            --thread {threads} \
            {params.options} \
            > {log.stdout:q} 2>&1
        """
