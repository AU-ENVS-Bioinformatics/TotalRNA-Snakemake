rule fastqc:
    message:
        "[FastQC] quality check for {wildcards.sample} {wildcards.read}"

    conda:
        str(QC_ENVS_DIR / "fastqc.yaml")

    wildcard_constraints:
        read="R1|R2"

    input:
        fq=lambda wc: (
            raw_r1(wc, samplesheet=samplesheet)
            if wc.read == "R1"
            else raw_r2(wc, samplesheet=samplesheet)
        ),

    output:
        directory(
            f"{QC_DIR}/{{sample}}/fastqc/{{read}}"
        )

    threads:
        config["qc"]["fastqc"].get("threads", 2)

    log:
        stdout=f"{QC_DIR}/{{sample}}/logs/fastqc_{{read}}.log"

    benchmark:
        f"{QC_DIR}/{{sample}}/benchmarks/fastqc_{{read}}.tsv"

    shell:
        r"""
        set -euo pipefail

        mkdir -p -- {output:q}

        fastqc \
            -t {threads} \
            -o {output:q} \
            {input.fq:q} \
            > {log.stdout:q} 2>&1
        """
