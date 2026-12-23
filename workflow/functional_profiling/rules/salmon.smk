rule salmon_index:
    message:
        "[Salmon] Build index for {wildcards.reference}"

    conda:
        str(FUNCTIONAL_ENVS_DIR / "salmon.yaml")

    wildcard_constraints:
        reference=SALMON_REFERENCE_PATTERN

    input:
        reference=lambda wc: salmon_reference(
            wc,
            results_dir=RESULTS_DIR,
        )

    output:
        index=directory(f"{FUNCTION_DIR}/salmon/{{reference}}_index")

    threads:
        config["functional_profiling"]["salmon"].get("threads", 4)

    log:
        stdout=f"{FUNCTION_DIR}/salmon/logs/salmon_index_{{reference}}.log"

    benchmark:
        f"{FUNCTION_DIR}/salmon/benchmarks/salmon_index_{{reference}}.tsv"

    shell:
        r"""
        set -euo pipefail

        salmon index \
            -t {input.reference:q} \
            -i {output.index:q} \
            -p {threads} \
            > {log.stdout:q} 2>&1
        """

rule salmon_quant:
    message:
        "[Salmon] Quantify {wildcards.sample} against {wildcards.reference}"

    conda:
        str(FUNCTIONAL_ENVS_DIR / "salmon.yaml")

    wildcard_constraints:
        reference=SALMON_REFERENCE_PATTERN

    input:
        index=f"{FUNCTION_DIR}/salmon/{{reference}}_index",
        r1=f"{RNA_CLASSIFIED_DIR}/{{sample}}/non_rRNA/{{sample}}_non_rRNA_1.fastq.gz",
        r2=f"{RNA_CLASSIFIED_DIR}/{{sample}}/non_rRNA/{{sample}}_non_rRNA_2.fastq.gz"

    output:
        quant=f"{FUNCTION_DIR}/salmon/{{reference}}/{{sample}}/quant.sf"

    params:
        options=config["functional_profiling"]["salmon"].get("options", "")

    threads:
        config["functional_profiling"]["salmon"].get("threads", 4)

    log:
        stdout=f"{FUNCTION_DIR}/salmon/logs/{{reference}}_{{sample}}.log"

    benchmark:
        f"{FUNCTION_DIR}/salmon/benchmarks/{{reference}}_{{sample}}.tsv"

    shell:
        r"""
        set -euo pipefail

        salmon quant \
            -i {input.index:q} \
            -l A \
            -1 {input.r1:q} \
            -2 {input.r2:q} \
            -p {threads} \
            -o "$(dirname -- {output.quant:q})" \
            {params.options} \
            > {log.stdout:q} 2>&1
        """
