rule salmon_matrix:
    message:
        "[Salmon] Build {wildcards.metric} matrix for {wildcards.reference}"

    conda:
        str(FUNCTIONAL_ENVS_DIR / "r_env.yaml")

    wildcard_constraints:
        reference=SALMON_REFERENCE_PATTERN,
        metric=SALMON_METRIC_PATTERN

    input:
        quants=lambda wc: expand(
            f"{FUNCTION_DIR}/salmon/{wc.reference}/{{sample}}/quant.sf",
            sample=SAMPLES,
        )

    output:
        matrix=f"{FUNCTION_DIR}/salmon/{{reference}}/{{metric}}.tsv"

    params:
        script=f"{FUNCTIONAL_SCRIPTS_DIR}/build_salmon_matrix.R"

    log:
        stdout=f"{FUNCTION_DIR}/salmon/logs/salmon_matrix_{{reference}}_{{metric}}.log"

    benchmark:
        f"{FUNCTION_DIR}/salmon/benchmarks/salmon_matrix_{{reference}}_{{metric}}.tsv"

    shell:
        r"""
        set -euo pipefail

        Rscript {params.script:q} \
            {wildcards.metric:q} \
            {output.matrix:q} \
            {input.quants:q} \
            > {log.stdout:q} 2>&1
        """