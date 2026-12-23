rule habitat_bracken:
    message:
        "[Bracken] Re-estimating abundance for {wildcards.sample} using {wildcards.habitat}/{wildcards.database}"

    conda:
        str(SHARED_ENVS_DIR / "bracken.yaml")

    input:
        kraken_report=f"{HABITAT_ANALYSIS_DIR}/{{sample}}/{{habitat}}/{{database}}/kraken/{{sample}}.{{database}}.k2report"

    output:
        bracken_output=f"{HABITAT_ANALYSIS_DIR}/{{sample}}/{{habitat}}/{{database}}/bracken/{{sample}}.{{database}}.bracken.tsv",
        bracken_kreport_output=f"{HABITAT_ANALYSIS_DIR}/{{sample}}/{{habitat}}/{{database}}/bracken/{{sample}}.{{database}}.bracken.k2report",

    params:
        db=lambda wc: habitat_kraken_db(wc, config=config),
        level=lambda wc: habitat_bracken_level(wc, config=config),
        options=lambda wc: habitat_bracken_options(wc, config=config),

    log:
        stdout=f"{HABITAT_ANALYSIS_DIR}/{{sample}}/{{habitat}}/{{database}}/logs/{{sample}}.{{database}}.bracken.log"

    benchmark:
        f"{HABITAT_ANALYSIS_DIR}/{{sample}}/{{habitat}}/{{database}}/benchmarks/{{sample}}.{{database}}.bracken.tsv"

    shell:
        r"""
        set -euo pipefail

        bracken \
            -d {params.db:q} \
            -i {input.kraken_report:q} \
            -o {output.bracken_output:q} \
            -w {output.bracken_kreport_output:q} \
            {params.level} \
            {params.options} \
            > {log.stdout:q} 2>&1
        """
