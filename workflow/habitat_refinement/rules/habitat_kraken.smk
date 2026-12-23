rule habitat_kraken2:
    message:
        "[Kraken2] Classifying {wildcards.habitat} reads from {wildcards.sample} against {wildcards.database}"

    conda:
        str(SHARED_ENVS_DIR / "kraken2.yaml")

    input:
        read_1=lambda wc: habitat_read_1(
            wc,
            results_dir=RESULTS_DIR,
        ),
        read_2=lambda wc: habitat_read_2(
            wc,
            results_dir=RESULTS_DIR,
        ),

    output:
        report=f"{HABITAT_ANALYSIS_DIR}/{{sample}}/{{habitat}}/{{database}}/kraken/{{sample}}.{{database}}.k2report",
        kraken=f"{HABITAT_ANALYSIS_DIR}/{{sample}}/{{habitat}}/{{database}}/kraken/{{sample}}.{{database}}.kraken",

    params:
        db=lambda wc: habitat_kraken_db(
            wc,
            config=config,
        ),
        options=lambda wc: habitat_kraken_options(
            wc,
            config=config,
        ),

    threads:
        lambda wc: habitat_kraken_threads(
            wc,
            config=config,
        )

    log:
        stdout=f"{HABITAT_ANALYSIS_DIR}/{{sample}}/{{habitat}}/{{database}}/logs/{{sample}}.{{database}}.kraken2.log"

    benchmark:
        f"{HABITAT_ANALYSIS_DIR}/{{sample}}/{{habitat}}/{{database}}/benchmarks/{{sample}}.{{database}}.kraken2.tsv"

    shell:
        r"""
        set -euo pipefail

        kraken2 \
            --db {params.db:q} \
            --threads {threads} \
            --report {output.report:q} \
            --output {output.kraken:q} \
            --paired \
            {input.read_1:q} \
            {input.read_2:q} \
            {params.options} \
            > {log.stdout:q} 2>&1
        """
