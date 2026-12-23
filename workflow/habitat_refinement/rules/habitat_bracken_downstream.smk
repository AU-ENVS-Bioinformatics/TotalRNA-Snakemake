rule habitat_kraken_biom:
    message:
        "[Kraken-Biom] Combining Bracken reports for {wildcards.habitat}/{wildcards.database}"

    conda:
        str(SHARED_ENVS_DIR / "kraken_biom.yaml")

    input:
        reports=lambda wc: habitat_reports_for_database(
            wc,
            results_dir=RESULTS_DIR,
            samples=SAMPLES,
        )

    output:
        biom=f"{HABITAT_ANALYSIS_DIR}/summary/{{habitat}}/{{database}}/taxonomy/taxonomy.biom"

    params:
        options=lambda wc: habitat_biom_options(wc, config=config),
        level=lambda wc: habitat_biom_level(wc, config=config),

    log:
        stdout=f"{HABITAT_ANALYSIS_DIR}/summary/{{habitat}}/{{database}}/taxonomy/logs/kraken_biom.log"

    benchmark:
        f"{HABITAT_ANALYSIS_DIR}/summary/{{habitat}}/{{database}}/taxonomy/benchmarks/kraken_biom.tsv"

    shell:
        r"""
        set -euo pipefail

        kraken-biom {input.reports:q} \
            -o {output.biom:q} \
            {params.level} \
            {params.options} \
            > {log.stdout:q} 2>&1
        """

rule habitat_kraken_biom_convert:
    message:
        "[biom convert] Converting {wildcards.habitat}/{wildcards.database} BIOM to TSV"

    conda:
        str(SHARED_ENVS_DIR / "kraken_biom.yaml")

    input:
        biom=f"{HABITAT_ANALYSIS_DIR}/summary/{{habitat}}/{{database}}/taxonomy/taxonomy.biom"

    output:
        biom_tsv=f"{HABITAT_ANALYSIS_DIR}/summary/{{habitat}}/{{database}}/taxonomy/taxonomy.tsv"

    shell:
        r"""
        set -euo pipefail

        biom convert \
            -i {input.biom:q} \
            -o {output.biom_tsv:q} \
            --to-tsv \
            --header-key taxonomy
        """

rule habitat_biom_to_phyloseq_raw:
    message:
        "[phyloseq] Creating raw phyloseq object for {wildcards.habitat}/{wildcards.database}"

    conda:
        str(SHARED_ENVS_DIR / "r_phyloseq.yaml")

    input:
        biom=f"{HABITAT_ANALYSIS_DIR}/summary/{{habitat}}/{{database}}/taxonomy/taxonomy.biom"

    output:
        rds=f"{HABITAT_ANALYSIS_DIR}/summary/{{habitat}}/{{database}}/phyloseq/phyloseq.rds"

    shell:
        r"""
        set -euo pipefail

        Rscript -e '
        suppressPackageStartupMessages({{
            library(biomformat)
            library(phyloseq)
        }})

        args <- commandArgs(trailingOnly = TRUE)
        physeq <- import_biom(args[[1]])
        saveRDS(
            physeq,
            file = args[[2]],
            compress = "xz"
        )
        ' {input.biom:q} {output.rds:q}
        """
