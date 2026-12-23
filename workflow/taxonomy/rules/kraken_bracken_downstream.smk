rule kraken_biom:
    message:
        "[Kraken-Biom] Combining {wildcards.marker} reports across samples against {wildcards.database}"

    conda:
        str(SHARED_ENVS_DIR / "kraken_biom.yaml")

    wildcard_constraints:
        marker="SSU|ITS"

    input:
        reports=lambda wc: taxonomy_reports_for_database(
            wc,
            results_dir=RESULTS_DIR,
            samples=SAMPLES,
        ),

    output:
        biom=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/taxonomy/taxonomy.biom"

    params:
        options=lambda wc: biom_options(wc, config=config),
        level=lambda wc: biom_level(wc, config=config),

    log:
        stdout=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/logs/kraken_biom.log"

    benchmark:
        f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/benchmarks/kraken_biom.tsv"

    shell:
        r"""
        set -euo pipefail

        kraken-biom {input.reports:q} \
            -o {output.biom:q} \
            {params.level} \
            {params.options} \
            > {log.stdout:q} 2>&1
        """
#kraken-biom *.k2report -o bracken_genus.biom --min S --max D


rule biom_table_stats_qualitative:
    message:
        "[biom summarize-table] Creating qualitative {wildcards.marker} summary for against {wildcards.database}"

    conda:
        str(SHARED_ENVS_DIR / "kraken_biom.yaml")

    input:
        biom=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/taxonomy/taxonomy.biom"

    output:
        biom_qual=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/statistics/taxonomy_qualitative.txt"

    log:
        stdout=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/logs/biom_summary_qualitative.log"

    benchmark:
        f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/benchmarks/biom_summary_qualitative.tsv"

    shell:
        r"""
        set -euo pipefail

        biom summarize-table -i {input.biom:q} \
            -o {output.biom_qual:q} \
            --qualitative \
            > {log.stdout:q} 2>&1
        """


rule biom_table_stats_observations:
    message:
        "[biom summarize-table] Creating {wildcards.marker} observation summary for {wildcards.database}"

    conda:
        str(SHARED_ENVS_DIR / "kraken_biom.yaml")

    input:
        biom=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/taxonomy/taxonomy.biom"

    output:
        biom_obs=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/statistics/taxonomy_observations.txt"

    log:
        stdout=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/logs/biom_summary_observations.log"

    benchmark:
        f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/benchmarks/biom_summary_observations.tsv"

    shell:
        r"""
        set -euo pipefail

        biom summarize-table -i {input.biom:q} \
            -o {output.biom_obs:q} \
            --observations \
            > {log.stdout:q} 2>&1
        """


rule kraken_biom_convert:
    message:
        "[biom convert] converting {wildcards.database} {wildcards.marker} BIOM to TSV"

    conda:
        str(SHARED_ENVS_DIR / "kraken_biom.yaml")

    input:
        biom=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/taxonomy/taxonomy.biom"

    output:
        biom_tsv=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/taxonomy/taxonomy.tsv"

    log:
        stdout=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/logs/biom_convert.log"

    benchmark:
        f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/benchmarks/biom_convert.tsv"

    shell:
        r"""
        set -euo pipefail

        biom convert \
            -i {input.biom:q} \
            -o {output.biom_tsv:q} \
            --to-tsv \
            --header-key taxonomy \
            > {log.stdout:q} 2>&1
        """


rule biom_to_phyloseq_raw:
    message:
        "[phyloseq] Creating raw {wildcards.marker} phyloseq object from {wildcards.database}"

    conda:
        str(SHARED_ENVS_DIR / "r_phyloseq.yaml")

    input:
        biom=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/taxonomy/taxonomy.biom"

    output:
        rds=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/phyloseq/phyloseq.rds"

    log:
        stdout=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/logs/biom_to_phyloseq.log"

    benchmark:
        f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/benchmarks/biom_to_phyloseq.tsv"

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
            compress="xz"
        )
        ' {input.biom:q} {output.rds:q} > {log.stdout:q} 2>&1
        """
