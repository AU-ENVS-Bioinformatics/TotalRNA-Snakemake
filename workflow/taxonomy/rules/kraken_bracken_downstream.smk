from pathlib import Path

ENVS_DIR = Path(workflow.basedir) / "taxonomy/envs"

rule kraken_biom:
    conda:
        str(SHARED_ENVS_DIR / "kraken_biom.yaml")
    message:
        "[Kraken-Biom] Combining {wildcards.marker} reports across samples against {wildcards.database}"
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
    log:
        stdout=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/logs/kraken_biom.log"
    benchmark:
        f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/benchmarks/kraken_biom.txt"
    params:
        options=lambda wc: biom_options(wc, config=config),
        level=lambda wc: biom_level(wc, config=config),
    shell:
        r"""
        mkdir -p $(dirname {output.biom})

        kraken-biom {input.reports} \
            -o {output.biom} \
            {params.level} \
            {params.options} \
            > {log.stdout} 2>&1
        """

#kraken-biom *.k2report -o bracken_genus.biom --min S --max D
rule biom_table_stats_qualitative:
    conda:
        str(SHARED_ENVS_DIR / "kraken_biom.yaml")
    message:
        "[biom summarize-table] Creating qualitative {wildcards.marker} summary for against {wildcards.database}"
    input:
        biom=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/taxonomy/taxonomy.biom"
    output:
        biom_qual=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/statistics/taxonomy_qualitative.txt"
    log:
        stdout=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/logs/biom_summary_qualitative.log"
    benchmark:
        f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/benchmarks/biom_summary_qualitative.txt"
    shell:
        r"""
        mkdir -p $(dirname {output.biom_qual})

        biom summarize-table -i {input.biom} \
            -o {output.biom_qual} \
            --qualitative \
            > {log.stdout} 2>&1
        """

rule biom_table_stats_observations:
    conda:
        str(SHARED_ENVS_DIR / "kraken_biom.yaml")
    message:
        "[biom summarize-table] Creating {wildcards.marker} observation summary for {wildcards.database}"
    input:
        biom=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/taxonomy/taxonomy.biom"
    output:
        biom_obs=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/statistics/taxonomy_observations.txt"
    log:
        stdout=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/logs/biom_summary_observations.log"
    benchmark:
        f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/benchmarks/biom_summary_observations.txt"
    shell:
        r"""
        mkdir -p $(dirname {output.biom_obs})

        biom summarize-table -i {input.biom} \
            -o {output.biom_obs} \
            --observations \
            > {log.stdout} 2>&1
        """

rule kraken_biom_convert:
    conda:
        str(SHARED_ENVS_DIR / "kraken_biom.yaml")
    message:
        "[biom convert] converting {wildcards.database} {wildcards.marker} BIOM to TSV"
    input:
        biom=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/taxonomy/taxonomy.biom"
    output:
        biom_tsv=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/taxonomy/taxonomy.tsv"
    log:
        f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/logs/biom_convert.log"
    benchmark:
        f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/benchmarks/biom_convert.txt"
    shell:
        r"""
        mkdir -p $(dirname {output.biom_tsv})

        biom convert -i {input.biom} -o {output.biom_tsv} --to-tsv --header-key taxonomy > {log} 2>&1
        """

rule biom_to_phyloseq_raw:
    conda:
        str(SHARED_ENVS_DIR / "r_phyloseq.yaml")
    message:
        "[phyloseq] Creating raw {wildcards.marker} phyloseq object from {wildcards.database}"
    input:
        biom=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/taxonomy/taxonomy.biom"
    output:
        rds=f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/phyloseq/phyloseq.rds"
    log:
        f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/logs/biom_to_phyloseq.log"
    benchmark:
        f"{TAXONOMY_READ_DIR}/summary/{{marker}}/{{database}}/benchmarks/biom_to_phyloseq.txt"
    shell:
        r"""
        mkdir -p $(dirname {output.rds})

        Rscript -e '
        suppressPackageStartupMessages({{
            library(biomformat)
            library(phyloseq)
        }})

        physeq <- import_biom("{input.biom}")

        saveRDS(
            physeq,
            file="{output.rds}",
            compress="xz"
        )
        ' > {log} 2>&1
        """

#rule biom_to_phyloseq_filtered:
#    conda:
#        str(SHARED_ENVS_DIR / "r_phyloseq.yaml")
#    message:
#        "[phyloseq] Creating filtered {wildcards.marker} phyloseq object from {wildcards.database}, by removing multi-cellular organism "
#    input:
#        biom=f"{TAXONOMY_DIR}/summary/{{marker}}/{{database}}/taxonomy/taxonomy.biom"
#    output:
#        rds=f"{TAXONOMY_DIR}/summary/{{marker}}/{{database}}/phyloseq/phyloseq_filtered.rds"
#    log:
#        f"{TAXONOMY_DIR}/summary/{{marker}}/{{database}}/logs/biom_to_phyloseq.log"
#    benchmark:
#        f"{TAXONOMY_DIR}/summary/{{marker}}/{{database}}/benchmarks/biom_to_phyloseq.txt"
#    params:
#        prefix=f"{TAXONOMY_DIR}/summary/{{marker}}/{{database}}/"
#    shell:
#        r"""
#        Rscript {SCRIPTS_DIR}/biom_to_phyloseq.R {input.biom} {output.rds} {params.prefix} > {log} 2>&1
#        """

#mamba create -n kraken_biom_test -c conda-forge -c bioconda python=3.10 kraken-biom biom-format