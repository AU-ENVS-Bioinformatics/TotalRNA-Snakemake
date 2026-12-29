################################################################################
# DOWNLOAD SILVA REFERENCE FASTA
################################################################################
rule silva_fasta:
    message:
        "[SILVA] Download and verify {wildcards.marker} reference FASTA"

    conda:
        str(DATABASE_ENVS_DIR / "download.yaml")

    wildcard_constraints:
        marker="SSU|LSU"

    output:
        fasta=(
            f"{SILVA_DIR}/{{marker}}/fasta/SILVA_{SILVA_VERSION}_{{marker}}Ref_NR99_tax_silva_trunc.fasta.gz"
        )

    params:
        script=str(DATABASE_SCRIPTS_DIR / "silva_download.py"),
        database_root=str(DATABASE_ROOT),
        version=SILVA_VERSION,
        resource="fasta"

    log:
        stdout=f"{SILVA_DIR}/logs/{{marker}}_fasta.log"

    benchmark:
        f"{SILVA_DIR}/benchmarks/{{marker}}_fasta.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        python {params.script:q} \
            --version {params.version:q} \
            --resource {params.resource:q} \
            --marker {wildcards.marker:q} \
            --db-root {params.database_root:q} \
            > {log.stdout:q} 2>&1
        """


################################################################################
# DOWNLOAD SILVA KRAKEN2 DATABASE
################################################################################
rule silva_kraken:
    message:
        "[SILVA] Download and verify Kraken2 SSU database"

    conda:
        str(DATABASE_ENVS_DIR / "download.yaml")

    output:
        archive=f"{SILVA_DIR}/SSU/kraken/{SILVA_KRAKEN_VERSION}/SILVA_{SILVA_VERSION.replace('.', '_')}_k2db.tgz"

    params:
        script=str(DATABASE_SCRIPTS_DIR / "silva_download.py"),
        database_root=str(DATABASE_ROOT),
        version=SILVA_VERSION,
        kraken_version=SILVA_KRAKEN_VERSION,
        resource="kraken",
        marker="SSU"

    log:
        stdout=f"{SILVA_DIR}/logs/SSU_kraken_{SILVA_KRAKEN_VERSION}.log"

    benchmark:
        f"{SILVA_DIR}/benchmarks/SSU_kraken_{SILVA_KRAKEN_VERSION}.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        python {params.script:q} \
            --version {params.version:q} \
            --resource {params.resource:q} \
            --marker {params.marker:q} \
            --kraken-version {params.kraken_version:q} \
            --db-root {params.database_root:q} \
            > {log.stdout:q} 2>&1
        """