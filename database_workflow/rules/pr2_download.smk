################################################################################
# DOWNLOAD PR2 SSU MOTHUR REFERENCES
################################################################################

rule pr2_download:
    message:
        "[PR2] Download and verify SSU mothur {wildcards.kind}"

    conda:
        str(DATABASE_ENVS_DIR / "download.yaml")

    wildcard_constraints:
        kind="fasta|tax"

    output:
        archive=ensure(
            f"{PR2_DIR}/SSU/mothur/pr2_version_{PR2_VERSION}_SSU_mothur.{{kind}}.gz",
            non_empty=True,
        )

    params:
        script=str(DATABASE_SCRIPTS_DIR / "pr2_download.py"),
        version=PR2_VERSION,
        database_root=str(DATABASE_ROOT)

    log:
        stdout=f"{PR2_DIR}/logs/SSU_mothur_{{kind}}_download.log"

    benchmark:
        f"{PR2_DIR}/benchmarks/SSU_mothur_{{kind}}_download.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        python {params.script:q} \
            --version {params.version:q} \
            --db-root {params.database_root:q} \
            --resource {wildcards.kind:q} \
            > {log.stdout:q} 2>&1
        """


################################################################################
# DECOMPRESS PR2 SSU MOTHUR REFERENCES
################################################################################

rule pr2_decompress:
    message:
        "[PR2] Decompress SSU mothur {wildcards.kind}"

    conda:
        str(DATABASE_ENVS_DIR / "download.yaml")

    wildcard_constraints:
        kind="fasta|tax"

    input:
        archive=f"{PR2_DIR}/SSU/mothur/pr2_version_{PR2_VERSION}_SSU_mothur.{{kind}}.gz"

    output:
        reference=ensure(
            f"{PR2_DIR}/SSU/mothur/pr2_version_{PR2_VERSION}_SSU_mothur.{{kind}}",
            non_empty=True,
        )

    log:
        stdout=f"{PR2_DIR}/logs/SSU_mothur_{{kind}}_decompress.log"

    benchmark:
        f"{PR2_DIR}/benchmarks/SSU_mothur_{{kind}}_decompress.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        gzip -dc -- {input.archive:q} \
            > {output.reference:q} \
            2> {log.stdout:q}
        """