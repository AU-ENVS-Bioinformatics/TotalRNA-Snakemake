################################################################################
# DOWNLOAD UNITE FUNGAL ITS REFERENCE
################################################################################

rule unite_download:
    message:
        "[UNITE] Discover and download the standard fungal FASTA for {params.version}"

    conda:
        str(DATABASE_ENVS_DIR / "download.yaml")

    input:
        script=str(UNITE_SCRIPT)

    output:
        fasta=ensure(
            f"{UNITE_DIR}/fasta/sh_general_release_dynamic.fasta",
            non_empty=True,
        ),
        source=ensure(
            f"{UNITE_DIR}/fasta/source_filename.txt",
            non_empty=True,
        )

    params:
        version=UNITE_VERSION,
        date_args=["--date", UNITE_RELEASE] if UNITE_RELEASE else []

    log:
        stdout=f"{UNITE_DIR}/logs/unite_download.log"

    benchmark:
        f"{UNITE_DIR}/benchmarks/unite_download.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        exec > {log.stdout:q} 2>&1

        work=$(mktemp -d {output.fasta:q}.tmp.XXXXXX)

        trap 'rm -rf -- "$work"' EXIT

        python {input.script:q} \
            --version {params.version:q} \
            {params.date_args:q} \
            --output-dir "$work"

        shopt -s nullglob

        set -- "$work"/sh_general_release_dynamic_??.??.????.fasta

        if [[ $# -ne 1 ]]; then
            echo "Expected exactly one dated standard fungal FASTA"
            exit 1
        fi

        basename -- "$1" > {output.source:q}

        mv -- "$1" {output.fasta:q}
        """