################################################################################
# DECOMPRESS SILVA FASTA
################################################################################
rule silva_decompress:
    message:
        "[SILVA] Decompress {wildcards.marker} reference FASTA"

    conda:
        str(DATABASE_ENVS_DIR / "silva_postprocess.yaml")

    wildcard_constraints:
        marker="SSU|LSU"

    input:
        archive=(
            f"{SILVA_DIR}/{{marker}}/fasta/"
            f"SILVA_{SILVA_VERSION}_{{marker}}Ref_NR99_tax_silva_trunc.fasta.gz"
        )

    output:
        fasta=ensure(
            f"{SILVA_DIR}/{{marker}}/fasta/"
            f"SILVA_{SILVA_VERSION}_{{marker}}Ref_NR99_tax_silva_trunc.fasta",
            non_empty=True,
        )

    log:
        stdout=f"{SILVA_DIR}/logs/{{marker}}_decompress.log"

    benchmark:
        f"{SILVA_DIR}/benchmarks/{{marker}}_decompress.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        gzip -dc -- {input.archive:q} \
            > {output.fasta:q} \
            2> {log.stdout:q}
        """


################################################################################
# EXTRACT SILVA SSU DOMAIN AND CONVERT RNA TO DNA
################################################################################
rule silva_domain:
    message:
        "[SILVA] Extract {wildcards.domain} SSU sequences and convert to DNA"

    conda:
        str(DATABASE_ENVS_DIR / "silva_postprocess.yaml")

    wildcard_constraints:
        domain="bacteria|archaea"

    input:
        fasta=(
            f"{SILVA_DIR}/SSU/fasta/"
            f"SILVA_{SILVA_VERSION}_SSURef_NR99_tax_silva_trunc.fasta"
        )

    output:
        fasta=ensure(
            f"{SILVA_DIR}/SSU/SILVA_{SILVA_VERSION}_SSU_{{domain}}/"
            f"SILVA_{SILVA_VERSION}_{{domain}}_SSU.dna.fasta",
            non_empty=True,
        )

    params:
        domain=lambda wc: wc.domain.capitalize()

    log:
        stdout=f"{SILVA_DIR}/logs/SSU_{{domain}}_domain.log"

    benchmark:
        f"{SILVA_DIR}/benchmarks/SSU_{{domain}}_domain.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        LC_ALL=C awk -v domain={params.domain:q} '
            /^>/ {{
                keep = ($0 ~ ("^>[^[:space:]]+[[:space:]]+" domain ";"))
                if (keep) print
                next
            }}
            keep {{
                gsub(/U/, "T")
                gsub(/u/, "t")
                print
            }}
        ' {input.fasta:q} > {output.fasta:q} 2> {log.stdout:q}
        """