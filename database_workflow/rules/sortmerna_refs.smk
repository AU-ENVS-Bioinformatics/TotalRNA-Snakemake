################################################################################
# COMBINE SILVA LSU AND SSU REFERENCE FASTA
################################################################################

rule silva_combine_ssu_lsu:
    message:
        "[SILVA] Concatenate LSU and SSU reference FASTA"

    conda:
        str(DATABASE_ENVS_DIR / "silva_postprocess.yaml")

    input:
        lsu=f"{SILVA_DIR}/LSU/fasta/SILVA_{SILVA_VERSION}_LSURef_NR99_tax_silva_trunc.fasta",
        ssu=f"{SILVA_DIR}/SSU/fasta/SILVA_{SILVA_VERSION}_SSURef_NR99_tax_silva_trunc.fasta"

    output:
        fasta=ensure(
            f"{SILVA_DIR}/SSU_LSU/fasta/SILVA_{SILVA_VERSION}_SSU_LSURef_NR99_tax_silva_trunc.fasta",
            non_empty=True,
        ),
        ids=ensure(
            f"{SILVA_DIR}/SSU/fasta/SILVA_{SILVA_VERSION}_SSURef_NR99_tax_silva_trunc.contigs_ids",
            non_empty=True,
        )

    log:
        stdout=f"{SILVA_DIR}/logs/SSU_LSU_combine.log"

    benchmark:
        f"{SILVA_DIR}/benchmarks/SSU_LSU_combine.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        exec 2> {log.stdout:q}

        (
            sed 's/^>/>LSU_/' {input.lsu:q}
            sed 's/^>/>SSU_/' {input.ssu:q}
        ) > {output.fasta:q}

        awk '/^>/ {{ print "SSU_" substr($1, 2) }}' \
            {input.ssu:q} \
            > {output.ids:q}
        """