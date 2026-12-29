################################################################################
# CREATE SILVA SSU NUCLEOTIDE BLAST DATABASE
################################################################################
rule silva_blastdb:
    message:
        "[SILVA] Build {wildcards.domain} SSU BLAST database"

    conda:
        str(DATABASE_ENVS_DIR / "blastn.yaml")

    wildcard_constraints:
        domain="bacteria|archaea"

    input:
        fasta=f"{SILVA_DIR}/SSU/SILVA_{SILVA_VERSION}_SSU_{{domain}}/SILVA_{SILVA_VERSION}_{{domain}}_SSU.dna.fasta"

    output:
        db=directory(
            f"{SILVA_DIR}/SSU/SILVA_{SILVA_VERSION}_SSU_{{domain}}/blast_db"
        )

    params:
        prefix=f"{SILVA_DIR}/SSU/SILVA_{SILVA_VERSION}_SSU_{{domain}}/blast_db/SILVA_{SILVA_VERSION}_SSU_{{domain}}"

    log:
        stdout=f"{SILVA_DIR}/logs/SSU_{{domain}}_blastdb.log"

    benchmark:
        f"{SILVA_DIR}/benchmarks/SSU_{{domain}}_blastdb.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        mkdir -p {output.db:q}

        (
            makeblastdb \
                -in {input.fasta:q} \
                -dbtype nucl \
                -parse_seqids \
                -out {params.prefix:q}

            blastdbcmd \
                -db {params.prefix:q} \
                -dbtype nucl \
                -info

        ) > {log.stdout:q} 2>&1
        """