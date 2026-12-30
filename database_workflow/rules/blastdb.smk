################################################################################
# CREATE SILVA SSU NUCLEOTIDE BLAST DATABASE
################################################################################

if MODULES.get("silva", False) and config["silva"].get("blastdb", False):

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
            db=directory(f"{SILVA_DIR}/SSU/SILVA_{SILVA_VERSION}_SSU_{{domain}}/blast_db")

        params:
            prefix=lambda wc, output: f"{output.db}/SILVA_{SILVA_VERSION}_SSU_{wc.domain}"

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
                makeblastdb -in {input.fasta:q} -dbtype nucl -parse_seqids -out {params.prefix:q}
                blastdbcmd -db {params.prefix:q} -dbtype nucl -info
            ) > {log.stdout:q} 2>&1
            """

################################################################################
# CREATE UNITE FUNGAL ITS BLAST DATABASE
################################################################################

if MODULES.get("unite", False) and config["unite"].get("blastdb", False):

    rule unite_blastdb:
        message:
            "[UNITE] Build fungal ITS nucleotide BLAST database"

        conda:
            str(DATABASE_ENVS_DIR / "blastn.yaml")

        input:
            fasta=f"{UNITE_DIR}/fasta/sh_general_release_dynamic.fasta"

        output:
            db=directory(f"{UNITE_DIR}/blast_db")

        params:
            prefix=f"{UNITE_DIR}/blast_db/UNITE_fungi"

        log:
            stdout=f"{UNITE_DIR}/logs/unite_blastdb.log"

        benchmark:
            f"{UNITE_DIR}/benchmarks/unite_blastdb.benchmark.tsv"

        threads:
            1

        shell:
            r"""
            set -euo pipefail

            exec > {log.stdout:q} 2>&1

            mkdir -p {output.db:q}

            makeblastdb \
                -in {input.fasta:q} \
                -dbtype nucl \
                -out {params.prefix:q}

            blastdbcmd \
                -db {params.prefix:q} \
                -dbtype nucl \
                -info
            """