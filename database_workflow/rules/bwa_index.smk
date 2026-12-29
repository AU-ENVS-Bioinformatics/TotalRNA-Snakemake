################################################################################
# BUILD BWA-MEM2 INDEX
################################################################################

if QC_INDEX_FILES:

    rule contaminants_bwa_index:
        conda:
            str(DATABASE_ENVS_DIR / "bwa_mem2.yaml")

        message:
            "[CONTAMINANTS] Build BWA-MEM2 index"

        input:
            fasta=QC_CATALOGUE

        output:
            QC_INDEX_FILES

        log:
            stdout=f"{QC_DB}/logs/contaminants_bwa_index.log"

        benchmark:
            f"{QC_DB}/benchmarks/contaminants_bwa_index.benchmark.tsv"

        threads:
            1

        shell:
            r"""
            set -euo pipefail

            bwa-mem2 index \
                {input.fasta:q} \
                > {log.stdout:q} 2>&1
            """