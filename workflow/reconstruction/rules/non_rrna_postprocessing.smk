################################################################################
# NON-rRNA: REMOVE CONTIGS WITH >90% ncRNA COVERAGE
################################################################################

rule coassembly_filter_ncrna:
    message:
        "[ncRNA filtering] Filtering non-rRNA contigs by ncRNA coverage"

    input:
        fasta=f"{ASSEMBLY_DIR}/coassembly/non_rRNA/postprocessing/non_rRNA_dereplicated.fasta",
        tblout=f"{ASSEMBLY_DIR}/coassembly/non_rRNA/postprocessing/non_rRNA_rfam_hits.tbl"

    output:
        fasta=f"{ASSEMBLY_DIR}/coassembly/non_rRNA/final/transcript.fasta",
        removed=f"{ASSEMBLY_DIR}/coassembly/non_rRNA/postprocessing/non_rRNA_removed_ncrna.fasta",
        removed_report=f"{ASSEMBLY_DIR}/coassembly/non_rRNA/postprocessing/non_rRNA_removed_ncrna_report.tsv"

    params:
        script=f"{workflow.basedir}/reconstruction/scripts/filter_ncrna.py",
        coverage=config["reconstruction"]["coassembly_postprocessing"]["non_rRNA"].get("ncrna_min_contig_coverage", 0.90)

    threads:
        1

    log:
        stdout=f"{ASSEMBLY_DIR}/coassembly/non_rRNA/logs/non_rRNA_filter_ncrna.log"

    shell:
        r"""
        set -euo pipefail

        python3 {params.script:q} \
            --fasta {input.fasta:q} \
            --tblout {input.tblout:q} \
            --output {output.fasta:q} \
            --removed_out {output.removed:q} \
            --removed_report {output.removed_report:q} \
            --max-ncrna-coverage {params.coverage} \
            > {log.stdout:q} 2>&1
        """
