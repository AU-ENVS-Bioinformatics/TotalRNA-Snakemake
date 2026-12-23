rule taxonomy_crest4_phyloseq:
    message:
        "[phyloseq] Converting CREST4 assignments for {wildcards.marker}"

    conda:
        str(SHARED_ENVS_DIR / "r_phyloseq.yaml")

    wildcard_constraints:
        marker=TAXONOMY_ASSEMBLY_MARKER_PATTERN

    input:
        assignments=rules.taxonomy_crest4.output.assignments,
        counts=rules.taxonomy_contig_count_matrix.output.matrix

    output:
        otu=f"{TAXONOMY_ASSEMBLY_DIR}/summary/{{marker}}/crest4/mapped_reads_to_contigs.tsv",
        gg=f"{TAXONOMY_ASSEMBLY_DIR}/summary/{{marker}}/crest4/mapped_reads_to_contigs_gg.tsv",
        rds=f"{TAXONOMY_ASSEMBLY_DIR}/summary/{{marker}}/crest4/physeq.Rds"

    params:
        script=f"{TAXONOMY_SCRIPTS_DIR}/crest4_to_phyloseq.R",

    log:
        stdout=f"{TAXONOMY_ASSEMBLY_DIR}/summary/{{marker}}/logs/crest4_phyloseq.log"

    benchmark:
        f"{TAXONOMY_ASSEMBLY_DIR}/summary/{{marker}}/benchmarks/crest4_phyloseq.tsv"

    shell:
        r"""
        set -euo pipefail

        Rscript {params.script:q} \
            {input.assignments:q} \
            {input.counts:q} \
            {output.otu:q} \
            {output.gg:q} \
            {output.rds:q} \
            > {log.stdout:q} 2>&1
        """
