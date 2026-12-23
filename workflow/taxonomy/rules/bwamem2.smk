rule taxonomy_bwamem2_index:
    message:
        "[BWA-MEM2] Indexing the {wildcards.marker} co-assembly"

    conda:
        str(TAXONOMY_ENVS_DIR / "bwamem2_samtools.yaml")

    wildcard_constraints:
        marker=TAXONOMY_ASSEMBLY_MARKER_PATTERN

    input:
        fasta=lambda wc: TAXONOMY_ASSEMBLY_FASTAS[wc.marker]

    output:
        index=multiext(
            TAXONOMY_ASSEMBLY_INDEX_PREFIX,
            ".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac",
        )

    params:
        prefix=TAXONOMY_ASSEMBLY_INDEX_PREFIX

    log:
        stdout=f"{TAXONOMY_ASSEMBLY_DIR}/{{marker}}/logs/bwamem2_index.log"

    shell:
        r"""
        set -euo pipefail

        bwa-mem2 index -p {params.prefix:q} {input.fasta:q} > {log.stdout:q} 2>&1
        """


rule taxonomy_bwamem2_mem:
    message:
        "[BWA-MEM2] Aligning {wildcards.sample} {wildcards.marker} reads to the co-assembly"

    conda:
        str(TAXONOMY_ENVS_DIR / "bwamem2_samtools.yaml")

    wildcard_constraints:
        marker=TAXONOMY_ASSEMBLY_MARKER_PATTERN

    input:
        index=rules.taxonomy_bwamem2_index.output.index,
        read_1=lambda wc: assembly_taxonomy_read(wc, 1, results_dir=RESULTS_DIR),
        read_2=lambda wc: assembly_taxonomy_read(wc, 2, results_dir=RESULTS_DIR)

    output:
        bam=f"{TAXONOMY_ASSEMBLY_DIR}/{{sample}}/{{marker}}/alignment/{{sample}}.bam"

    params:
        prefix=TAXONOMY_ASSEMBLY_INDEX_PREFIX

    threads:
        lambda wc: bwamem_threads(wc, config=config)

    log:
        stdout=f"{TAXONOMY_ASSEMBLY_DIR}/{{sample}}/{{marker}}/logs/{{sample}}.bwamem2.log"

    benchmark:
        f"{TAXONOMY_ASSEMBLY_DIR}/{{sample}}/{{marker}}/benchmarks/{{sample}}.bwamem2.tsv"

    shell:
        r"""
        set -euo pipefail

        bwa_threads=$(( {threads} > 1 ? {threads} - 1 : 1 ))
        (
            bwa-mem2 mem -t "$bwa_threads" {params.prefix:q} \
                {input.read_1:q} \
                {input.read_2:q} |
                samtools sort -o {output.bam:q} -
        ) > {log.stdout:q} 2>&1
        """
