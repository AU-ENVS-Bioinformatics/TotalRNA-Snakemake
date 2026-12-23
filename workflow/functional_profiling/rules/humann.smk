rule concat_sample_pe_reads:
    message:
        "[Concatenate] Concatenate paired-end reads for {wildcards.sample}"

    conda:
        str(FUNCTIONAL_ENVS_DIR / "seqtk.yaml")

    input:
        nonrna_r1=f"{RNA_CLASSIFIED_DIR}/{{sample}}/non_rRNA/{{sample}}_non_rRNA_1.fastq.gz",
        nonrna_r2=f"{RNA_CLASSIFIED_DIR}/{{sample}}/non_rRNA/{{sample}}_non_rRNA_2.fastq.gz",

    output:
        pe_merged_reads=f"{RNA_CLASSIFIED_DIR}/{{sample}}/non_rRNA/{{sample}}_non_rRNA_pe_merged.fastq.gz",

    shell:
        r"""
        set -euo pipefail

        seqtk mergepe {input.nonrna_r1:q} {input.nonrna_r2:q} | gzip > {output.pe_merged_reads:q}
        """

rule humann:
    message:
        "[humann] profiling the presence/absence and abundance of microbial pathways in a community for {wildcards.sample}"

    conda:
        str(FUNCTIONAL_ENVS_DIR / "humann.yaml")

    input:
        merged_pe_reads=rules.concat_sample_pe_reads.output.pe_merged_reads,
        metaphlan_profile=rules.metaphlan.output.metaphlan_profile

    output:
        genefamilies=f"{FUNCTION_DIR_READS}/{{sample}}/humann/{{sample}}_genefamilies.tsv",
        abundance=f"{FUNCTION_DIR_READS}/{{sample}}/humann/{{sample}}_pathabundance.tsv",
        coverage=f"{FUNCTION_DIR_READS}/{{sample}}/humann/{{sample}}_pathcoverage.tsv"

    params:
        result_dir=f"{FUNCTION_DIR_READS}/{{sample}}/humann/",
        nucleotide_db=config["functional_profiling"]["humann"]["nucleotide_database"],
        protein_db=config["functional_profiling"]["humann"]["protein_database"],
        basename=f"{{sample}}",
        options=config["functional_profiling"]["humann"]["options"]

    threads:
        config["functional_profiling"]["humann"].get("threads", 8)

    log:
        stdout=f"{FUNCTION_DIR_READS}/{{sample}}/logs/humann.log",
        time=f"{FUNCTION_DIR_READS}/{{sample}}/benchmarks/humann_time.txt"

    benchmark:
        f"{FUNCTION_DIR_READS}/{{sample}}/benchmarks/humann.tsv"

    shell:
        r"""
        set -euo pipefail

        /usr/bin/time -v -o {log.time:q} \
            humann --input {input.merged_pe_reads:q} \
                --output {params.result_dir:q} \
                --threads {threads} \
                --output-basename {params.basename:q} \
                --taxonomic-profile {input.metaphlan_profile:q} \
                --nucleotide-database {params.nucleotide_db:q} \
                --protein-database {params.protein_db:q} \
                {params.options} \
                > {log.stdout:q} 2>&1
        """