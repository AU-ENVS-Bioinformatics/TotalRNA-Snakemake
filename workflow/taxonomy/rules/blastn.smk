################################################################################
# ITS BLASTN TAXONOMY AGAINST UNITE
################################################################################
rule blastn_its_unite:
    message:
        "[BLASTN] Classifying {wildcards.region} sequences from {wildcards.sample} against UNITE"

    conda:
        str(SHARED_ENVS_DIR / "blastn.yaml")

    wildcard_constraints:
        region=ITS_REGION_PATTERN

    input:
        query=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/filtered/{{sample}}_ITSx.{{region}}.full_and_partial.fasta"

    output:
        hits=f"{TAXONOMY_ASSEMBLY_DIR}/{{sample}}/ITS/{{region}}/blastn/{{sample}}.{{region}}.UNITE.blastn.tsv"

    params:
        db=config["taxonomy"]["ITS"]["blastn"]["database"],
        options=config["taxonomy"]["ITS"]["blastn"].get("options", ""),

    threads:
        config["taxonomy"]["ITS"]["blastn"].get("threads", 12)

    log:
        stdout=f"{TAXONOMY_ASSEMBLY_DIR}/{{sample}}/ITS/{{region}}/blastn/logs/{{sample}}.{{region}}.UNITE.blastn.log"

    benchmark:
        f"{TAXONOMY_ASSEMBLY_DIR}/{{sample}}/ITS/{{region}}/blastn/benchmarks/{{sample}}.{{region}}.UNITE.blastn.tsv"

    shell:
        r"""
        set -euo pipefail

        if [[ -s {input.query:q} ]]; then
            blastn \
                -query {input.query:q} \
                -db {params.db:q} \
                -num_threads {threads} \
                -out {output.hits:q} \
                -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend qlen sstart send slen qcovs qcovhsp evalue bitscore stitle" \
                {params.options} \
                > {log.stdout:q} 2>&1
        else
            : > {output.hits:q}
            printf '[BLASTN] Empty input FASTA: %s\n' {input.query:q} > {log.stdout:q}
        fi
        """
