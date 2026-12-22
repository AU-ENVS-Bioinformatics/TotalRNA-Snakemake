################################################################################
# ITS BLASTN TAXONOMY AGAINST UNITE
################################################################################

rule blastn_its_unite:
    conda:
        str(SHARED_ENVS_DIR / "blastn.yaml")
    wildcard_constraints:
        region=ITS_REGION_PATTERN
    message:
        "[BLASTN] Classifying {wildcards.region} sequences from {wildcards.sample} against UNITE"
    input:
        query=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/filtered/{{sample}}_ITSx.{{region}}.full_and_partial.fasta"
    output:
        hits=f"{TAXONOMY_ASSEMBLY_DIR}/{{sample}}/ITS/{{region}}/blastn/{{sample}}.{{region}}.UNITE.blastn.tsv"
    log:
        stdout=f"{TAXONOMY_ASSEMBLY_DIR}/{{sample}}/ITS/{{region}}/blastn/logs/{{sample}}.{{region}}.UNITE.blastn.log"
    benchmark:
        f"{TAXONOMY_ASSEMBLY_DIR}/{{sample}}/ITS/{{region}}/blastn/benchmarks/{{sample}}.{{region}}.UNITE.blastn.txt"
    params:
        db=config["taxonomy"]["ITS"]["blastn"]["database"],
        options=config["taxonomy"]["ITS"]["blastn"].get("options", ""),
    threads:
        config["taxonomy"]["ITS"]["blastn"].get("threads", 12)
    shell:
        r"""
        set -euo pipefail

        mkdir -p $(dirname {output.hits})

        if [[ -s {input.query} ]]; then
            blastn \
                -query {input.query} \
                -db {params.db} \
                -num_threads {threads} \
                -out {output.hits} \
                -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend qlen sstart send slen qcovs qcovhsp evalue bitscore stitle" \
                {params.options} \
                > {log.stdout} 2>&1
        else
            : > {output.hits}
            echo "[BLASTN] Empty input FASTA: {input.query}" > {log.stdout}
        fi
        """