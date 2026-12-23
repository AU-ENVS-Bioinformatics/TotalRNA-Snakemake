################################################################################
# BLAST SAMPLE-DERIVED SSUs AGAINST DOMAIN-SPECIFIC REFERENCES
################################################################################

rule blast_samples_SSU_domains:
    message:
        "[BLASTN] Identify SSU references for domain: {wildcards.domain}"

    conda:
        str(SHARED_ENVS_DIR / "blastn.yaml")

    wildcard_constraints:
        domain=PHYLOGENY_DOMAIN_PATTERN

    input:
        query=f"{ASSEMBLY_DIR}/cross_assembly/SSU/domains/{{domain}}/final/transcript.fasta"

    output:
        tsv=f"{PHYLOGENY_DIR}/{{domain}}/blastn/SSU_blastn_{{domain}}.tsv"

    params:
        db=lambda wc: config["phylogeny"]["blastn"]["databases"][wc.domain],
        options=config["phylogeny"]["blastn"].get("options", "")

    threads:
        config["phylogeny"]["blastn"].get("threads", 12)

    log:
        stdout=f"{PHYLOGENY_DIR}/{{domain}}/blastn/logs/blastn.log",
        time=f"{PHYLOGENY_DIR}/{{domain}}/blastn/benchmarks/blastn_time.txt"

    benchmark:
        f"{PHYLOGENY_DIR}/{{domain}}/blastn/benchmarks/blastn_benchmark.tsv"

    shell:
        r"""
        set -euo pipefail

        if [ ! -s {input.query:q} ]; then
            : > {output.tsv:q}
            : > {log.time:q}
            printf 'No SSU candidates available for %s.\n' {wildcards.domain:q} > {log.stdout:q}
        else
            /usr/bin/time -v -o {log.time:q} \
                blastn \
                    -query {input.query:q} \
                    -db {params.db:q} \
                    -out {output.tsv:q} \
                    -num_threads {threads} \
                    {params.options} \
                    > {log.stdout:q} 2>&1
        fi
        """
