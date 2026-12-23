################################################################################
# ALIGN SAMPLE-DERIVED SSUS AND REFERENCES
################################################################################

rule mafft_ssu:
    message:
        "[MAFFT] Aligning SSUs and references for {wildcards.domain}"

    conda:
        str(PHYLOGENY_ENVS_DIR / "mafft.yaml")

    wildcard_constraints:
        domain=PHYLOGENY_DOMAIN_PATTERN

    input:
        fasta=f"{PHYLOGENY_DIR}/{{domain}}/references/samples_SSU_{{domain}}_with_references.fasta"

    output:
        alignment=f"{PHYLOGENY_DIR}/{{domain}}/mafft/samples_SSU_{{domain}}_references_mafft.fasta"

    threads:
        config["phylogeny"]["mafft"].get("threads", 12)

    log:
        stdout=f"{PHYLOGENY_DIR}/{{domain}}/mafft/logs/mafft.log",
        time=f"{PHYLOGENY_DIR}/{{domain}}/mafft/benchmarks/mafft_time.txt"

    benchmark:
        f"{PHYLOGENY_DIR}/{{domain}}/mafft/benchmarks/mafft.tsv"

    shell:
        r"""
        set -euo pipefail

        /usr/bin/time -v -o {log.time:q} \
            mafft \
                --auto \
                --thread {threads} \
                {input.fasta:q} \
                > {output.alignment:q} \
                2> {log.stdout:q}
        """
