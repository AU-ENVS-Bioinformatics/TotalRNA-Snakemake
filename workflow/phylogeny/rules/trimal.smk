################################################################################
# TRIM THE SSU ALIGNMENT
################################################################################

rule trimal_ssu:
    message:
        "[trimAl] Trimming the SSU alignment for {wildcards.domain}"

    conda:
        str(PHYLOGENY_ENVS_DIR / "trimal.yaml")

    wildcard_constraints:
        domain=PHYLOGENY_DOMAIN_PATTERN

    input:
        alignment=f"{PHYLOGENY_DIR}/{{domain}}/mafft/samples_SSU_{{domain}}_references_mafft.fasta"

    output:
        trimmed=f"{PHYLOGENY_DIR}/{{domain}}/mafft/samples_SSU_{{domain}}_references_mafft_trim.fasta"

    log:
        stdout=f"{PHYLOGENY_DIR}/{{domain}}/mafft/logs/trimal.log"

    benchmark:
        f"{PHYLOGENY_DIR}/{{domain}}/mafft/benchmarks/trimal.tsv"

    shell:
        r"""
        set -euo pipefail

        trimal \
            -in {input.alignment:q} \
            -out {output.trimmed:q} \
            -automated1 \
            > {log.stdout:q} 2>&1
        """
