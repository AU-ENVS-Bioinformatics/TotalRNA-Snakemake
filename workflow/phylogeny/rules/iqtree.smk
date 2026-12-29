################################################################################
# MAXIMUM-LIKELIHOOD SSU TREE
################################################################################

rule iqtree_ssu:
    message:
        "[IQ-TREE2] Constructing the SSU tree for {wildcards.domain}"

    conda:
        str(PHYLOGENY_ENVS_DIR / "iqtree.yaml")

    wildcard_constraints:
        domain=PHYLOGENY_DOMAIN_PATTERN

    input:
        trimmed=f"{PHYLOGENY_DIR}/{{domain}}/mafft/samples_SSU_{{domain}}_references_mafft_trim.fasta"

    output:
        tree=f"{PHYLOGENY_DIR}/{{domain}}/tree/samples_SSU_{{domain}}.treefile",
        iqtree=f"{PHYLOGENY_DIR}/{{domain}}/tree/samples_SSU_{{domain}}.iqtree"

    params:
        prefix=f"{PHYLOGENY_DIR}/{{domain}}/tree/samples_SSU_{{domain}}",
        options=lambda wc: config["phylogeny"]["iqtree"][wc.domain].get("options", ""),
        seed=config["phylogeny"]["iqtree"].get("seed", 42)

    threads:
        config["phylogeny"]["iqtree"].get("threads", 12)

    log:
        stdout=f"{PHYLOGENY_DIR}/{{domain}}/tree/logs/iqtree.log",
        time=f"{PHYLOGENY_DIR}/{{domain}}/tree/benchmarks/iqtree_time.txt"

    benchmark:
        f"{PHYLOGENY_DIR}/{{domain}}/tree/benchmarks/iqtree.tsv"

    shell:
        r"""
        set -euo pipefail

        /usr/bin/time -v -o {log.time:q} \
            iqtree2 \
                -s {input.trimmed:q} \
                -pre {params.prefix:q} \
                -T {threads} \
                {params.options} \
                -redo \
                -seed {params.seed} \
                > {log.stdout:q} 2>&1
        """
