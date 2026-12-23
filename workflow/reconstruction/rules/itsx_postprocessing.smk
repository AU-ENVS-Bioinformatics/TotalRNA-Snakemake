################################################################################
# FILTER ITSx REGIONS BY LENGTH
################################################################################

rule filter_itsx_regions:
    message:
        "[ITSx postprocessing] Filtering {wildcards.region} sequences for {wildcards.sample}"

    conda:
        str(SHARED_ENVS_DIR / "seqkit.yaml")

    wildcard_constraints:
        region=r"full|ITS1|5_8S|ITS2"

    input:
        fasta=lambda wc: (
            f"{ASSEMBLY_DIR}/cross_assembly/{wc.sample}/ITS_candidates/ITSx/{wc.sample}_ITSx.full_and_partial.fasta"
            if wc.region == "full"
            else f"{ASSEMBLY_DIR}/cross_assembly/{wc.sample}/ITS_candidates/ITSx/{wc.sample}_ITSx.{wc.region}.full_and_partial.fasta"
        )

    output:
        fasta=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/filtered/{{sample}}_ITSx.{{region}}.full_and_partial.fasta"

    params:
        minlength=lambda wc: config["reconstruction"]["itsx"]["minlength"][wc.region]

    threads:
        1

    log:
        stdout=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/filtered/logs/{{sample}}_{{region}}.log"

    benchmark:
        f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/filtered/benchmarks/{{sample}}_{{region}}.tsv"

    shell:
        r"""
        set -euo pipefail

        if [[ -s {input.fasta:q} ]]; then
            seqkit seq \
                -m {params.minlength} \
                {input.fasta:q} \
                > {output.fasta:q} 2> {log.stdout:q}
        else
            : > {output.fasta:q}
            printf '[ITSx postprocessing] Empty input FASTA: %s\n' {input.fasta:q} > {log.stdout:q}
        fi
        """