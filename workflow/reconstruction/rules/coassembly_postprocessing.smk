################################################################################
# ASSEMBLY LENGTH FILTERING
################################################################################

rule assembly_length_filter:
    message:
        "[SeqKit] Length filtering {wildcards.assembly}/{wildcards.target}"

    conda:
        str(SHARED_ENVS_DIR / "seqkit.yaml")

    wildcard_constraints:
        assembly="coassembly|cross_assembly",
        target=ASSEMBLY_POSTPROCESSING_TARGET_PATTERN

    input:
        transcripts=lambda wc: assembly_postprocessing_input(
            wc,
            results_dir=RESULTS_DIR,
            config=config,
        )

    output:
        filtered=f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/postprocessing/{{target}}_length_filtered.fasta"

    params:
        minlength=lambda wc: (
            config["reconstruction"]["coassembly_postprocessing"][wc.target]["minlength"]
        ),
        maxlength=lambda wc: str(
            config["reconstruction"]["coassembly_postprocessing"][wc.target]["maxlength"]
        )

    threads:
        1

    log:
        stdout=f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/logs/{{target}}_length_filter.log"

    shell:
        r"""
        set -euo pipefail

        length_options=(--min-len {params.minlength})
        if [[ {params.maxlength} != None ]]; then
            length_options+=(--max-len {params.maxlength})
        fi
        seqkit seq \
            --remove-gaps \
            --threads {threads} \
            "${{length_options[@]}}" \
            {input.transcripts:q} \
            > {output.filtered:q} \
            2> {log.stdout:q}
        """

################################################################################
# ASSEMBLY EXACT DEREPLICATION
################################################################################

rule assembly_dereplication:
    message:
        "[VSEARCH] Exact dereplication of {wildcards.assembly}/{wildcards.target}"

    conda:
        str(SHARED_ENVS_DIR / "vsearch.yaml")

    wildcard_constraints:
        assembly="coassembly|cross_assembly",
        target=ASSEMBLY_POSTPROCESSING_TARGET_PATTERN

    input:
        fasta=f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/postprocessing/{{target}}_length_filtered.fasta"

    output:
        fasta=f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/postprocessing/{{target}}_dereplicated.fasta",
        uc=f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/postprocessing/{{target}}_dereplicated.uc"

    params:
        minlength=lambda wc: (
            config["reconstruction"]["coassembly_postprocessing"][wc.target]["minlength"]
        ),
        maxlength=lambda wc: (
            config["reconstruction"]["coassembly_postprocessing"][wc.target].get("maxlength") or 2147481646
        ),
        options=config["reconstruction"]["coassembly_postprocessing"].get("dereplicate_options", "")

    threads:
        1

    log:
        stdout=f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/logs/{{target}}_dereplication.log"

    shell:
        r"""
        set -euo pipefail

        if [[ ! -s {input.fasta:q} ]]; then
            : > {output.fasta:q}
            : > {output.uc:q}
            printf 'No contigs passed length filtering.\n' > {log.stdout:q}
        else
            vsearch \
                --derep_fulllength {input.fasta:q} \
                --output {output.fasta:q} \
                --uc {output.uc:q} \
                --minseqlength {params.minlength} \
                --maxseqlength {params.maxlength} \
                {params.options} \
                > {log.stdout:q} 2>&1
        fi
        """
