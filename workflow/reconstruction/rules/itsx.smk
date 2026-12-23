rule ITSx:
    message:
        "[ITSx] Extracting ITS regions from the reconstructed ITS candidates for {wildcards.sample}"

    conda:
        str(ASSEMBLY_ENVS_DIR / "itsx.yaml")

    input:
        transcripts=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/rnaspades/transcripts.fasta"

    output:
        its1=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx.ITS1.fasta",
        five_8s=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx.5_8S.fasta",
        its2=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx.ITS2.fasta",
        full=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx.full.fasta",
        its1_partial=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx.ITS1.full_and_partial.fasta",
        five_8s_partial=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx.5_8S.full_and_partial.fasta",
        its2_partial=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx.ITS2.full_and_partial.fasta",
        full_partial=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx.full_and_partial.fasta",
        summary=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx.summary.txt"

    params:
        options=config["reconstruction"]["itsx"].get("options", ""),
        species=config["reconstruction"]["itsx"].get("species", "Fungi"),
        regions=config["reconstruction"]["itsx"].get("regions", "ITS1,5.8S,ITS2"),
        output_prefix=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx"

    threads:
        config["reconstruction"]["itsx"].get("threads", 12)

    log:
        stdout=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx.log"

    benchmark:
        f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx_benchmark.tsv"

    shell:
        r"""
        set -euo pipefail

        ITSx \
            -i {input.transcripts:q} \
            -o {params.output_prefix:q} \
            -t {params.species:q} \
            --cpu {threads} \
            --save_regions {params.regions:q} \
            {params.options} \
            > {log.stdout:q} 2>&1
        touch {output.its1:q} {output.five_8s:q} {output.its2:q} {output.full:q} {output.its1_partial:q} {output.five_8s_partial:q} {output.its2_partial:q} {output.full_partial:q}
        """
