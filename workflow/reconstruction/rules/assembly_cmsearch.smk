"""Chunked Rfam cmsearch for coassembly and cross-assembly FASTAs.

This replaces the single assembly_cmsearch rule in
reconstruction/rules/coassembly_postprocessing.smk. It preserves the merged
*_rfam_hits.tbl output paths used by the non-rRNA and SSU filtering rules.
"""

import os
from snakemake.io import glob_wildcards

################################################################################
# INFERNAL SOFTWARE VERSION
################################################################################

# Record the installed Infernal version and ensure that its Conda environment
# is referenced during initial DAG construction.
#
# The assembly_cmsearch_chunk jobs are dynamically discovered following
# checkpoint evaluation. Without an initial reference to this environment,
# Snakemake was observed to incorrectly report software environment changes
# during subsequent executions of an unchanged workflow.
#
# This rule preserves checkpoint-based parallelisation and default software
# environment provenance tracking.
#
# Observed with Snakemake 9.22.0 and 9.27.2.
# Workaround validated with Snakemake 9.22.0.

rule assembly_cmsearch_version:
    message:
        "[Infernal] Record cmsearch software version"

    conda:
        str(ASSEMBLY_ENVS_DIR / "infernal.yaml")

    output:
        version=f"{ASSEMBLY_DIR}/versions/cmsearch.txt"

    log:
        stdout=f"{ASSEMBLY_DIR}/logs/cmsearch_version.log"

    benchmark:
        f"{ASSEMBLY_DIR}/benchmarks/cmsearch_version.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        cmsearch -h \
            > {output.version:q} \
            2> {log.stdout:q}
        """

checkpoint assembly_cmsearch_split:
    message:
        "[SeqKit] Splitting {wildcards.assembly}/{wildcards.target} for Rfam cmsearch"

    conda:
        str(SHARED_ENVS_DIR / "seqkit.yaml")

    wildcard_constraints:
        assembly="coassembly|cross_assembly",
        target=ASSEMBLY_POSTPROCESSING_TARGET_PATTERN

    input:
        fasta=(
            f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/postprocessing/{{target}}_dereplicated.fasta"
        )

    output:
        chunks=directory(
            f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/postprocessing/cmsearch_chunks"
        )

    params:
        chunk_size=(
            config["reconstruction"]["coassembly_postprocessing"]["cmsearch"].get("chunk_size", 5000)
        )

    log:
        stdout=f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/logs/{{target}}_cmsearch_split.log"

    benchmark:
        f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/benchmarks/{{target}}_cmsearch_split.benchmark.tsv"

    shell:
        r"""
        set -euo pipefail

        # Clear old parts so a smaller new split cannot leave stale chunks.
        rm -rf -- {output.chunks:q}
        mkdir -p -- {output.chunks:q}
        
        if [[ -s {input.fasta:q} ]]; then
            seqkit split2 \
                --by-size {params.chunk_size} \
                --out-dir {output.chunks:q} \
                {input.fasta:q} \
                > {log.stdout:q} 2>&1
        else
            printf 'Input FASTA is empty; no cmsearch chunks created.\n' \
                > {log.stdout:q}
        fi
        """

def assembly_cmsearch_chunk_tblouts(wildcards):
    """Return chunk-table paths after the split checkpoint has completed."""
    split_job = checkpoints.assembly_cmsearch_split.get(
        assembly=wildcards.assembly,
        target=wildcards.target,
    )
    chunk_dir = str(split_job.output.chunks)
    chunk_pattern = os.path.join(
        chunk_dir,
        f"{wildcards.target}_dereplicated.part_{{chunk}}.fasta",
    )
    chunks = sorted(glob_wildcards(chunk_pattern).chunk)
    return [
        f"{ASSEMBLY_DIR}/{wildcards.assembly}/{wildcards.target}/postprocessing/cmsearch_results/{wildcards.target}_dereplicated.part_{chunk}.tbl"
        for chunk in chunks
    ]

rule assembly_cmsearch_chunk:
    message:
        "[Infernal] Rfam search for {wildcards.assembly}/{wildcards.target}, chunk {wildcards.chunk}"

    conda:
        str(ASSEMBLY_ENVS_DIR / "infernal.yaml")

    wildcard_constraints:
        assembly="coassembly|cross_assembly",
        target=ASSEMBLY_POSTPROCESSING_TARGET_PATTERN,
        chunk=r"\d+"

    input:
        fasta=f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/postprocessing/cmsearch_chunks/{{target}}_dereplicated.part_{{chunk}}.fasta"

    output:
        tblout=f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/postprocessing/cmsearch_results/{{target}}_dereplicated.part_{{chunk}}.tbl"

    params:
        database=lambda wc: config["reconstruction"]["coassembly_postprocessing"][wc.target]["rfam_database"],
        options=config["reconstruction"]["coassembly_postprocessing"]["cmsearch"].get("options", "--cut_ga")

    threads:
        config["reconstruction"]["coassembly_postprocessing"]["cmsearch"].get("threads", 2)

    log:
        stdout=f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/logs/{{target}}_cmsearch_{{chunk}}.log",
        time=f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/logs/{{target}}_cmsearch_{{chunk}}_time.txt"
        
    benchmark:
        f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/benchmarks/{{target}}_cmsearch_{{chunk}}.benchmark.tsv"

    shell:
        r"""
        set -euo pipefail

        /usr/bin/time -v -o {log.time:q} \
            cmsearch \
                --cpu {threads} \
                --noali \
                {params.options} \
                --tblout {output.tblout:q} \
                -o /dev/null \
                {params.database:q} \
                {input.fasta:q} \
                > {log.stdout:q} 2>&1
        """


rule assembly_cmsearch_merge:
    message:
        "[Infernal] Merging Rfam hits for {wildcards.assembly}/{wildcards.target}"

    wildcard_constraints:
        assembly="coassembly|cross_assembly",
        target=ASSEMBLY_POSTPROCESSING_TARGET_PATTERN

    input:
        tblouts=assembly_cmsearch_chunk_tblouts

    output:
        tblout=f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/postprocessing/{{target}}_rfam_hits.tbl"

    run:
        with open(output.tblout, "w") as merged:
            if not input.tblouts:
                # The downstream coverage filters accept a comment-only table.
                merged.write("# No sequences available for Rfam cmsearch.\n")
            else:
                for index, tblout in enumerate(sorted(input.tblouts)):
                    with open(tblout) as part:
                        for line in part:
                            # Keep one cmsearch header and all hit rows.
                            if line.startswith("#"):
                                if index == 0:
                                    merged.write(line)
                            else:
                                merged.write(line)
