"""Chunked Rfam cmsearch for coassembly and cross-assembly FASTAs.

This replaces the single assembly_cmsearch rule in
reconstruction/rules/coassembly_postprocessing.smk. It preserves the merged
*_rfam_hits.tbl output paths used by the non-rRNA and SSU filtering rules.
"""

import os
from snakemake.io import glob_wildcards


checkpoint assembly_cmsearch_split:
    conda:
        str(SHARED_ENVS_DIR / "seqkit.yaml")
    wildcard_constraints:
        assembly="coassembly|cross_assembly",
        target=ASSEMBLY_POSTPROCESSING_TARGET_PATTERN
    message:
        "[SeqKit] Splitting {wildcards.assembly}/{wildcards.target} for Rfam cmsearch"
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

        mkdir -p "$(dirname "{output.chunks}")" "$(dirname "{log.stdout}")"

        # Clear old parts so a smaller new split cannot leave stale chunks.
        rm -rf -- "{output.chunks}"
        mkdir -p "{output.chunks}"

        if [[ -s "{input.fasta}" ]]; then
            seqkit split2 \
                --by-size {params.chunk_size} \
                --out-dir "{output.chunks}" \
                "{input.fasta}" \
                > "{log.stdout}" 2>&1
        else
            printf 'Input FASTA is empty; no cmsearch chunks created.\n' \
                > "{log.stdout}"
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
    conda:
        str(ASSEMBLY_ENVS_DIR / "infernal.yaml")
    wildcard_constraints:
        assembly="coassembly|cross_assembly",
        target=ASSEMBLY_POSTPROCESSING_TARGET_PATTERN,
        chunk=r"\d+"
    message:
        "[Infernal] Rfam search for {wildcards.assembly}/{wildcards.target}, "
        "chunk {wildcards.chunk}"
    input:
        fasta=(
            f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/postprocessing/"
            "cmsearch_chunks/{target}_dereplicated.part_{chunk}.fasta"
        )
    output:
        tblout=(
            f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/postprocessing/cmsearch_results/{{target}}_dereplicated.part_{{chunk}}.tbl"
        )
    params:
        database=lambda wc: (
            config["reconstruction"]["coassembly_postprocessing"]
            [wc.target]["rfam_database"]
        ),
        options=(
            config["reconstruction"]["coassembly_postprocessing"]
            ["cmsearch"].get("options", "--cut_ga")
        )
    log:
        stdout=(
            f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/logs/"
            "{target}_cmsearch_{chunk}.log"
        )
    benchmark:
        f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/benchmarks/{{target}}_cmsearch_{{chunk}}.benchmark.tsv"
    threads:
        (
            config["reconstruction"]["coassembly_postprocessing"]
            ["cmsearch"].get("threads", 2)
        )
    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname "{output.tblout}")" "$(dirname "{log.stdout}")"

        cmsearch \
            --cpu {threads} \
            --noali \
            {params.options} \
            --tblout "{output.tblout}" \
            -o /dev/null \
            "{params.database}" \
            "{input.fasta}" \
            > "{log.stdout}" 2>&1
        """


rule assembly_cmsearch_merge:
    wildcard_constraints:
        assembly="coassembly|cross_assembly",
        target=ASSEMBLY_POSTPROCESSING_TARGET_PATTERN
    message:
        "[Infernal] Merging Rfam hits for {wildcards.assembly}/{wildcards.target}"
    input:
        tblouts=assembly_cmsearch_chunk_tblouts
    output:
        tblout=(
            f"{ASSEMBLY_DIR}/{{assembly}}/{{target}}/postprocessing/"
            "{target}_rfam_hits.tbl"
        )
    run:
        from pathlib import Path

        Path(output.tblout).parent.mkdir(parents=True, exist_ok=True)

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
