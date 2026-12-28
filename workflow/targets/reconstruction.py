from typing import List
from pathlib import Path
from snakemake.io import expand

from utils.reconstruction import (
    validate_reconstruction_config,
    coassembly_targets,
    coassembly_fasta,
    sample_reconstruction_targets,
)


def reconstruction_outputs(
    results_dir: Path,
    samples: List[str],
    config: dict,
) -> List[str]:
    """Return one main output per enabled reconstruction rule."""

    validate_reconstruction_config(config)

    reconstruction = config["reconstruction"]
    assembly_refinement = reconstruction.get("refinement", "coassembly")

    outputs: List[str] = []

    # Co-assemblies and their postprocessing.
    if assembly_refinement in {"coassembly", "both", "all"}:
        targets = coassembly_targets(config)

        outputs += [
            coassembly_fasta(
                results_dir=results_dir,
                config=config,
                target=target,
            )
            for target in targets
        ]

        outputs += expand(
            f"{results_dir}/Assembly/coassembly/{{target}}/postprocessing/{{target}}_length_filtered.fasta",
            target=targets,
        )

        outputs += expand(
            f"{results_dir}/Assembly/coassembly/{{target}}/postprocessing/{{target}}_dereplicated.fasta",
            target=targets,
        )

        outputs += expand(
            f"{results_dir}/Assembly/coassembly/{{target}}/postprocessing/{{target}}_rfam_hits.tbl",
            target=targets,
        )

        if "non_rRNA" in targets:
            outputs.append(
                f"{results_dir}/Assembly/coassembly/non_rRNA/final/transcript.fasta"
            )

        if "SSU" in targets:
            outputs.append(
                f"{results_dir}/Assembly/coassembly/SSU/postprocessing/SSU_rfam_filtered.fasta"
            )
            outputs.append(
                f"{results_dir}/Assembly/coassembly/SSU/final/transcript.fasta"
            )

    # Sample-specific assemblies and postprocessing.
    if assembly_refinement in {"samples", "both", "all"}:
        sample_targets = sample_reconstruction_targets(config)

        if "SSU" in sample_targets:
            outputs += expand(
                f"{results_dir}/Assembly/cross_assembly/{{sample}}/SSU/rnaspades/transcripts.fasta",
                sample=samples,
            )

            outputs += expand(
                f"{results_dir}/Assembly/cross_assembly/{{sample}}/SSU/rnaspades/transcripts_prefixed.fasta",
                sample=samples,
            )

            outputs.append(
                f"{results_dir}/Assembly/cross_assembly/concatenated/SSU/cross_sample_SSU.fasta"
            )

            outputs.append(
                f"{results_dir}/Assembly/cross_assembly/SSU/postprocessing/SSU_length_filtered.fasta"
            )

            outputs.append(
                f"{results_dir}/Assembly/cross_assembly/SSU/postprocessing/SSU_dereplicated.fasta"
            )

            outputs.append(
                f"{results_dir}/Assembly/cross_assembly/SSU/postprocessing/SSU_rfam_hits.tbl"
            )

            outputs.append(
                f"{results_dir}/Assembly/cross_assembly/SSU/postprocessing/SSU_rfam_filtered.fasta"
            )

            outputs += expand(
                f"{results_dir}/Assembly/cross_assembly/SSU/domains/{{domain}}.fasta",
                domain=["archaea", "bacteria", "eukaryotes"],
            )

            outputs += expand(
                f"{results_dir}/Assembly/cross_assembly/SSU/domains/{{domain}}/final/transcript.fasta",
                domain=["archaea", "bacteria", "eukaryotes"],
            )

        if "ITS_candidates" in sample_targets:
            outputs += expand(
                f"{results_dir}/Assembly/cross_assembly/{{sample}}/ITS_candidates/rnaspades/transcripts.fasta",
                sample=samples,
            )

            outputs += expand(
                f"{results_dir}/Assembly/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx.full.fasta",
                sample=samples,
            )

            outputs += expand(
                f"{results_dir}/Assembly/cross_assembly/{{sample}}/ITS_candidates/ITSx/filtered/{{sample}}_ITSx.{{region}}.full_and_partial.fasta",
                sample=samples,
                region=["5_8S", "ITS1", "ITS2"],
            )

            outputs += expand(
                f"{results_dir}/Assembly/cross_assembly/{{sample}}/ITS_candidates/ITSx/{{sample}}_ITSx.full_prefixed.fasta",
                sample=samples,
            )

            outputs.append(
                f"{results_dir}/Assembly/cross_assembly/concatenated/ITS/cross_sample_ITS.fasta"
            )

    # Register the Infernal environment during initial DAG construction
    # whenever Rfam-based postprocessing is requested.
    if any(
        output.endswith("_rfam_hits.tbl")
        for output in outputs
    ):
        outputs.append(
            f"{results_dir}/Assembly/versions/cmsearch.txt"
        )
    return outputs