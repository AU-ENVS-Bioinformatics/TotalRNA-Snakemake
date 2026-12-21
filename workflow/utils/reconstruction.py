"""
Helpers for the reconstruction module.

Provides:
    - Reconstruction configuration validation.
    - Co-assembly target and method selection.
    - Sample-specific assembly and concatenation targets.
    - Input routing for sample-specific assemblies.
    - Input routing for cross-sample FASTA concatenation.

Expected completion outputs remain in targets/reconstruction.py.
Rules and checkpoint calls remain in Snakemake files.
"""

from pathlib import Path
from typing import Any, List


# --------------------------
# Supported assembly methods
# --------------------------

IMPLEMENTED_COASSEMBLY_METHODS = {
    "non_rRNA": {"rnaspades", "trinity"},
    "SSU": {"rnaspades", "metarib"},
}

COASSEMBLY_METHOD_KEYS = {
    "non_rRNA": "non_rRNA_method",
    "SSU": "rRNA_method",
}

VALID_COASSEMBLY_TARGETS = set(COASSEMBLY_METHOD_KEYS)
VALID_SAMPLE_TARGETS = {"SSU", "ITS_candidates"}


# --------------------------
# Assembly group selectors
# --------------------------

def assembly_groups(config: dict) -> dict:
    """
    Return and validate the assembly group selectors.

    If the run mapping is absent, default to the previous behavior:
    both non-rRNA and rRNA groups are enabled.
    """
    reconstruction = config["reconstruction"]
    groups = reconstruction.get(
        "run",
        {"non_rRNA": True, "rRNA": True},
    )

    if not isinstance(groups, dict):
        raise ValueError(
            "reconstruction.run must be a mapping with non_rRNA and rRNA "
            "set to true or false."
        )

    expected = {"non_rRNA", "rRNA"}
    actual = set(groups)

    if actual != expected:
        raise ValueError(
            "reconstruction.run must contain exactly the keys "
            "'non_rRNA' and 'rRNA'."
        )

    for group, enabled in groups.items():
        if not isinstance(enabled, bool):
            raise ValueError(
                f"reconstruction.run.{group} must be true or false."
            )

    if not any(groups.values()):
        raise ValueError(
            "Enable at least one assembly group in reconstruction.run."
        )

    return groups


def assembly_group_enabled(config: dict, target: str) -> bool:
    """Return whether the group containing a target is enabled."""
    groups = assembly_groups(config)

    if target == "non_rRNA":
        return groups["non_rRNA"]

    if target in {"SSU", "ITS_candidates", "ITS"}:
        return groups["rRNA"]

    raise ValueError(f"Unknown reconstruction target: {target}")


# --------------------------
# Co-assembly routing
# --------------------------

def configured_coassembly_targets(config: dict) -> List[str]:
    """Return the configured co-assembly targets before run filtering."""
    targets = config["reconstruction"].get(
        "coassembly_targets",
        ["non_rRNA"],
    )

    if (
        not isinstance(targets, list)
        or not targets
        or any(
            not isinstance(target, str)
            or target not in VALID_COASSEMBLY_TARGETS
            for target in targets
        )
    ):
        raise ValueError(
            "reconstruction.coassembly_targets must be a non-empty list "
            "containing non_rRNA and/or SSU."
        )

    if len(targets) != len(set(targets)):
        raise ValueError(
            "reconstruction.coassembly_targets contains duplicates."
        )

    return targets


def coassembly_targets(config: dict) -> List[str]:
    """Return configured co-assembly targets enabled by reconstruction.run."""
    return [
        target
        for target in configured_coassembly_targets(config)
        if assembly_group_enabled(config, target)
    ]


def coassembly_method(config: dict, target: str) -> str:
    """Return the selected assembler for a co-assembly target."""
    if target not in COASSEMBLY_METHOD_KEYS:
        raise ValueError(f"Unsupported co-assembly target: {target}")

    key = COASSEMBLY_METHOD_KEYS[target]
    method = config["reconstruction"].get(key)
    supported = IMPLEMENTED_COASSEMBLY_METHODS[target]

    if not isinstance(method, str) or method not in supported:
        raise ValueError(
            f"Unsupported reconstruction.{key}: {method!r}. "
            f"Implemented methods for {target}: "
            f"{', '.join(sorted(supported))}."
        )

    return method


def coassembly_fasta(
    *,
    results_dir: Path,
    config: dict,
    target: str,
) -> str:
    """Return the shared FASTA published by the selected co-assembler."""
    coassembly_method(config, target)

    return str(
        results_dir
        / "Assembly"
        / "coassembly"
        / target
        / f"{target}_transcripts.fasta"
    )


# --------------------------
# Sample and postprocessing targets
# --------------------------

def sample_reconstruction_targets(config: dict) -> List[str]:
    """Return enabled sample-specific assembly branches."""
    reconstruction = config["reconstruction"]

    if not assembly_groups(config)["rRNA"]:
        return []

    targets = reconstruction.get(
        "targets",
        ["SSU", "ITS_candidates"],
    )

    if (
        not isinstance(targets, list)
        or any(
            not isinstance(target, str)
            or target not in VALID_SAMPLE_TARGETS
            for target in targets
        )
    ):
        raise ValueError(
            "reconstruction.targets must be a list containing SSU "
            "and/or ITS_candidates."
        )

    if len(targets) != len(set(targets)):
        raise ValueError("reconstruction.targets contains duplicates.")

    secondary_method = config["RNA_classification"].get(
        "secondary_method",
        "none",
    )

    enabled_targets = []

    if "SSU" in targets:
        enabled_targets.append("SSU")

    if secondary_method == "ITS" and "ITS_candidates" in targets:
        enabled_targets.append("ITS_candidates")

    return enabled_targets


def concatenation_targets(config: dict) -> List[str]:
    """Return enabled cross-sample FASTA concatenation branches."""
    sample_targets = sample_reconstruction_targets(config)
    targets = []

    if "SSU" in sample_targets:
        targets.append("SSU")

    if "ITS_candidates" in sample_targets:
        targets.append("ITS")

    return targets


def assembly_postprocessing_targets(config: dict) -> List[str]:
    """Return targets needed by co-assembly or sample-specific processing."""
    reconstruction = config["reconstruction"]
    refinement = reconstruction.get("refinement", "coassembly")

    targets = []

    if refinement in {"coassembly", "both", "all"}:
        targets.extend(coassembly_targets(config))

    if (
        refinement in {"samples", "both", "all"}
        and "SSU" in sample_reconstruction_targets(config)
        and "SSU" not in targets
    ):
        targets.append("SSU")

    return targets


def assembly_postprocessing_input(
    wildcards: Any,
    *,
    results_dir: Path,
    config: dict,
) -> str:
    """Route raw co-assemblies or concatenated sample-specific SSU."""
    refinement = config["reconstruction"].get("refinement", "coassembly")

    if wildcards.assembly == "coassembly":
        if refinement not in {"coassembly", "both", "all"}:
            raise ValueError(
                "Co-assembly postprocessing was requested, but "
                "reconstruction.refinement does not enable co-assembly."
            )

        if wildcards.target not in coassembly_targets(config):
            raise ValueError(
                f"Co-assembly target is not enabled: {wildcards.target}"
            )

        return str(
            results_dir
            / "Assembly"
            / "coassembly"
            / wildcards.target
            / f"{wildcards.target}_transcripts.fasta"
        )

    if (
        wildcards.assembly == "cross_assembly"
        and wildcards.target == "SSU"
        and refinement in {"samples", "both", "all"}
        and "SSU" in sample_reconstruction_targets(config)
    ):
        return str(
            results_dir
            / "Assembly"
            / "cross_assembly"
            / "concatenated"
            / "SSU"
            / "cross_sample_SSU.fasta"
        )

    raise ValueError(
        "Unsupported postprocessing branch: "
        f"{wildcards.assembly}/{wildcards.target}"
    )


# --------------------------
# Configuration validation
# --------------------------

def validate_reconstruction_config(config: dict) -> None:
    """Validate reconstruction configuration and selected workflows."""
    reconstruction = config["reconstruction"]
    groups = assembly_groups(config)

    refinement = reconstruction.get("refinement", "coassembly")

    if refinement not in {"coassembly", "samples", "both", "all"}:
        raise ValueError(
            "reconstruction.refinement must be "
            "coassembly, samples, both, or all."
        )

    coassembly_enabled = refinement in {"coassembly", "both", "all"}
    sample_assembly_enabled = refinement in {"samples", "both", "all"}

    # The current workflow has no sample-specific non-rRNA assembly rules.
    if (
        groups["non_rRNA"]
        and not coassembly_enabled
    ):
        raise ValueError(
            "The current workflow supports non_rRNA assembly only as a "
            "co-assembly. Set reconstruction.refinement to coassembly, "
            "both, or all, or set reconstruction.run.non_rRNA to false."
        )

    if coassembly_enabled:
        selected_targets = coassembly_targets(config)

        if not selected_targets:
            raise ValueError(
                "Co-assembly is enabled by reconstruction.refinement, but "
                "no targets remain after applying reconstruction.run."
            )

        for target in selected_targets:
            coassembly_method(config, target)

    secondary_method = config["RNA_classification"].get(
        "secondary_method",
        "none",
    )

    if secondary_method not in {"none", "ITS"}:
        raise ValueError(
            "Unsupported RNA_classification.secondary_method: "
            f"{secondary_method}. Supported values: none, ITS."
        )

    if sample_assembly_enabled:
        sample_targets = sample_reconstruction_targets(config)

        if not sample_targets and not coassembly_enabled:
            raise ValueError(
                "Sample-specific assembly is enabled, but no sample "
                "assembly targets remain after applying reconstruction.run "
                "and reconstruction.targets."
            )


# --------------------------
# Sample-specific input reads
# --------------------------

def rnaspades_sample_input(
    wildcards: Any,
    read: int,
    *,
    results_dir: Path,
) -> str:
    """Return the SSU or ITS-candidate FASTQ for an assembly."""
    sample = wildcards.sample
    target = wildcards.target

    if target == "SSU":
        return str(
            results_dir
            / "RNA_Classification"
            / "classified"
            / sample
            / "SSU"
            / f"{sample}_SSU_{read}.fastq.gz"
        )

    if target == "ITS_candidates":
        return str(
            results_dir
            / "RNA_Classification"
            / "intermediate"
            / sample
            / "ITS_candidates"
            / f"{sample}_ITS_candidates_{read}.fastq.gz"
        )

    raise ValueError(
        f"Unsupported sample reconstruction target: {target}"
    )


# --------------------------
# Cross-sample FASTA inputs
# --------------------------

def prefixed_reconstructed_fastas(
    wildcards: Any,
    *,
    results_dir: Path,
    samples: List[str],
) -> List[str]:
    """Return prefixed sample FASTAs for SSU or ITS concatenation."""
    assembly_dir = results_dir / "Assembly" / "cross_assembly"

    if wildcards.target == "SSU":
        return [
            str(
                assembly_dir
                / sample
                / "SSU"
                / "rnaspades"
                / "transcripts_prefixed.fasta"
            )
            for sample in samples
        ]

    if wildcards.target == "ITS":
        return [
            str(
                assembly_dir
                / sample
                / "ITS_candidates"
                / "ITSx"
                / f"{sample}_ITSx.full_prefixed.fasta"
            )
            for sample in samples
        ]

    raise ValueError(
        f"Unsupported concatenation target: {wildcards.target}"
    )