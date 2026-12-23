"""Directory definitions for TotalRNA. No filesystem operations at import time."""
from pathlib import Path
from typing import Dict


def build_paths(results_dir, workflow_dir) -> Dict[str, Path]:
    """Build the directory names used by the Snakefile and included rules."""
    base = Path(workflow_dir)

    # Conda environment files, relative to workflow/Snakefile
    SHARED_ENVS_DIR = base / "shared" / "envs"
    QC_ENVS_DIR = base / "qc" / "envs"
    RNA_ENVS_DIR = base / "rna_classification" / "envs"
    ASSEMBLY_ENVS_DIR = base / "reconstruction" / "envs"
    TAXONOMY_ENVS_DIR = base / "taxonomy" / "envs"
    PHYLOGENY_ENVS_DIR = base / "phylogeny" / "envs"
    HABITAT_REFINEMENT_ENVS_DIR = base / "habitat_refinement" / "envs"
    FUNCTIONAL_ENVS_DIR = base / "functional_profiling" / "envs"
    VIRAL_ENVS_DIR = base / "viral_sequence_analysis" / "envs"

    # Existing habitat rules use taxonomy environments.
    HABITAT_ENVS_DIR = TAXONOMY_ENVS_DIR

    # Results
    RESULTS_DIR: Path = Path(results_dir)

    # Quality control
    QC_DIR: Path = RESULTS_DIR / "Quality_Control"

    # RNA classification
    RNA_DIR: Path = RESULTS_DIR / "RNA_Classification"
    RNA_CLASSIFIED_DIR: Path = RNA_DIR / "classified"
    RNA_INTERMEDIATE_DIR: Path = RNA_DIR / "intermediate"

    # Reconstruction
    ASSEMBLY_DIR: Path = RESULTS_DIR / "Assembly"

    # Taxonomy
    TAXONOMY_DIR: Path = RESULTS_DIR / "Taxonomy_Profiling"
    TAXONOMY_READ_DIR: Path = TAXONOMY_DIR / "read_based"
    TAXONOMY_ASSEMBLY_DIR: Path = TAXONOMY_DIR / "assembly_based"
    TAXONOMY_SCRIPTS_DIR = base / "taxonomy" / "scripts"

    # Phylogeny
    PHYLOGENY_DIR: Path = RESULTS_DIR / "Phylogeny"
    PHYLOGENY_SCRIPTS_DIR = base / "phylogeny" / "scripts"

    # Habitat refinement
    HABITAT_ANALYSIS_DIR: Path = RESULTS_DIR / "Habitat_refinement"

    # Functional profiling
    FUNCTION_DIR: Path = RESULTS_DIR / "Functional_Profiling"
    FUNCTION_DIR_ASM: Path = FUNCTION_DIR / "assembly_based"
    FUNCTION_DIR_READS: Path = FUNCTION_DIR / "read_based"

    FUNCTIONAL_SCRIPTS_DIR: Path = base / "functional_profiling" / "scripts"

    ORF_DIR: Path = FUNCTION_DIR / "ORF_prediction"

    TRANSDECODER_WORK_DIR: Path = ORF_DIR / "transdecoder/work"
    TRANSDECODER_LONGORFS_DIR: Path = ORF_DIR / "transdecoder/longorfs"
    TRANSDECODER_PREDICT_DIR: Path = ORF_DIR / "transdecoder/predict"

    HUMANN_MERGED_DIR: Path = FUNCTION_DIR_READS / "humann_merged"
    HUMANN_JOIN_DIR: Path = HUMANN_MERGED_DIR / "humann_link_input"

    # Viral sequence analysis
    VIRAL_ANALYSIS_DIR: Path = RESULTS_DIR / "Viral_Sequence_Analysis"

    VIRAL_SCRIPT_DIR: Path = base / "viral_sequence_analysis" / "scripts"

    return {
        "SHARED_ENVS_DIR": SHARED_ENVS_DIR,
        "QC_ENVS_DIR": QC_ENVS_DIR,
        "RNA_ENVS_DIR": RNA_ENVS_DIR,
        "ASSEMBLY_ENVS_DIR": ASSEMBLY_ENVS_DIR,
        "TAXONOMY_ENVS_DIR": TAXONOMY_ENVS_DIR,
        "PHYLOGENY_ENVS_DIR": PHYLOGENY_ENVS_DIR,
        "HABITAT_REFINEMENT_ENVS_DIR": HABITAT_REFINEMENT_ENVS_DIR,
        "FUNCTIONAL_ENVS_DIR": FUNCTIONAL_ENVS_DIR,
        "VIRAL_ENVS_DIR": VIRAL_ENVS_DIR,
        "HABITAT_ENVS_DIR": HABITAT_ENVS_DIR,
        "RESULTS_DIR": RESULTS_DIR,
        "QC_DIR": QC_DIR,
        "RNA_DIR": RNA_DIR,
        "RNA_CLASSIFIED_DIR": RNA_CLASSIFIED_DIR,
        "RNA_INTERMEDIATE_DIR": RNA_INTERMEDIATE_DIR,
        "ASSEMBLY_DIR": ASSEMBLY_DIR,
        "TAXONOMY_DIR": TAXONOMY_DIR,
        "TAXONOMY_READ_DIR": TAXONOMY_READ_DIR,
        "TAXONOMY_ASSEMBLY_DIR": TAXONOMY_ASSEMBLY_DIR,
        "TAXONOMY_SCRIPTS_DIR": TAXONOMY_SCRIPTS_DIR,
        "PHYLOGENY_DIR": PHYLOGENY_DIR,
        "PHYLOGENY_SCRIPTS_DIR": PHYLOGENY_SCRIPTS_DIR,
        "HABITAT_ANALYSIS_DIR": HABITAT_ANALYSIS_DIR,
        "FUNCTION_DIR": FUNCTION_DIR,
        "FUNCTION_DIR_ASM": FUNCTION_DIR_ASM,
        "FUNCTION_DIR_READS": FUNCTION_DIR_READS,
        "FUNCTIONAL_SCRIPTS_DIR": FUNCTIONAL_SCRIPTS_DIR,
        "ORF_DIR": ORF_DIR,
        "TRANSDECODER_WORK_DIR": TRANSDECODER_WORK_DIR,
        "TRANSDECODER_LONGORFS_DIR": TRANSDECODER_LONGORFS_DIR,
        "TRANSDECODER_PREDICT_DIR": TRANSDECODER_PREDICT_DIR,
        "HUMANN_MERGED_DIR": HUMANN_MERGED_DIR,
        "HUMANN_JOIN_DIR": HUMANN_JOIN_DIR,
        "VIRAL_ANALYSIS_DIR": VIRAL_ANALYSIS_DIR,
        "VIRAL_SCRIPT_DIR": VIRAL_SCRIPT_DIR,
    }
