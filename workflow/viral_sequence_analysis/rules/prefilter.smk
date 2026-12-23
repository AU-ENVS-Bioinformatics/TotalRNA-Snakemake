############################################
# FILTER CONTIGS FOR VIRAL ANALYSIS
############################################
rule viral_filter_contigs:
    message:
        "[SeqKit seq] Filter reconstructed non-rRNA contigs by length."

    conda:
        str(SHARED_ENVS_DIR / "seqkit.yaml")

    input:
        nonrRNA_transcripts=ASSEMBLED_NONRRNA

    output:
        viral_filter_contigs=f"{VIRAL_ANALYSIS_DIR}/transcript/transcripts.filtered.fasta",

    params:
        options=config["viral_sequence_analysis"]["seqkit"].get("options",""),

    log:
        stdout=f"{VIRAL_ANALYSIS_DIR}/transcript/logs/filter_contigs.log"

    shell:
        r"""
        set -euo pipefail

        seqkit seq \
            {params.options} \
            {input.nonrRNA_transcripts:q} \
            > {output.viral_filter_contigs:q} \
            2> {log.stdout:q}
        """


rule viral_contigs_stats:
    message:
        "[SeqKit stats] Summarize filtered transcript lengths and counts."

    conda:
        str(SHARED_ENVS_DIR / "seqkit.yaml")

    input:
        viral_filter_contigs=rules.viral_filter_contigs.output.viral_filter_contigs

    output:
        stats=f"{VIRAL_ANALYSIS_DIR}/transcript/transcripts.filtered.stats.tsv"

    log:
        stdout=f"{VIRAL_ANALYSIS_DIR}/transcript/logs/stats_contigs.log"

    shell:
        r"""
        set -euo pipefail

        seqkit stats \
            --tabular \
            {input.viral_filter_contigs:q} \
            > {output.stats:q} \
            2> {log.stdout:q}
        """
