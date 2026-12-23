rule viral_checkv:
    message:
        "[CheckV] Evaluating geNomad viral candidates for completeness, contamination and host-derived sequence."

    conda:
        str(VIRAL_ENVS_DIR / "checkv.yaml")

    input:
        viral_fasta=rules.geNomad.output.viral_fasta

    output:
        quality=f"{VIRAL_ANALYSIS_DIR}/quality/checkv/quality_summary.tsv",
        completeness=f"{VIRAL_ANALYSIS_DIR}/quality/checkv/completeness.tsv",
        contamination=f"{VIRAL_ANALYSIS_DIR}/quality/checkv/contamination.tsv"

    params:
        output_dir=f"{VIRAL_ANALYSIS_DIR}/quality/checkv",
        db=config["viral_sequence_analysis"]["checkv"]["database"]

    threads:
        config["viral_sequence_analysis"]["checkv"].get("threads", 8)

    log:
        stdout=f"{VIRAL_ANALYSIS_DIR}/quality/checkv/logs/checkv.log"

    benchmark:
        f"{VIRAL_ANALYSIS_DIR}/quality/checkv/benchmarks/checkv.tsv"

    shell:
        r"""
        set -euo pipefail

        # Write the expected empty outputs when there are no FASTA headers.
        if ! grep -q '^>' {input.viral_fasta:q}; then
            printf \
                "contig_id\tcontig_length\tprovirus\tproviral_length\tgene_count\tviral_genes\thost_genes\tcheckv_quality\tmiuvig_quality\tcompleteness\tcompleteness_method\tcontamination\tkmer_freq\twarnings\n" \
                > {output.quality:q}
            : > {output.completeness:q}
            : > {output.contamination:q}
            echo "No geNomad viral candidates were available for CheckV." \
                > {log.stdout:q}
            exit 0
        fi

        checkv end_to_end \
            {input.viral_fasta:q} \
            {params.output_dir:q} \
            -d {params.db:q} \
            -t {threads} \
            > {log.stdout:q} 2>&1
        """
