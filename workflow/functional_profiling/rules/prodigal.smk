rule prodigal_orf_prediction:
    message:
        "[Prodigal] Predict bacterial and archaeal ORFs from the non-rRNA coassembly"

    conda:
        str(FUNCTIONAL_ENVS_DIR / "prodigal.yaml")

    input:
        transcripts=ASSEMBLED_NONRRNA

    output:
        proteins=f"{ORF_DIR}/prodigal/ORF_proteins.faa",
        genes=f"{ORF_DIR}/prodigal/ORF_genes.fasta",
        gff=f"{ORF_DIR}/prodigal/ORF_genes.gff3",
        scores=f"{ORF_DIR}/prodigal/ORF_genes_scores.sco"

    params:
        options=config["functional_profiling"]["prodigal"].get("options", "")

    log:
        stdout=f"{ORF_DIR}/prodigal/logs/prodigal.log"

    benchmark:
        f"{ORF_DIR}/prodigal/benchmarks/prodigal.tsv"

    shell:
        r"""
        set -euo pipefail

        prodigal \
            -i {input.transcripts:q} \
            -a {output.proteins:q} \
            -d {output.genes:q} \
            -o {output.gff:q} \
            -s {output.scores:q} \
            {params.options} \
            > {log.stdout:q} 2>&1
        """
