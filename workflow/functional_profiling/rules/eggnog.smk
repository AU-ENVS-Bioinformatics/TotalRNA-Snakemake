rule eggnog_annotation:
    message:
        "[eggNOG-mapper] Annotate predicted proteins with orthology and functional terms (GO, KEGG, COG)"

    conda:
        str(FUNCTIONAL_ENVS_DIR / "eggnog.yaml")

    input:
        proteins=f"{FUNCTION_DIR}/ORF_prediction/final_orf/ORF_proteins.faa"

    output:
        annotations=f"{FUNCTION_DIR}/eggnog/eggnog.emapper.annotations",
        hits=f"{FUNCTION_DIR}/eggnog/eggnog.emapper.hits",
        seed_orthologs=f"{FUNCTION_DIR}/eggnog/eggnog.emapper.seed_orthologs"

    params:
        data_dir=config["functional_profiling"]["eggnog"]["database"],
        outdir=f"{FUNCTION_DIR}/eggnog",
        prefix="eggnog",
        options=config["functional_profiling"]["eggnog"].get("options", "")

    threads:
        config["functional_profiling"]["eggnog"].get("threads", 16)

    log:
        stdout=f"{FUNCTION_DIR}/eggnog/logs/eggnog.log"

    benchmark:
        f"{FUNCTION_DIR}/eggnog/benchmarks/eggnog.tsv"

    shell:
        r"""
        set -euo pipefail

        emapper.py \
            -i {input.proteins:q} \
            --cpu {threads} \
            --data_dir {params.data_dir:q} \
            --output_dir {params.outdir:q} \
            --output {params.prefix:q} \
            {params.options} \
            > {log.stdout:q} 2>&1
        """
