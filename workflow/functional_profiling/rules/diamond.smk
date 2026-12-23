rule diamond_blastp:
    message:
        "[DIAMOND] Search candidate TransDecoder ORFs against UniRef90"

    conda:
        str(FUNCTIONAL_ENVS_DIR / "diamond.yaml")

    input:
        pep=f"{FUNCTION_DIR}/ORF_prediction/transdecoder/longorfs/longest_orfs.pep"

    output:
        diamond=f"{FUNCTION_DIR}/diamond/transdecoder/transdecoder.blastp.outfmt6"

    params:
        db=config["functional_profiling"]["diamond_blastp"]["database"],
        options=config["functional_profiling"]["diamond_blastp"]["options"]

    threads:
        config["functional_profiling"]["diamond_blastp"].get("threads", 14)

    log:
        stdout=f"{FUNCTION_DIR}/diamond/transdecoder/logs/diamond.log"

    benchmark:
        f"{FUNCTION_DIR}/diamond/transdecoder/benchmarks/diamond.tsv"

    shell:
        r"""
        set -euo pipefail

        diamond blastp \
            -q {input.pep:q} \
            -d {params.db:q} \
            -o {output.diamond:q} \
            --threads {threads} \
            {params.options} \
            > {log.stdout:q} 2>&1
        """