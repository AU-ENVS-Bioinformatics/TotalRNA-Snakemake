rule hmmscan_chunk:
    message:
        "[HMMscan] Search peptide chunk {wildcards.chunk} against Pfam"

    conda:
        str(FUNCTIONAL_ENVS_DIR / "hmmer.yaml")

    input:
        pep=f"{FUNCTION_DIR}/hmmscan/chunks/{{chunk}}.pep"

    output:
        domtblout=f"{FUNCTION_DIR}/hmmscan/results/{{chunk}}.pfam.domtblout",
        report=f"{FUNCTION_DIR}/hmmscan/results/{{chunk}}.hmmscan.out"

    params:
        database=config["functional_profiling"]["hmmscan"]["database"],
        options=config["functional_profiling"]["hmmscan"]["options"]

    threads:
        config["functional_profiling"]["hmmscan"].get("threads", 2)

    log:
        stdout=f"{FUNCTION_DIR}/hmmscan/logs/{{chunk}}.hmmscan.log",
        time=f"{FUNCTION_DIR}/hmmscan/benchmarks/{{chunk}}.hmmscan_time.txt"

    benchmark:
        f"{FUNCTION_DIR}/hmmscan/benchmarks/{{chunk}}.hmmscan.tsv"

    shell:
        r"""
        set -euo pipefail

        /usr/bin/time -v -o {log.time:q} \
            hmmscan \
                --cpu {threads} \
                --domtblout {output.domtblout:q} \
                {params.options} \
                -o {output.report:q} \
                {params.database:q} \
                {input.pep:q} \
                > {log.stdout:q} 2>&1
        """
