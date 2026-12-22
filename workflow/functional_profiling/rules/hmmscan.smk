rule hmmscan_chunk:
    conda:
        str(FUNCTIONAL_ENVS_DIR / "hmmer.yaml")
    message:
        "[HMMscan] Search peptide chunk {wildcards.chunk} against Pfam"
    input:
        pep=f"{FUNCTION_DIR}/hmmscan/chunks/{{chunk}}.pep"
    output:
        domtblout=f"{FUNCTION_DIR}/hmmscan/results/{{chunk}}.pfam.domtblout",
        report=f"{FUNCTION_DIR}/hmmscan/results/{{chunk}}.hmmscan.out"
    log:
        stdout=f"{FUNCTION_DIR}/hmmscan/logs/{{chunk}}.hmmscan.log",
        time=f"{FUNCTION_DIR}/hmmscan/benchmarks/{{chunk}}.hmmscan_time.txt"
    benchmark:
        f"{FUNCTION_DIR}/hmmscan/benchmarks/{{chunk}}.hmmscan.txt"
    params:
        database=config["functional_profiling"]["hmmscan"]["database"],
        options=config["functional_profiling"]["hmmscan"]["options"]
    threads:
        config["functional_profiling"]["hmmscan"].get("threads", 2)
    shell:
        r"""
        set -euo pipefail

        mkdir -p $(dirname {output.domtblout})
        
        /usr/bin/time -v -o {log.time} \
            hmmscan \
                --cpu {threads} \
                --domtblout {output.domtblout} \
                {params.options} \
                -o {output.report} \
                {params.database} \
                {input.pep} \
                > {log.stdout} 2>&1
        """