from pathlib import Path

################################################################################
# HMMER SOFTWARE VERSION
################################################################################

# Record the installed HMMER version and ensure that its Conda environment
# is referenced during initial DAG construction.
#
# The hmmscan_chunk jobs are dynamically discovered following checkpoint
# evaluation. Without an initial reference to this environment, Snakemake
# was observed to incorrectly report software environment changes during
# subsequent executions of an unchanged workflow.
#
# This rule preserves checkpoint-based parallelisation and default software
# environment provenance tracking.
#
# Observed with Snakemake 9.22.0 and 9.27.2.
# Workaround validated with Snakemake 9.22.0.

rule hmmscan_version:
    message:
        "[HMMER] Record hmmscan software version"

    conda:
        str(FUNCTIONAL_ENVS_DIR / "hmmer.yaml")

    output:
        version=f"{FUNCTION_DIR}/versions/hmmscan.txt"

    log:
        stdout=f"{FUNCTION_DIR}/hmmscan/logs/hmmscan_version.log"

    benchmark:
        f"{FUNCTION_DIR}/hmmscan/benchmarks/hmmscan_version.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        hmmscan -h \
            > {output.version:q} \
            2> {log.stdout:q}
        """

################################################################################
# SPLIT TRANSDECODER CANDIDATE PROTEINS
################################################################################

checkpoint hmmscan_split:
    message:
        "[HMMscan] Split candidate proteins into chunks"

    conda:
        str(SHARED_ENVS_DIR / "seqkit.yaml")

    input:
        pep=f"{FUNCTION_DIR}/ORF_prediction/transdecoder/longorfs/longest_orfs.pep"

    output:
        chunks=directory(f"{FUNCTION_DIR}/hmmscan/chunks")

    params:
        chunk_size=config["functional_profiling"]["hmmscan"]["chunk_size"]

    log:
        stdout=f"{FUNCTION_DIR}/hmmscan/logs/split.log"

    benchmark:
        f"{FUNCTION_DIR}/hmmscan/benchmarks/split.tsv"

    shell:
        r"""
        set -euo pipefail

        seqkit split2 \
            -t protein \
            -s {params.chunk_size:q} \
            -O {output.chunks:q} \
            {input.pep:q} \
            > {log.stdout:q} 2>&1
        """

################################################################################
# MERGE HMMscan RESULTS
################################################################################

rule merge_hmmscan:
    message:
        "[HMMscan] Merge Pfam domain results"

    input:
        domtblout=lambda wc: get_hmmscan_outputs(
            checkpoints=checkpoints,
            results_dir=RESULTS_DIR,
        )

    output:
        pfam=f"{FUNCTION_DIR}/hmmscan/merged/pfam.domtblout"

    run:
        first_file = True
        with open(output.pfam, "w") as outfile:
            for infile in input.domtblout:
                with open(infile) as source:
                    for line in source:
                        if line.startswith("#"):
                            if first_file:
                                outfile.write(line)
                        else:
                            outfile.write(line)
                first_file = False
