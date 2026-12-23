rule trinity_coassembly:
    message:
        "[Trinity] Co-assembling {wildcards.target} reads across all samples"

    conda:
        str(ASSEMBLY_ENVS_DIR / "trinity.yaml")

    wildcard_constraints:
        target=COASSEMBLY_TARGET_PATTERNS["trinity"]

    input:
        r1=f"{ASSEMBLY_DIR}/coassembly/{{target}}/concatenated/{{target}}_1.fastq.gz",
        r2=f"{ASSEMBLY_DIR}/coassembly/{{target}}/concatenated/{{target}}_2.fastq.gz"

    output:
        transcripts=f"{ASSEMBLY_DIR}/coassembly/{{target}}/trinity/Trinity.fasta",
        link_transcript=f"{ASSEMBLY_DIR}/coassembly/{{target}}/{{target}}_transcripts.fasta"

    params:
        outdir=f"{ASSEMBLY_DIR}/coassembly/{{target}}/trinity",
        benchmarkdir=f"{ASSEMBLY_DIR}/coassembly/{{target}}/benchmarks",
        max_memory_gb=config["reconstruction"]["trinity"]["max_memory_gb"]

    threads:
        config["reconstruction"]["trinity"].get("threads", 12)

    log:
        stdout=f"{ASSEMBLY_DIR}/coassembly/{{target}}/logs/{{target}}_trinity.log"

    benchmark:
        f"{ASSEMBLY_DIR}/coassembly/{{target}}/benchmarks/{{target}}_trinity_benchmark.tsv"

    shell:
        r"""
        set -euo pipefail

        rm -rf -- {params.outdir:q}

        Trinity \
            --seqType fq \
            --left {input.r1:q} \
            --right {input.r2:q} \
            --CPU {threads} \
            --max_memory {params.max_memory_gb}G \
            --output {params.outdir:q} \
            > {log.stdout:q} 2>&1
        
        if [[ ! -s {output.transcripts:q} ]]; then
            echo "ERROR: Trinity.fasta is missing or empty." >> {log.stdout:q}
            exit 1
        fi
        
        ln -sfn "$(realpath {output.transcripts:q})" {output.link_transcript:q}
        """
