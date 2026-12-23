################################################################################
# SAMPLE-SPECIFIC ASSEMBLY
################################################################################

rule rnaspades_sample_specific:
    message:
        "[rnaSPAdes] Reconstructing {wildcards.target} for sample {wildcards.sample}"

    conda:
        str(SHARED_ENVS_DIR / "spades.yaml")

    wildcard_constraints:
        target=SAMPLE_TARGET_PATTERN

    input:
        r1=lambda wc: rnaspades_sample_input(wc, read=1, results_dir=RESULTS_DIR),
        r2=lambda wc: rnaspades_sample_input(wc, read=2, results_dir=RESULTS_DIR)

    output:
        transcripts=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/{{target}}/rnaspades/transcripts.fasta"

    params:
        outdir=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/{{target}}/rnaspades",
        memory=config["reconstruction"]["rnaspades_sample"]["memory"]

    threads:
        config["reconstruction"]["rnaspades_sample"].get("threads", 10)

    log:
        stdout=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/{{target}}/logs/{{sample}}_{{target}}_rnaspades.log",
        time=f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/{{target}}/benchmarks/{{sample}}_{{target}}_rnaspades_time.txt"

    benchmark:
        f"{ASSEMBLY_DIR}/cross_assembly/{{sample}}/{{target}}/benchmarks/{{sample}}_{{target}}_rnaspades_benchmark.tsv"

    shell:
        r"""
        set -euo pipefail

        /usr/bin/time \
            -v \
            -o {log.time:q} \
            rnaspades.py \
                -1 {input.r1:q} \
                -2 {input.r2:q} \
                -t {threads} \
                -o {params.outdir:q} \
                --memory {params.memory} \
                > {log.stdout:q} 2>&1
        if [ ! -s {output.transcripts:q} ]; then
            fallback=""
            while IFS= read -r candidate; do
                if [ -s "$candidate" ]; then
                    fallback="$candidate"
                    break
                fi
            done < <(printf '%s\n' {params.outdir:q}/K[0-9]*/final_contigs.fasta | sort -Vr)
            if [ -z "$fallback" ]; then
                echo "[ERROR] No nonempty transcripts or fallback contigs found." >> {log.stdout:q}
                exit 1
            fi
            echo "[WARNING] No transcripts produced; linking unresolved contigs from $fallback." >> {log.stdout:q}
            ln -sf "$(realpath "$fallback")" {output.transcripts:q}
        fi
        """
