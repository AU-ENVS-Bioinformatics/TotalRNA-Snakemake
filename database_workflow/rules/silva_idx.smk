################################################################################
# INDEPENDENT SORTMERNA INDEX FOR EACH REFERENCE
################################################################################

rule silva_sortmerna_idx:
    message:
        "[SILVA] Build SortMeRNA 5.0.0 index for {wildcards.marker}"

    conda:
        str(DATABASE_ENVS_DIR / "silva_idx.yaml")

    wildcard_constraints:
        marker="|".join(SILVA_SORTMERNA_TARGETS)

    input:
        fasta=f"{SILVA_DIR}/{{marker}}/fasta/SILVA_{SILVA_VERSION}_{{marker}}Ref_NR99_tax_silva_trunc.fasta"

    output:
        idx=directory(f"{SILVA_DIR}/{{marker}}/sortmerna/5.0.0/idx")

    params:
        max_pos=lambda wc: (
            config["silva"]["sortmerna"]["combined_max_pos"]
            if wc.marker == "SSU_LSU"
            else config["silva"]["sortmerna"]["staged_max_pos"]
        )

    log:
        stdout=f"{SILVA_DIR}/logs/{{marker}}_sortmerna_5.0.0.log"

    benchmark:
        f"{SILVA_DIR}/benchmarks/{{marker}}_sortmerna_5.0.0.benchmark.tsv"

    threads:
        config["silva"]["sortmerna"]["threads"]

    shell:
        r"""
        set -euo pipefail
        exec > {log.stdout:q} 2>&1
        work=$(mktemp -d)
        trap 'rm -rf -- "$work"' EXIT
        sortmerna --ref {input.fasta:q} \
            --workdir "$work" --idx-dir {output.idx:q} \
            --threads {threads} --max_pos {params.max_pos} --index 1
        for suffix in .stats .kmer_0.dat .pos_0.dat .bursttrie_0.dat; do
            test -n "$(find {output.idx:q} -type f -name "*$suffix" -size +0c -print -quit)" \
                || {{ echo "Missing index component $suffix"; exit 1; }}
        done
        """
