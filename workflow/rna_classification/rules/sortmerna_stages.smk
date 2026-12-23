rule sortmerna_staged:
    message:
        "[SortMeRNA] Separating {wildcards.stage} reads for {wildcards.sample}"

    conda:
        str(RNA_ENVS_DIR / "sortmerna.yaml")

    wildcard_constraints:
        stage="|".join(
            re.escape(stage)
            for stage in SORTMERNA_STAGES
        )

    input:
        r1=lambda wc: sortmerna_r1(
            wc,
            results_dir=RESULTS_DIR,
            previous_stage=PREVIOUS_STAGE,
        ),
        r2=lambda wc: sortmerna_r2(
            wc,
            results_dir=RESULTS_DIR,
            previous_stage=PREVIOUS_STAGE,
        ),
        db=lambda wc: sortmerna_db(
            wc,
            config=config,
        ),
        db_idx=lambda wc: sortmerna_db_idx(
            wc,
            config=config,
        ),

    output:
        aligned_fwd=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/{{stage}}/{{sample}}_{{stage}}.aligned_fwd.fq.gz",
        aligned_rev=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/{{stage}}/{{sample}}_{{stage}}.aligned_rev.fq.gz",
        nonaligned_fwd=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/{{stage}}/{{sample}}_{{stage}}.nonaligned_fwd.fq.gz",
        nonaligned_rev=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/{{stage}}/{{sample}}_{{stage}}.nonaligned_rev.fq.gz",

    params:
        workdir=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/{{stage}}",
        aligned_prefix=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/{{stage}}/{{sample}}_{{stage}}.aligned",
        nonaligned_prefix=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/{{stage}}/{{sample}}_{{stage}}.nonaligned",
        options=config["RNA_classification"]["sortmerna_staged"]["options"]

    threads:
        config["RNA_classification"]["sortmerna_staged"]["threads"]

    log:
        stdout=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/logs/sortmerna_{{stage}}.log"

    benchmark:
        f"{RNA_INTERMEDIATE_DIR}/{{sample}}/benchmarks/sortmerna_{{stage}}.tsv"

    shell:
        r"""
        set -euo pipefail

        sortmerna \
            --ref {input.db:q} \
            --idx-dir {input.db_idx:q} \
            --workdir {params.workdir:q} \
            --threads {threads} \
            --reads {input.r1:q} \
            --reads {input.r2:q} \
            --aligned {params.aligned_prefix:q} \
            --other {params.nonaligned_prefix:q} \
            {params.options} \
            > {log.stdout:q} 2>&1
        
        rm -rf -- \
            {params.workdir:q}/kvdb \
            {params.workdir:q}/readb
        """
