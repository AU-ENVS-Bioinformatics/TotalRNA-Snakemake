if config["RNA_classification"]["method"] == "sortmerna" and config["RNA_classification"]["refinement"] == "staged":
    rule link_SSU_sortmerna:
        message:
            "[SortMeRNA] Publishing SSU reads for {wildcards.sample}"

        input:
            r1=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/{FIRST_STAGE_NAME}/{{sample}}_{FIRST_STAGE_NAME}.aligned_fwd.fq.gz",
            r2=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/{FIRST_STAGE_NAME}/{{sample}}_{FIRST_STAGE_NAME}.aligned_rev.fq.gz",

        output:
            r1=f"{RNA_CLASSIFIED_DIR}/{{sample}}/SSU/{{sample}}_SSU_1.fastq.gz",
            r2=f"{RNA_CLASSIFIED_DIR}/{{sample}}/SSU/{{sample}}_SSU_2.fastq.gz",

        shell:
            r"""
            set -euo pipefail

            ln -sfn {input.r1:q} {output.r1:q}
            ln -sfn {input.r2:q} {output.r2:q}
            """


    rule link_non_rRNA_sortmerna:
        message:
            "[SortMeRNA] Publishing final non-rRNA reads for {wildcards.sample}"

        input:
            r1=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/{FINAL_STAGE_NAME}/{{sample}}_{FINAL_STAGE_NAME}.nonaligned_fwd.fq.gz",
            r2=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/{FINAL_STAGE_NAME}/{{sample}}_{FINAL_STAGE_NAME}.nonaligned_rev.fq.gz",

        output:
            r1=f"{RNA_CLASSIFIED_DIR}/{{sample}}/non_rRNA/{{sample}}_non_rRNA_1.fastq.gz",
            r2=f"{RNA_CLASSIFIED_DIR}/{{sample}}/non_rRNA/{{sample}}_non_rRNA_2.fastq.gz",

        shell:
            r"""
            set -euo pipefail

            ln -sfn {input.r1:q} {output.r1:q}
            ln -sfn {input.r2:q} {output.r2:q}
            """