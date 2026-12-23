if (
    config["RNA_classification"]["method"] == "sortmerna" and config["RNA_classification"]["refinement"] == "combined"
):
    rule extract_sortmerna_combined_ids:
        message:
            "[SortMeRNA] Extracting rRNA and SSU read IDs for {wildcards.sample}"

        conda:
            str(SHARED_ENVS_DIR / "seqkit.yaml")

        input:
            sam=rules.sortmerna_combined.output.sam

        output:
            alignment_info=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/combined/{{sample}}_alignment_info.tsv",
            rrna_ids=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/combined/{{sample}}_rRNA_ids.txt",
            ssu_ids=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/sortmerna/combined/{{sample}}_SSU_ids.txt"

        log:
            stdout=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/logs/sortmerna_combined_ids.log"

        benchmark:
            f"{RNA_INTERMEDIATE_DIR}/{{sample}}/benchmarks/sortmerna_combined_ids.tsv"

        shell:
            r"""
            set -euo pipefail

            samtools view -F 4 {input.sam:q} \
                | awk -v OFS="\t" \
                    '{{print $1, $3, $6, $12, $13, length($10)}}' \
                > {output.alignment_info:q} \
                2> {log.stdout:q}
            cut -f1 {output.alignment_info:q} \
                | sort -u \
                > {output.rrna_ids:q}
            awk '$2 ~ /^SSU_/' {output.alignment_info:q} \
                | cut -f1 \
                | sort -u \
                > {output.ssu_ids:q}
            """


    rule extract_non_rRNA_sortmerna_combined:
        message:
            "[SortMeRNA] Extracting non-rRNA reads for {wildcards.sample}"

        conda:
            str(SHARED_ENVS_DIR / "seqkit.yaml")

        input:
            cleaned_r1=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R1.cleaned.fastq.gz",
            cleaned_r2=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R2.cleaned.fastq.gz",
            read_ids=rules.extract_sortmerna_combined_ids.output.rrna_ids

        output:
            r1=f"{RNA_CLASSIFIED_DIR}/{{sample}}/non_rRNA/{{sample}}_non_rRNA_1.fastq.gz",
            r2=f"{RNA_CLASSIFIED_DIR}/{{sample}}/non_rRNA/{{sample}}_non_rRNA_2.fastq.gz"

        threads:
            config["RNA_classification"]["threads"]

        log:
            stdout=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/logs/extract_sortmerna_combined_non_rRNA.log"

        benchmark:
            f"{RNA_INTERMEDIATE_DIR}/{{sample}}/benchmarks/extract_sortmerna_combined_non_rRNA.tsv"

        shell:
            r"""
            set -euo pipefail

            seqkit grep \
                -v \
                -f {input.read_ids:q} \
                --threads {threads} \
                {input.cleaned_r1:q} \
                -o {output.r1:q} \
                2> {log.stdout:q}

            seqkit grep \
                -v \
                -f {input.read_ids:q} \
                --threads {threads} \
                {input.cleaned_r2:q} \
                -o {output.r2:q} \
                2>> {log.stdout:q}
            """


    rule extract_SSU_sortmerna_combined:
        message:
            "[SortMeRNA] Extracting competitive SSU reads for {wildcards.sample}"

        conda:
            str(SHARED_ENVS_DIR / "seqkit.yaml")

        input:
            cleaned_r1=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R1.cleaned.fastq.gz",
            cleaned_r2=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R2.cleaned.fastq.gz",
            read_ids=rules.extract_sortmerna_combined_ids.output.ssu_ids

        output:
            r1=f"{RNA_CLASSIFIED_DIR}/{{sample}}/SSU/{{sample}}_SSU_1.fastq.gz",
            r2=f"{RNA_CLASSIFIED_DIR}/{{sample}}/SSU/{{sample}}_SSU_2.fastq.gz"

        threads:
            config["RNA_classification"]["threads"]

        log:
            stdout=f"{RNA_INTERMEDIATE_DIR}/{{sample}}/logs/extract_sortmerna_combined_SSU.log"

        benchmark:
            f"{RNA_INTERMEDIATE_DIR}/{{sample}}/benchmarks/extract_sortmerna_combined_SSU.tsv"

        shell:
            r"""
            set -euo pipefail

            seqkit grep \
                -f {input.read_ids:q} \
                --threads {threads} \
                {input.cleaned_r1:q} \
                -o {output.r1:q} \
                2> {log.stdout:q}

            seqkit grep \
                -f {input.read_ids:q} \
                --threads {threads} \
                {input.cleaned_r2:q} \
                -o {output.r2:q} \
                2>> {log.stdout:q}
            """
