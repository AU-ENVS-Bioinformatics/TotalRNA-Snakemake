rule bwa_contaminants:
    message:
        "[BWA] decontaminate {wildcards.sample}"

    conda:
        str(QC_ENVS_DIR / "bwa.yaml")

    input:
        trim_r1=f"{QC_DIR}/{{sample}}/trimmed/{{sample}}_R1.fastq.gz",
        trim_r2=f"{QC_DIR}/{{sample}}/trimmed/{{sample}}_R2.fastq.gz"

    output:
        aligned=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_aligned_contaminants.sam",

    params:
        genome=config["qc"]["bwa_contaminants"]["database"],

    threads:
        config["qc"]["bwa_contaminants"]["threads"]

    log:
        stdout=f"{QC_DIR}/{{sample}}/logs/aligned_contaminants.log"

    benchmark:
        f"{QC_DIR}/{{sample}}/benchmarks/{{sample}}_bwa_aligned_contaminants.tsv"

    shell:
        r"""
        set -euo pipefail

        bwa-mem2 mem \
            -t {threads} \
            {params.genome:q} \
            {input.trim_r1:q} \
            {input.trim_r2:q} \
            -o {output.aligned:q} \
            > {log.stdout:q} 2>&1
        """

rule contamination_source_ids:
    message:
        "[BWA] identify contaminant reads for {wildcards.sample}"

    conda:
        str(QC_ENVS_DIR / "bwa.yaml")

    input:
        aligned=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_aligned_contaminants.sam",

    output:
        contaminants_id=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_contaminants_id.txt",

    params:
        filters=config["qc"]["contamination_source_ids"]["options"],
        script=f"{workflow.basedir}/qc/scripts/dehosting.sh",

    log:
        stdout=f"{QC_DIR}/{{sample}}/logs/contamination_source_ids.log"

    benchmark:
        f"{QC_DIR}/{{sample}}/benchmarks/contamination_source_ids.tsv"

    shell:
        r"""
        set -euo pipefail

        {params.script:q} \
            -i {input.aligned:q} \
            -o {output.contaminants_id:q} \
            {params.filters} \
            > {log.stdout:q} 2>&1
        """

#Consider that the decontamination is currently limitied to paired-end reads, as the contaminant read ids are extracted from the aligned paired-end reads, and then used to filter both R1 and R2. 
#If we want to decontaminate single-end reads, we would need to modify the workflow to handle single-end data separately, and ensure that the read ids are correctly extracted and used for filtering.

rule decontamination:
    message:
        "[Seqkit] decontaminate {wildcards.sample}"

    conda:
        str(SHARED_ENVS_DIR / "seqkit.yaml")

    input:
        trim_r1=f"{QC_DIR}/{{sample}}/trimmed/{{sample}}_R1.fastq.gz",
        trim_r2=f"{QC_DIR}/{{sample}}/trimmed/{{sample}}_R2.fastq.gz",
        read_ids=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_contaminants_id.txt"

    output:
        cleaned_r1=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R1.cleaned.fastq.gz",
        cleaned_r2=f"{QC_DIR}/{{sample}}/decontamination/{{sample}}_R2.cleaned.fastq.gz",

    threads:
        config["qc"]["decontamination"]["threads"]

    log:
        stdout=f"{QC_DIR}/{{sample}}/logs/decontamination.log"

    benchmark:
        f"{QC_DIR}/{{sample}}/benchmarks/{{sample}}_decontamination.tsv"

    shell:
        r"""
        set -euo pipefail

        seqkit grep \
            -f {input.read_ids:q} \
            -v \
            --threads {threads} \
            {input.trim_r1:q} \
            -o {output.cleaned_r1:q} \
            2> {log.stdout:q}

        seqkit grep \
            -f {input.read_ids:q} \
            -v \
            --threads {threads} \
            {input.trim_r2:q} \
            -o {output.cleaned_r2:q} \
            2>> {log.stdout:q}
        """
