################################################################################
# IDENTIFY CANDIDATE ORFS
################################################################################

rule transdecoder_longorfs:
    message:
        "[TransDecoder.LongOrfs] Identify candidate ORFs in filtered non-rRNA transcripts"

    conda:
        str(FUNCTIONAL_ENVS_DIR / "transdecoder.yaml")

    input:
        transcripts=ASSEMBLED_NONRRNA

    output:
        pep=f"{TRANSDECODER_LONGORFS_DIR}/longest_orfs.pep",
        cds=f"{TRANSDECODER_LONGORFS_DIR}/longest_orfs.cds",
        gff=f"{TRANSDECODER_LONGORFS_DIR}/longest_orfs.gff3"

    params:
        workdir=TRANSDECODER_WORK_DIR,
        options=config["functional_profiling"]["transdecoder"].get("options", "")

    log:
        stdout=f"{TRANSDECODER_LONGORFS_DIR}/logs/longorfs.log"

    benchmark:
        f"{TRANSDECODER_LONGORFS_DIR}/benchmarks/longorfs.tsv"

    shell:
        r"""
        set -euo pipefail

        mkdir -p -- {params.workdir:q}
        
        TransDecoder.LongOrfs \
            -t {input.transcripts:q} \
            --output_dir {params.workdir:q} \
            {params.options} \
            > {log.stdout:q} 2>&1
        
        TD_DIR={params.workdir:q}/$(basename -- {input.transcripts:q}).transdecoder_dir
        
        ln -sfn "$(realpath -- "$TD_DIR/longest_orfs.pep")" {output.pep:q}
        ln -sfn "$(realpath -- "$TD_DIR/longest_orfs.cds")" {output.cds:q}
        ln -sfn "$(realpath -- "$TD_DIR/longest_orfs.gff3")" {output.gff:q}
        """

################################################################################
# SELECT ORFS USING CODING, DIAMOND AND PFAM EVIDENCE
################################################################################

rule transdecoder_predict:
    message:
        "[TransDecoder.Predict] Select ORFs using coding, DIAMOND and Pfam evidence"

    conda:
        str(FUNCTIONAL_ENVS_DIR / "transdecoder.yaml")

    input:
        transcripts=ASSEMBLED_NONRRNA,
        longorfs=f"{TRANSDECODER_LONGORFS_DIR}/longest_orfs.pep",
        diamond=f"{FUNCTION_DIR}/diamond/transdecoder/transdecoder.blastp.outfmt6",
        pfam=f"{FUNCTION_DIR}/hmmscan/merged/pfam.domtblout"

    output:
        pep=f"{TRANSDECODER_PREDICT_DIR}/transcripts.fasta.transdecoder.pep",
        cds=f"{TRANSDECODER_PREDICT_DIR}/transcripts.fasta.transdecoder.cds",
        gff=f"{TRANSDECODER_PREDICT_DIR}/transcripts.fasta.transdecoder.gff3"

    params:
        workdir=TRANSDECODER_WORK_DIR

    log:
        stdout=f"{TRANSDECODER_PREDICT_DIR}/logs/predict.log"

    benchmark:
        f"{TRANSDECODER_PREDICT_DIR}/benchmarks/predict.tsv"

    shell:
        r"""
        set -euo pipefail

        mkdir -p -- {params.workdir:q}
        
        TransDecoder.Predict \
            -t {input.transcripts:q} \
            --retain_blastp_hits {input.diamond:q} \
            --retain_pfam_hits {input.pfam:q} \
            --single_best_only \
            --output_dir {params.workdir:q} \
            > {log.stdout:q} 2>&1
        
        TD_PREFIX={params.workdir:q}/$(basename -- {input.transcripts:q}).transdecoder

        ln -sfn "$(realpath -- "$TD_PREFIX.pep")" {output.pep:q}
        ln -sfn "$(realpath -- "$TD_PREFIX.cds")" {output.cds:q}
        ln -sfn "$(realpath -- "$TD_PREFIX.gff3")" {output.gff:q}
        """