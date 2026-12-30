################################################################################
# DECOMPRESS EACH ENABLED SILVA FASTA
################################################################################

rule silva_decompress:
    message:
        "[SILVA] Decompress {wildcards.marker} reference FASTA"

    conda:
        str(DATABASE_ENVS_DIR / "silva_postprocess.yaml")

    wildcard_constraints:
        marker="SSU|LSU"

    input:
        archive=f"{SILVA_DIR}/{{marker}}/fasta/SILVA_{SILVA_VERSION}_{{marker}}Ref_NR99_tax_silva_trunc.fasta.gz"

    output:
        fasta=ensure(
            f"{SILVA_DIR}/{{marker}}/fasta/SILVA_{SILVA_VERSION}_{{marker}}Ref_NR99_tax_silva_trunc.fasta",
            non_empty=True,
        )

    log:
        stdout=f"{SILVA_DIR}/logs/{{marker}}_decompress.log"

    benchmark:
        f"{SILVA_DIR}/benchmarks/{{marker}}_decompress.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        gzip -dc -- {input.archive:q} \
            > {output.fasta:q} \
            2> {log.stdout:q}
        """


################################################################################
# EXTRACT SILVA SSU DOMAIN AND CONVERT RNA TO DNA
################################################################################

rule silva_domain:
    message:
        "[SILVA] Extract {wildcards.domain} SSU sequences and convert to DNA"

    conda:
        str(DATABASE_ENVS_DIR / "silva_postprocess.yaml")

    wildcard_constraints:
        domain="bacteria|archaea"

    input:
        fasta=f"{SILVA_DIR}/SSU/fasta/SILVA_{SILVA_VERSION}_SSURef_NR99_tax_silva_trunc.fasta"

    output:
        fasta=ensure(
            f"{SILVA_DIR}/SSU/SILVA_{SILVA_VERSION}_SSU_{{domain}}/"
            f"SILVA_{SILVA_VERSION}_{{domain}}_SSU.dna.fasta",
            non_empty=True,
        )

    params:
        domain=lambda wc: wc.domain.capitalize()

    log:
        stdout=f"{SILVA_DIR}/logs/SSU_{{domain}}_domain.log"

    benchmark:
        f"{SILVA_DIR}/benchmarks/SSU_{{domain}}_domain.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        LC_ALL=C awk -v domain={params.domain:q} '
            /^>/ {{
                keep = ($0 ~ ("^>[^[:space:]]+[[:space:]]+" domain ";"))
                if (keep) print
                next
            }}
            keep {{
                gsub(/U/, "T")
                gsub(/u/, "t")
                print
            }}
        ' {input.fasta:q} > {output.fasta:q} 2> {log.stdout:q}
        """

################################################################################
# EXTRACT SILVA KRAKEN2 AND BRACKEN DATABASE
################################################################################

rule silva_kraken_extract:
    message:
        "[SILVA] Extract prebuilt Kraken2 and Bracken database"

    conda:
        str(DATABASE_ENVS_DIR / "download.yaml")

    input:
        archive=f"{SILVA_DIR}/SSU/kraken/{SILVA_KRAKEN_VERSION}/SILVA_{SILVA_VERSION.replace('.', '_')}_k2db.tgz"

    output:
        hash=f"{SILVA_DIR}/SSU/kraken/{SILVA_KRAKEN_VERSION}/hash.k2d",
        opts=f"{SILVA_DIR}/SSU/kraken/{SILVA_KRAKEN_VERSION}/opts.k2d",
        taxo=f"{SILVA_DIR}/SSU/kraken/{SILVA_KRAKEN_VERSION}/taxo.k2d",
        inspect=f"{SILVA_DIR}/SSU/kraken/{SILVA_KRAKEN_VERSION}/kraken2_inspect.txt",
        seqid=f"{SILVA_DIR}/SSU/kraken/{SILVA_KRAKEN_VERSION}/seqid2taxid.map",
        readme=f"{SILVA_DIR}/SSU/kraken/{SILVA_KRAKEN_VERSION}/README",
        bracken=expand(
            f"{SILVA_DIR}/SSU/kraken/{SILVA_KRAKEN_VERSION}/database{{length}}mers.kmer_distrib",
            length=[50, 75, 100, 150, 200, 250],
        )

    params:
        outdir=f"{SILVA_DIR}/SSU/kraken/{SILVA_KRAKEN_VERSION}"

    log:
        stdout=f"{SILVA_DIR}/logs/SSU_kraken_{SILVA_KRAKEN_VERSION}_extract.log"

    benchmark:
        f"{SILVA_DIR}/benchmarks/SSU_kraken_{SILVA_KRAKEN_VERSION}_extract.benchmark.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail

        tar -xzf {input.archive:q} \
            --strip-components=1 \
            --touch \
            -C {params.outdir:q} \
            > {log.stdout:q} 2>&1
        """