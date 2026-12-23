################################################################################
# FILTER BLAST RESULTS AND RETAIN TOP REFERENCES PER QUERY
################################################################################

rule filter_blast_ssu:
    message:
        "[BLASTN] Selecting reference candidates for {wildcards.domain}"

    conda:
        str(SHARED_ENVS_DIR / "blastn.yaml")

    wildcard_constraints:
        domain=PHYLOGENY_DOMAIN_PATTERN

    input:
        blastn_tsv=f"{PHYLOGENY_DIR}/{{domain}}/blastn/SSU_blastn_{{domain}}.tsv"

    output:
        blast_top=f"{PHYLOGENY_DIR}/{{domain}}/blastn_postprocessing/SSU_blastn_{{domain}}_reference_candidates.tsv"

    params:
        top_n_hits=lambda wc: config["phylogeny"]["blastn_postprocessing"][wc.domain]["top_n_hits"],
        nt_identity=lambda wc: config["phylogeny"]["blastn_postprocessing"][wc.domain]["nt_identity"],
        query_coverage=lambda wc: config["phylogeny"]["blastn_postprocessing"][wc.domain]["query_coverage"]

    shell:
        r"""
        set -euo pipefail

        {{
            printf 'qseqid\tsseqid\tpident\tlength\tqlen\tslen\tqcovs\tevalue\tbitscore\n'
            awk '$3 >= {params.nt_identity} && $7 >= {params.query_coverage}' {input.blastn_tsv:q} \
                | LC_ALL=C sort -k1,1 -k9,9nr -k2,2 \
                | awk 'count[$1]++ < {params.top_n_hits}'
        }} > {output.blast_top:q}
        """


################################################################################
# CHECK WHETHER FILTERED BLAST RESULTS CONTAIN HITS
################################################################################

checkpoint check_blast_top_ssu:
    wildcard_constraints:
        domain=PHYLOGENY_DOMAIN_PATTERN

    input:
        blast_top=f"{PHYLOGENY_DIR}/{{domain}}/blastn_postprocessing/SSU_blastn_{{domain}}_reference_candidates.tsv"

    output:
        status=f"{PHYLOGENY_DIR}/{{domain}}/blastn_postprocessing/SSU_blastn_{{domain}}_status.txt"

    run:
        with open(input.blast_top) as handle:
            next(handle, None)
            has_hits = any(line.strip() for line in handle)
        Path(output.status).write_text(
            "present\n" if has_hits else "empty\n",
            encoding="utf-8",
        )

################################################################################
# EXTRACT UNIQUE REFERENCE IDS
################################################################################

rule extract_reference_accessions:
    message:
        "[References] Extracting reference IDs for {wildcards.domain}"

    conda:
        str(SHARED_ENVS_DIR / "blastn.yaml")

    wildcard_constraints:
        domain=PHYLOGENY_DOMAIN_PATTERN

    input:
        blast_top=f"{PHYLOGENY_DIR}/{{domain}}/blastn_postprocessing/SSU_blastn_{{domain}}_reference_candidates.tsv"

    output:
        ids=f"{PHYLOGENY_DIR}/{{domain}}/references/samples_SSU_{{domain}}_accessions.txt"

    shell:
        r"""
        set -euo pipefail

        awk -F '\t' 'NR > 1 {{print $2}}' {input.blast_top:q} \
            | LC_ALL=C sort -u \
            > {output.ids:q}
        """

################################################################################
# RETRIEVE REFERENCE SEQUENCES
################################################################################

rule extract_reference_sequences:
    message:
        "[References] Retrieving SSU references for {wildcards.domain}"

    conda:
        str(SHARED_ENVS_DIR / "blastn.yaml")

    wildcard_constraints:
        domain=PHYLOGENY_DOMAIN_PATTERN

    input:
        ids=f"{PHYLOGENY_DIR}/{{domain}}/references/samples_SSU_{{domain}}_accessions.txt"

    output:
        fasta=f"{PHYLOGENY_DIR}/{{domain}}/references/samples_SSU_{{domain}}_references.fasta"

    params:
        db=lambda wc: config["phylogeny"]["blastn"]["databases"][wc.domain]

    log:
        stdout=f"{PHYLOGENY_DIR}/{{domain}}/references/logs/blastdbcmd.log"

    benchmark:
        f"{PHYLOGENY_DIR}/{{domain}}/references/benchmarks/blastdbcmd.tsv"

    shell:
        r"""
        set -euo pipefail

        blastdbcmd \
            -db {params.db:q} \
            -entry_batch {input.ids:q} \
            -outfmt "%f" \
            > {output.fasta:q} \
            2> {log.stdout:q}
        """

################################################################################
# RENAME REFERENCE HEADERS
################################################################################

rule rename_reference_headers:
    message:
        "[References] Renaming reference headers for {wildcards.domain}"

    wildcard_constraints:
        domain=PHYLOGENY_DOMAIN_PATTERN

    input:
        orig_fasta=f"{PHYLOGENY_DIR}/{{domain}}/references/samples_SSU_{{domain}}_references.fasta"

    output:
        renamed_fasta=f"{PHYLOGENY_DIR}/{{domain}}/references/samples_SSU_{{domain}}_renamed.fasta"

    params:
        script=f"{PHYLOGENY_SCRIPTS_DIR}/reorder_header.py",
        lineages=lambda wc: config["phylogeny"]["blastn"]["lineage"][wc.domain]

    shell:
        r"""
        set -euo pipefail

        python3 {params.script:q} \
            --in_fasta {input.orig_fasta:q} \
            --taxonomy_tsv {params.lineages:q} \
            --out_fasta {output.renamed_fasta:q}
        """


################################################################################
# COMBINE SAMPLE-DERIVED SSUS AND RENAMED REFERENCES
################################################################################

rule combine_ssu_references:
    message:
        "[Phylogeny] Combining SSUs and references for {wildcards.domain}"

    wildcard_constraints:
        domain=PHYLOGENY_DOMAIN_PATTERN

    input:
        query=f"{ASSEMBLY_DIR}/cross_assembly/SSU/domains/{{domain}}/final/transcript.fasta",
        references=f"{PHYLOGENY_DIR}/{{domain}}/references/samples_SSU_{{domain}}_renamed.fasta"

    output:
        fasta=f"{PHYLOGENY_DIR}/{{domain}}/references/samples_SSU_{{domain}}_with_references.fasta"

    shell:
        r"""
        set -euo pipefail

        cat \
            {input.query:q} \
            {input.references:q} \
            > {output.fasta:q}
        """