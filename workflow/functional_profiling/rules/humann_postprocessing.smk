################################################################################
# 1. LINK SAMPLE TABLES
################################################################################

rule humann_link_data:
    wildcard_constraints:
        metric="genefamilies|pathabundance|pathcoverage"

    input:
        table=f"{FUNCTION_DIR_READS}/{{sample}}/humann/{{sample}}_{{metric}}.tsv"

    output:
        table=f"{HUMANN_JOIN_DIR}/{{sample}}_{{metric}}.tsv"

    shell:
        r"""
        set -euo pipefail

        ln -sf "$(realpath -- {input.table:q})" {output.table:q}
        """

################################################################################
# 2. JOIN ALL SAMPLES FOR EACH METRIC
################################################################################

rule humann_join_tables:
    conda:
        str(FUNCTIONAL_ENVS_DIR / "humann.yaml")

    wildcard_constraints:
        metric="genefamilies|pathabundance|pathcoverage"

    input:
        tables=expand(
            f"{HUMANN_JOIN_DIR}/{{sample}}_{{metric}}.tsv",
            sample=SAMPLES,
            allow_missing=True,
        )

    output:
        table=f"{HUMANN_MERGED_DIR}/merged_{{metric}}.tsv"

    params:
        input_dir=f"{HUMANN_JOIN_DIR}"

    shell:
        r"""
        set -euo pipefail

        humann_join_tables \
            --input {params.input_dir:q} \
            --file_name {wildcards.metric:q} \
            --output {output.table:q}
        """


################################################################################
# 3. SPLIT STRATIFIED AND UNSTRATIFIED TABLES
################################################################################

rule humann_split_stratified:
    conda:
        str(FUNCTIONAL_ENVS_DIR / "humann.yaml")

    wildcard_constraints:
        metric="genefamilies|pathabundance|pathcoverage"

    input:
        table=f"{HUMANN_MERGED_DIR}/merged_{{metric}}.tsv"

    output:
        stratified=f"{HUMANN_MERGED_DIR}/merged_{{metric}}_stratified.tsv",
        unstratified=f"{HUMANN_MERGED_DIR}/merged_{{metric}}_unstratified.tsv"

    params:
        output_dir=f"{HUMANN_MERGED_DIR}"

    shell:
        r"""
        set -euo pipefail

        humann_split_stratified_table \
            --input {input.table:q} \
            --output {params.output_dir:q}
        """

################################################################################
# 4. NORMALIZE ABUNDANCE TABLES
################################################################################

rule humann_renorm:
    conda:
        str(FUNCTIONAL_ENVS_DIR / "humann.yaml")

    wildcard_constraints:
        metric="genefamilies|pathabundance"

    input:
        table=f"{HUMANN_MERGED_DIR}/merged_{{metric}}_unstratified.tsv"

    output:
        table=f"{HUMANN_MERGED_DIR}/merged_{{metric}}_relab.tsv"

    shell:
        r"""
        set -euo pipefail

        humann_renorm_table \
            --input {input.table:q} \
            --output {output.table:q} \
            --units relab
        """

################################################################################
# 5. REGROUP UNIREF90 GENE FAMILIES INTO REACTIONS
################################################################################

rule humann_regroup_rxn:
    conda:
        str(FUNCTIONAL_ENVS_DIR / "humann.yaml")

    input:
        table=f"{HUMANN_MERGED_DIR}/merged_genefamilies_relab.tsv"

    output:
        table=f"{HUMANN_MERGED_DIR}/merged_genefamilies_rxn.tsv"

    shell:
        r"""
        set -euo pipefail

        humann_regroup_table \
            --input {input.table:q} \
            --groups uniref90_rxn \
            --output {output.table:q}
        """