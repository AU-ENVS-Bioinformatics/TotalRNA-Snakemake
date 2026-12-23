################################################################################
# SSU: RETAIN WHOLE CONTIGS WITH SUFFICIENT SSU COVERAGE
################################################################################

rule assembly_filter_ssu:
    message:
        "[SSU filtering] Filtering {wildcards.assembly}/SSU by Rfam coverage"

    wildcard_constraints:
        assembly="coassembly|cross_assembly"

    input:
        fasta=f"{ASSEMBLY_DIR}/{{assembly}}/SSU/postprocessing/SSU_dereplicated.fasta",
        tblout=f"{ASSEMBLY_DIR}/{{assembly}}/SSU/postprocessing/SSU_rfam_hits.tbl"

    output:
        fasta=f"{ASSEMBLY_DIR}/{{assembly}}/SSU/postprocessing/SSU_rfam_filtered.fasta",
        removed=f"{ASSEMBLY_DIR}/{{assembly}}/SSU/postprocessing/SSU_rfam_removed.fasta",
        report=f"{ASSEMBLY_DIR}/{{assembly}}/SSU/postprocessing/SSU_rfam_filter_report.tsv"

    params:
        script=f"{workflow.basedir}/reconstruction/scripts/filter_ssu.py",
        coverage=config["reconstruction"]["coassembly_postprocessing"]["SSU"].get("min_ssu_contig_coverage", 0.80)

    threads:
        1

    log:
        stdout=f"{ASSEMBLY_DIR}/{{assembly}}/SSU/logs/SSU_filter_rfam.log"

    shell:
        r"""
        set -euo pipefail

        python3 {params.script:q} \
            --fasta {input.fasta:q} \
            --tblout {input.tblout:q} \
            --output {output.fasta:q} \
            --removed_out {output.removed:q} \
            --report {output.report:q} \
            --min-ssu-coverage {params.coverage} \
            > {log.stdout:q} 2>&1
        """

################################################################################
# SSU: ORIENTATION AND REFERENCE-BASED CHIMERA SCREENING
################################################################################

rule coassembly_ssu_chimera:
    message:
        "[VSEARCH] Orienting SSU contigs and screening for apparent chimeras"

    conda:
        str(SHARED_ENVS_DIR / "vsearch.yaml")

    input:
        fasta=f"{ASSEMBLY_DIR}/coassembly/SSU/postprocessing/SSU_rfam_filtered.fasta"

    output:
        oriented=f"{ASSEMBLY_DIR}/coassembly/SSU/postprocessing/SSU_oriented.fasta",
        unoriented=f"{ASSEMBLY_DIR}/coassembly/SSU/postprocessing/SSU_unoriented.fasta",
        chimeras=f"{ASSEMBLY_DIR}/coassembly/SSU/postprocessing/SSU_chimeras.fasta",
        borderline=f"{ASSEMBLY_DIR}/coassembly/SSU/postprocessing/SSU_chimera_borderline.fasta",
        report=f"{ASSEMBLY_DIR}/coassembly/SSU/postprocessing/SSU_chimera_report.tsv",
        nonchimeras=f"{ASSEMBLY_DIR}/coassembly/SSU/final/transcript.fasta"

    params:
        database=config["RNA_classification"]["databases"]["sortmeRNA_ssu"],
        options=config["reconstruction"]["coassembly_postprocessing"]["SSU"]["chimera"].get("options", ""),
        minlength=config["reconstruction"]["coassembly_postprocessing"]["SSU"].get("minlength") or 1,
        maxlength=config["reconstruction"]["coassembly_postprocessing"]["SSU"].get("maxlength") or 2147481646

    threads:
        config["reconstruction"]["coassembly_postprocessing"]["SSU"]["chimera"].get("threads", 12)

    log:
        stdout=f"{ASSEMBLY_DIR}/coassembly/SSU/logs/SSU_chimera.log"

    shell:
        r"""
        set -euo pipefail

        # Initialize outputs, including when the input is empty.
        for file in {output:q}; do
            : > "$file"
        done
        : > {log.stdout:q}

        if [ -s {input.fasta:q} ]; then
            vsearch \
                --orient {input.fasta:q} \
                --db {params.database:q} \
                --fastaout {output.oriented:q} \
                --notmatched {output.unoriented:q} \
                --threads {threads} \
                --minseqlength {params.minlength} \
                --maxseqlength {params.maxlength} \
                {params.options} \
                >> {log.stdout:q} 2>&1
        fi

        if [ -s {output.oriented:q} ]; then
            vsearch \
                --uchime_ref {output.oriented:q} \
                --db {params.database:q} \
                --nonchimeras {output.nonchimeras:q} \
                --chimeras {output.chimeras:q} \
                --borderline {output.borderline:q} \
                --uchimeout {output.report:q} \
                --threads {threads} \
                --minseqlength {params.minlength} \
                --maxseqlength {params.maxlength} \
                {params.options} \
                >> {log.stdout:q} 2>&1
        fi
        """

################################################################################
# SSU: SPLIT RETAINED CONTIGS INTO DOMAINS
################################################################################

rule assembly_split_ssu_domains:
    message:
        "[SSU grouping] Extracting {wildcards.domain} from {wildcards.assembly}/SSU"

    conda:
        str(SHARED_ENVS_DIR / "seqkit.yaml")

    wildcard_constraints:
        assembly="cross_assembly",
        domain="archaea|bacteria|eukaryotes"

    input:
        fasta=f"{ASSEMBLY_DIR}/{{assembly}}/SSU/postprocessing/SSU_rfam_filtered.fasta",
        report=f"{ASSEMBLY_DIR}/{{assembly}}/SSU/postprocessing/SSU_rfam_filter_report.tsv"

    output:
        fasta=f"{ASSEMBLY_DIR}/{{assembly}}/SSU/domains/{{domain}}.fasta",
        ids=f"{ASSEMBLY_DIR}/{{assembly}}/SSU/domains/{{domain}}.ids"

    threads:
        1

    log:
        stdout=f"{ASSEMBLY_DIR}/{{assembly}}/SSU/logs/{{domain}}_split.log"

    shell:
        r"""
        set -euo pipefail

        awk -F '\t' -v domain={wildcards.domain:q} '
            BEGIN {{
                groups["SSU_rRNA_archaea"] = "archaea"
                groups["SSU_rRNA_bacteria"] = "bacteria"
                groups["SSU_rRNA_eukarya"] = "eukaryotes"
                groups["SSU_rRNA_microsporidia"] = "eukaryotes"
                groups["SSU_trypano_mito"] = "eukaryotes"
            }}
            $12 == "retained" && groups[$3] == domain {{
                print $1
            }}
        ' {input.report:q} > {output.ids:q}
        if [ -s {output.ids:q} ]; then
            seqkit grep \
                --threads {threads} \
                --pattern-file {output.ids:q} \
                {input.fasta:q} \
                > {output.fasta:q} \
                2> {log.stdout:q}
        else
            : > {output.fasta:q}
            printf 'No retained contigs assigned to %s.\n' {wildcards.domain:q} > {log.stdout:q}
        fi
        """

################################################################################
# SAMPLE-DERIVED SSU: DOMAIN-SPECIFIC CHIMERA SCREENING
################################################################################

rule cross_assembly_ssu_domain_chimera:
    message:
        "[VSEARCH] Orienting and screening cross-assembly SSU: {wildcards.domain}"

    conda:
        str(SHARED_ENVS_DIR / "vsearch.yaml")

    wildcard_constraints:
        domain="archaea|bacteria|eukaryotes"

    input:
        fasta=f"{ASSEMBLY_DIR}/cross_assembly/SSU/domains/{{domain}}.fasta"

    output:
        oriented=f"{ASSEMBLY_DIR}/cross_assembly/SSU/domains/{{domain}}/postprocessing/SSU_oriented.fasta",
        unoriented=f"{ASSEMBLY_DIR}/cross_assembly/SSU/domains/{{domain}}/postprocessing/SSU_unoriented.fasta",
        chimeras=f"{ASSEMBLY_DIR}/cross_assembly/SSU/domains/{{domain}}/postprocessing/SSU_chimeras.fasta",
        borderline=f"{ASSEMBLY_DIR}/cross_assembly/SSU/domains/{{domain}}/postprocessing/SSU_chimera_borderline.fasta",
        report=f"{ASSEMBLY_DIR}/cross_assembly/SSU/domains/{{domain}}/postprocessing/SSU_chimera_report.tsv",
        nonchimeras=f"{ASSEMBLY_DIR}/cross_assembly/SSU/domains/{{domain}}/final/transcript.fasta"

    params:
        database=lambda wc: config["reconstruction"]["ssu_postprocessing"]["chimera"]["references"][wc.domain],
        options=config["reconstruction"]["ssu_postprocessing"]["chimera"].get("options", ""),
        minlength=config["reconstruction"]["coassembly_postprocessing"]["SSU"].get("minlength") or 1,
        maxlength=config["reconstruction"]["coassembly_postprocessing"]["SSU"].get("maxlength") or 2147481646

    threads:
        config["reconstruction"]["ssu_postprocessing"]["chimera"].get("threads", 12)

    log:
        stdout=f"{ASSEMBLY_DIR}/cross_assembly/SSU/logs/{{domain}}_chimera.log"

    shell:
        r"""
        set -euo pipefail

        # Initialize all outputs, including for empty domain FASTAs.
        for file in {output:q}; do
            : > "$file"
        done
        : > {log.stdout:q}
        
        if [ -s {input.fasta:q} ]; then
            vsearch \
                --orient {input.fasta:q} \
                --db {params.database:q} \
                --fastaout {output.oriented:q} \
                --notmatched {output.unoriented:q} \
                --threads {threads} \
                --minseqlength {params.minlength} \
                --maxseqlength {params.maxlength} \
                {params.options} \
                >> {log.stdout:q} 2>&1
        else
            printf 'No contigs assigned to %s.\n' {wildcards.domain:q} >> {log.stdout:q}
        fi
        
        if [ -s {output.oriented:q} ]; then
            vsearch \
                --uchime_ref {output.oriented:q} \
                --db {params.database:q} \
                --nonchimeras {output.nonchimeras:q} \
                --chimeras {output.chimeras:q} \
                --borderline {output.borderline:q} \
                --uchimeout {output.report:q} \
                --threads {threads} \
                --minseqlength {params.minlength} \
                --maxseqlength {params.maxlength} \
                {params.options} \
                >> {log.stdout:q} 2>&1
        fi
        """