rule preprocess_habitat_taxonomy:
    message:
        "[KrakenTools] Extracting shared glacier-order reads from {wildcards.sample}"

    conda:
        str(SHARED_ENVS_DIR / "krakentools.yaml")

    input:
        read_1=lambda wc: grouped_ssu_read(
            wc.sample,
            "prokaryotes",
            1,
            results_dir=RESULTS_DIR,
        ),
        read_2=lambda wc: grouped_ssu_read(
            wc.sample,
            "prokaryotes",
            2,
            results_dir=RESULTS_DIR,
        ),
        report=f"{TAXONOMY_READ_DIR}/{{sample}}/SSU/silva/kraken/{{sample}}.silva.k2report",
        kraken=f"{TAXONOMY_READ_DIR}/{{sample}}/SSU/silva/kraken/{{sample}}.silva.kraken",
        taxids=config["Habitat_refinement"]["Glacier"]["order_taxids"],

    output:
        read_1=f"{HABITAT_ANALYSIS_DIR}/{{sample}}/Glacier/grouped_reads/{{sample}}.glacial_orders_R1.fastq.gz",
        read_2=f"{HABITAT_ANALYSIS_DIR}/{{sample}}/Glacier/grouped_reads/{{sample}}.glacial_orders_R2.fastq.gz",

    log:
        stdout=f"{HABITAT_ANALYSIS_DIR}/{{sample}}/Glacier/logs/{{sample}}.preprocess_habitat_taxonomy.log"

    shell:
        r"""
        set -euo pipefail

        (
            # Reject empty files and nonnumeric taxids.
            awk '
                {{
                    sub(/\r$/, "")
                    if ($0 !~ /^[0-9]+$/) {{
                        printf "Invalid taxid at line %d: %s\n", NR, $0 \
                            > "/dev/stderr"
                        invalid = 1
                    }}
                }}
                END {{
                    if (NR == 0) {{
                        print "Taxid file is empty" > "/dev/stderr"
                        invalid = 1
                    }}
                    exit invalid
                }}
            ' {input.taxids:q}

            mapfile -t taxids < <(
                sed 's/\r$//' {input.taxids:q} | LC_ALL=C sort -u
            )

            extract_kraken_reads.py \
                -k {input.kraken:q} \
                -r {input.report:q} \
                -s1 {input.read_1:q} \
                -s2 {input.read_2:q} \
                -t "${{taxids[@]}}" \
                --include-children \
                --fastq-output \
                --max 10000000000 \
                -o {output.read_1:q}.tmp.fastq \
                -o2 {output.read_2:q}.tmp.fastq

            gzip -c {output.read_1:q}.tmp.fastq > {output.read_1:q}
            gzip -c {output.read_2:q}.tmp.fastq > {output.read_2:q}

            rm -- \
                {output.read_1:q}.tmp.fastq \
                {output.read_2:q}.tmp.fastq
        ) > {log.stdout:q} 2>&1
        """
