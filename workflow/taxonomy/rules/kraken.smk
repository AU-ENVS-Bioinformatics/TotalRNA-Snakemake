rule kraken2:
    message:
        "[Kraken2] Classifying {wildcards.marker} reads from {wildcards.sample} against {wildcards.database}"

    conda:
        str(SHARED_ENVS_DIR / "kraken2.yaml")

    wildcard_constraints:
        marker="SSU|ITS"

    input:
        read_1=lambda wc: taxonomy_read_1(wc,results_dir=RESULTS_DIR,),
        read_2=lambda wc: taxonomy_read_2(wc,results_dir=RESULTS_DIR,),

    output:
        report=f"{TAXONOMY_READ_DIR}/{{sample}}/{{marker}}/{{database}}/kraken/{{sample}}.{{database}}.k2report",
        kraken=f"{TAXONOMY_READ_DIR}/{{sample}}/{{marker}}/{{database}}/kraken/{{sample}}.{{database}}.kraken",

    params:
        db=lambda wc: kraken_db(wc, config=config),
        options=lambda wc: kraken_options(wc, config=config),

    threads:
        lambda wc: kraken_threads(wc, config=config)

    log:
        stdout=f"{TAXONOMY_READ_DIR}/{{sample}}/{{marker}}/{{database}}/logs/{{sample}}.{{database}}.kraken2.log",

    benchmark:
        f"{TAXONOMY_READ_DIR}/{{sample}}/{{marker}}/{{database}}/benchmarks/{{sample}}.{{database}}.kraken2.tsv"

    shell:
        r"""
        set -euo pipefail

        r1_lines=$(gzip -cd {input.read_1:q} | wc -l)
        r2_lines=$(gzip -cd {input.read_2:q} | wc -l)
        
        if [ "$r1_lines" -eq 0 ] && [ "$r2_lines" -eq 0 ]; then
            echo "[Kraken2] No input read pairs; skipping classification." > {log.stdout:q}
            : > {output.kraken:q}
            : > {output.report:q}
        elif [ "$r1_lines" -ne "$r2_lines" ] || [ "$((r1_lines % 4))" -ne 0 ]; then
            echo "[ERROR] Paired FASTQs have unequal line counts or incomplete records." > {log.stdout:q}
            exit 1
        else
            kraken2 \
                --db {params.db:q} \
                --threads {threads} \
                --report {output.report:q} \
                --output {output.kraken:q} \
                {input.read_1:q} \
                {input.read_2:q} \
                {params.options} \
                > {log.stdout:q} 2>&1
            if [ ! -s {output.kraken:q} ] || [ ! -s {output.report:q} ]; then
                echo "[ERROR] Missing or empty Kraken2 outputs for nonempty inputs." >> {log.stdout:q}
                exit 1
            fi
        fi
        """


rule kraken2_group_reads:
    message:
        "[KrakenTools] Separating SILVA-classified SSU reads from {wildcards.sample} into prokaryotes and eukaryotes"

    conda:
        str(SHARED_ENVS_DIR / "krakentools.yaml")

    input:
        read_1=lambda wc: original_ssu_read(wc, 1, results_dir=RESULTS_DIR),
        read_2=lambda wc: original_ssu_read(wc, 2, results_dir=RESULTS_DIR),
        report=f"{TAXONOMY_READ_DIR}/{{sample}}/SSU/silva/kraken/{{sample}}.silva.k2report",
        kraken=f"{TAXONOMY_READ_DIR}/{{sample}}/SSU/silva/kraken/{{sample}}.silva.kraken"

    output:
        prokaryotes_1=grouped_ssu_read("{sample}", "prokaryotes", 1, results_dir=RESULTS_DIR),
        prokaryotes_2=grouped_ssu_read("{sample}", "prokaryotes", 2, results_dir=RESULTS_DIR),
        eukaryotes_1=grouped_ssu_read("{sample}", "eukaryotes", 1, results_dir=RESULTS_DIR),
        eukaryotes_2=grouped_ssu_read("{sample}", "eukaryotes", 2, results_dir=RESULTS_DIR)

    params:
        prokaryote_taxids=lambda wc: " ".join(map(str, config["taxonomy"]["SSU"]["domain_split"]["prokaryotes"])),
        eukaryote_taxids=lambda wc: " ".join(map(str, config["taxonomy"]["SSU"]["domain_split"]["eukaryotes"])),

    log:
        stdout=f"{TAXONOMY_READ_DIR}/{{sample}}/SSU/silva/logs/{{sample}}.group_reads.log"

    shell:
        r"""
        set -euo pipefail

        (
            if [ ! -s {input.kraken:q} ] && [ ! -s {input.report:q} ]; then
                echo "[KrakenTools] Empty SILVA classification; creating empty read groups."
                : > {output.prokaryotes_1:q}.tmp.fastq
                : > {output.prokaryotes_2:q}.tmp.fastq
                : > {output.eukaryotes_1:q}.tmp.fastq
                : > {output.eukaryotes_2:q}.tmp.fastq
            elif [ ! -s {input.kraken:q} ] || [ ! -s {input.report:q} ]; then
                echo "[ERROR] Inconsistent SILVA classification outputs: only one file is nonempty."
                exit 1
            else
                extract_kraken_reads.py \
                    -k {input.kraken:q} \
                    -r {input.report:q} \
                    -s1 {input.read_1:q} \
                    -s2 {input.read_2:q} \
                    -t {params.prokaryote_taxids} \
                    --include-children \
                    --fastq-output \
                    -o {output.prokaryotes_1:q}.tmp.fastq \
                    -o2 {output.prokaryotes_2:q}.tmp.fastq
                extract_kraken_reads.py \
                    -k {input.kraken:q} \
                    -r {input.report:q} \
                    -s1 {input.read_1:q} \
                    -s2 {input.read_2:q} \
                    -t {params.eukaryote_taxids} \
                    --include-children \
                    --fastq-output \
                    -o {output.eukaryotes_1:q}.tmp.fastq \
                    -o2 {output.eukaryotes_2:q}.tmp.fastq
            fi
            gzip -c {output.prokaryotes_1:q}.tmp.fastq > {output.prokaryotes_1:q}
            gzip -c {output.prokaryotes_2:q}.tmp.fastq > {output.prokaryotes_2:q}
            gzip -c {output.eukaryotes_1:q}.tmp.fastq > {output.eukaryotes_1:q}
            gzip -c {output.eukaryotes_2:q}.tmp.fastq > {output.eukaryotes_2:q}
            rm -- \
                {output.prokaryotes_1:q}.tmp.fastq \
                {output.prokaryotes_2:q}.tmp.fastq \
                {output.eukaryotes_1:q}.tmp.fastq \
                {output.eukaryotes_2:q}.tmp.fastq
        ) > {log.stdout:q} 2>&1
        """
