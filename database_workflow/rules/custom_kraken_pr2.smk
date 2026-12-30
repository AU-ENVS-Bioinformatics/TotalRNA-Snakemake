################################################################################
# PRESERVE ALL NINE PR2 LEVELS INCLUDING PLACEHOLDERS
################################################################################

rule pr2_taxonomy:
    message:
        "[PR2] Build custom taxonomy and tag SSU references"

    conda:
        str(DATABASE_ENVS_DIR / "download.yaml")

    input:
        fasta=f"{PR2_DIR}/SSU/mothur/pr2_version_{PR2_VERSION}_SSU_mothur.fasta",
        tax=f"{PR2_DIR}/SSU/mothur/pr2_version_{PR2_VERSION}_SSU_mothur.tax",
        script=str(DATABASE_SCRIPTS_DIR / "pr2_mothur_to_kraken2.py")

    output:
        nodes=f"{PR2_DB}/taxonomy/nodes.dmp",
        names=f"{PR2_DB}/taxonomy/names.dmp",
        audit=f"{PR2_DB}/taxonomy/pr2_taxonomy_nodes.tsv",
        mapping=f"{PR2_DB}/seqid2taxid.tsv",
        fasta=f"{PR2_DB}/source/pr2_ssu_kraken.fasta"

    params:
        first=config["pr2"]["taxonomy"]["first_taxid"],
        db=str(PR2_DB)

    log:
        stdout=f"{PR2_DIR}/logs/pr2_taxonomy.log"

    benchmark:
        f"{PR2_DIR}/benchmarks/pr2_taxonomy.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail
        exec > {log.stdout:q} 2>&1
        work=$(mktemp -d {params.db:q}/.convert.XXXXXX)
        trap 'rm -rf -- "$work"' EXIT

        python {input.script:q} \
            --fasta {input.fasta:q} \
            --taxonomy {input.tax:q} \
            --first-taxid {params.first} \
            --output-dir "$work"

        mv "$work/taxonomy/nodes.dmp" {output.nodes:q}
        mv "$work/taxonomy/names.dmp" {output.names:q}
        mv "$work/taxonomy/pr2_taxonomy_nodes.tsv" {output.audit:q}
        mv "$work/seqid2taxid.tsv" {output.mapping:q}
        mv "$work/source/pr2_ssu_kraken.fasta" {output.fasta:q}
        """


rule pr2_validate_taxonomy:
    message:
        "[PR2] Check every sequence, synthetic taxid and nine-level lineage"

    conda:
        str(DATABASE_ENVS_DIR / "download.yaml")

    input:
        fasta=f"{PR2_DIR}/SSU/mothur/pr2_version_{PR2_VERSION}_SSU_mothur.fasta",
        tax=f"{PR2_DIR}/SSU/mothur/pr2_version_{PR2_VERSION}_SSU_mothur.tax",
        converted=rules.pr2_taxonomy.output,
        script=str(DATABASE_SCRIPTS_DIR / "validate_pr2.py")

    output:
        report=ensure(f"{PR2_DB}/taxonomy_validation.txt", non_empty=True)

    params:
        db=str(PR2_DB)

    log:
        stdout=f"{PR2_DIR}/logs/pr2_validate_taxonomy.log"

    benchmark:
        f"{PR2_DIR}/benchmarks/pr2_validate_taxonomy.tsv"

    threads:
        1

    shell:
        r"""
        set -euo pipefail
        python {input.script:q} --db {params.db:q} \
            --taxonomy {input.tax:q} --fasta {input.fasta:q} \
            > {output.report:q} 2> {log.stdout:q}
        """


rule pr2_kraken_build:
    message:
        "[PR2] Build Kraken2 2.1.6 in a clean workspace"

    conda:
        str(DATABASE_ENVS_DIR / "pr2_build.yaml")

    input:
        validated=f"{PR2_DB}/taxonomy_validation.txt",
        nodes=f"{PR2_DB}/taxonomy/nodes.dmp",
        names=f"{PR2_DB}/taxonomy/names.dmp",
        fasta=f"{PR2_DB}/source/pr2_ssu_kraken.fasta"

    output:
        hash=ensure(f"{PR2_DB}/hash.k2d", non_empty=True),
        opts=ensure(f"{PR2_DB}/opts.k2d", non_empty=True),
        taxo=ensure(f"{PR2_DB}/taxo.k2d", non_empty=True),
        mapping=ensure(f"{PR2_DB}/seqid2taxid.map", non_empty=True),
        library=directory(f"{PR2_DB}/library"),
        inspect=ensure(f"{PR2_DB}/kraken2_inspect.txt", non_empty=True)

    params:
        db=str(PR2_DB),
        k=config["pr2"]["kraken"]["kmer_len"],
        minimizer=config["pr2"]["kraken"]["minimizer_len"],
        mask="" if config["pr2"]["kraken"]["masking"] else "--no-masking"

    log:
        stdout=f"{PR2_DIR}/logs/pr2_kraken_build.log"

    benchmark:
        f"{PR2_DIR}/benchmarks/pr2_kraken_build.tsv"

    threads:
        config["pr2"]["kraken"]["threads"]

    shell:
        r"""
        set -euo pipefail
        exec > {log.stdout:q} 2>&1
        work=$(mktemp -d {params.db:q}/.index.XXXXXX)
        trap 'rm -rf -- "$work"' EXIT
        mkdir "$work/taxonomy"
        cp {input.nodes:q} {input.names:q} "$work/taxonomy/"

        kraken2-build --add-to-library {input.fasta:q} --db "$work" {params.mask}
        kraken2-build --build --db "$work" --threads {threads} \
            --kmer-len {params.k} --minimizer-len {params.minimizer}
        kraken2-inspect --db "$work" > {output.inspect:q}
        mv "$work/"*.k2d "$work/seqid2taxid.map" {params.db:q}/
        mv -T "$work/library" {output.library:q}
        """


rule pr2_kraken_selftest:
    message:
        "[PR2] Check library mappings and classify every reference"

    conda:
        str(DATABASE_ENVS_DIR / "pr2_build.yaml")

    input:
        index=rules.pr2_kraken_build.output,
        fasta=f"{PR2_DB}/source/pr2_ssu_kraken.fasta",
        nodes=f"{PR2_DB}/taxonomy/nodes.dmp",
        mapping=f"{PR2_DB}/seqid2taxid.tsv",
        script=str(DATABASE_SCRIPTS_DIR / "check_pr2_index.py")

    output:
        report=ensure(f"{PR2_DB}/selftest.report", non_empty=True),
        summary=ensure(f"{PR2_DB}/selftest.tsv", non_empty=True)

    params:
        db=str(PR2_DB)

    log:
        stdout=f"{PR2_DIR}/logs/pr2_kraken_selftest.log"

    benchmark:
        f"{PR2_DIR}/benchmarks/pr2_kraken_selftest.tsv"

    threads:
        config["pr2"]["kraken"]["threads"]

    shell:
        r"""
        set -euo pipefail
        exec 2> {log.stdout:q}
        kraken2 --db {params.db:q} --threads {threads} \
            --report {output.report:q} {input.fasta:q} \
            | python {input.script:q} {params.db:q} > {output.summary:q}
        """


if config["pr2"].get("bracken", {}).get("enabled", False):

    rule pr2_bracken_build:
        message:
            "[PR2] Build Bracken distributions sequentially for {params.lengths} bp"

        conda:
            str(DATABASE_ENVS_DIR / "pr2_build.yaml")

        input:
            index=rules.pr2_kraken_build.output,
            test=rules.pr2_kraken_selftest.output,
            nodes=f"{PR2_DB}/taxonomy/nodes.dmp",
            names=f"{PR2_DB}/taxonomy/names.dmp"

        output:
            distributions=[
                ensure(f"{PR2_DB}/database{length}mers.kmer_distrib", non_empty=True)
                for length in config["pr2"]["bracken"]["read_lengths"]
            ]

        params:
            db=str(PR2_DB),
            k=config["pr2"]["kraken"]["kmer_len"],
            lengths=config["pr2"]["bracken"]["read_lengths"]

        log:
            stdout=f"{PR2_DIR}/logs/pr2_bracken_build.log"

        benchmark:
            f"{PR2_DIR}/benchmarks/pr2_bracken_build.tsv"

        threads:
            config["pr2"]["bracken"]["threads"]

        shell:
            r"""
            set -euo pipefail
            exec > {log.stdout:q} 2>&1
            db={params.db:q}
            work=$(mktemp -d "$db/.bracken.XXXXXX")
            trap 'rm -rf -- "$work"' EXIT
            mkdir "$work/taxonomy"
            cp {input.nodes:q} {input.names:q} "$work/taxonomy/"
            cp -r "$db/library" "$db/seqid2taxid.map" "$db/"*.k2d "$work/"
            for length in {params.lengths}; do
                bracken-build -d "$work" -t {threads} -k {params.k} -l "$length"
                file="database$length"mers.kmer_distrib
                test "$(wc -l < "$work/$file")" -gt 1
                mv "$work/$file" "$db/$file"
            done
            """
