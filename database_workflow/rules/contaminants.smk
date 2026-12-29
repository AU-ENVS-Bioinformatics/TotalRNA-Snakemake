import re


################################################################################
# DOWNLOAD CONTAMINATION REFERENCE FASTA
################################################################################

if QC_SOURCES:

    rule contaminants_download:
        message:
            "[CONTAMINANTS] Download {wildcards.source}"

        conda:
            str(DATABASE_ENVS_DIR / "download.yaml")

        wildcard_constraints:
            source="|".join(re.escape(key) for key in QC_SOURCES)

        output:
            fasta=f"{QC_DB}/sources/{{source}}.fasta"

        params:
            url=lambda wc: QC_SOURCES[wc.source]["url"],
            archive=lambda wc: QC_SOURCES[wc.source]["archive"]

        log:
            stdout=f"{QC_DB}/logs/{{source}}_download.log"

        benchmark:
            f"{QC_DB}/benchmarks/{{source}}_download.benchmark.tsv"

        threads:
            1

        shell:
            r"""
            set -euo pipefail
            exec > {log.stdout:q} 2>&1
            work=$(mktemp -d {output.fasta:q}.tmp.XXXXXX)
            trap 'rm -rf -- "$work"' EXIT
            echo "Downloading {wildcards.source}"
            curl --fail --location --silent --show-error --retry 5 \
                --connect-timeout 30 --output "$work/raw" -- {params.url:q}
    
            if [[ {params.archive:q} == zip ]]; then
                unzip -p "$work/raw" '*.fasta' > "$work/prepared"
            else
                gzip -dcf < "$work/raw" > "$work/prepared"
            fi
            if ! head -c 1 "$work/prepared" | grep -q '^>'; then
                echo "Expected a FASTA header for {wildcards.source}"
                exit 1
            fi
            mv -- "$work/prepared" {output.fasta:q}
            """


################################################################################
# CONCATENATE SELECTED CONTAMINATION REFERENCES
################################################################################

if QC_CONCAT_INPUTS:

    rule contaminants_concat:
        message:
            "[CONTAMINANTS] Concatenate selected references"

        conda:
            str(DATABASE_ENVS_DIR / "download.yaml")

        input:
            fasta=QC_CONCAT_INPUTS

        output:
            fasta=f"{QC_DB}/contamination_sources.fasta"

        params:
            source_order=tuple(config["contaminants"]["concat"])

        log:
            stdout=f"{QC_DB}/logs/contaminants_concat.log"

        benchmark:
            f"{QC_DB}/benchmarks/contaminants_concat.benchmark.tsv"

        threads:
            1

        shell:
            r"""
            set -euo pipefail
            exec > {log.stdout:q} 2>&1
            tmp=$(mktemp {output.fasta:q}.tmp.XXXXXX)
            trap 'rm -f -- "$tmp"' EXIT

            for ref in {input.fasta:q}; do
                echo "Adding $ref"
                if ! head -c 1 "$ref" | grep -q '^>'; then
                    echo "Invalid FASTA header in $ref"
                    exit 1
                fi
                cat -- "$ref" >> "$tmp"
                if [[ -n "$(tail -c 1 "$ref")" ]]; then
                    printf '\n' >> "$tmp"
                fi
            done
            mv -- "$tmp" {output.fasta:q}
            """
