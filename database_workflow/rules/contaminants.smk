import re

if QC_SOURCES:
        
    ################################################################################
    # DOWNLOAD CONTAMINATION REFERENCE FASTA
    ################################################################################

    rule contaminants_download:
        conda:
            str(DATABASE_ENVS_DIR / "download.yaml")

        message:
            "[CONTAMINANTS] Download and prepare {wildcards.source} reference FASTA"

        wildcard_constraints:
            source="|".join(
                re.escape(source)
                for source in QC_SOURCES
            )

        output:
            fasta=(
                f"{QC_DB}/sources/{{source}}.fasta"
            )

        log:
            stdout=(
                f"{QC_DB}/logs/{{source}}_download.log"
            )

        benchmark:
            f"{QC_DB}/benchmarks/{{source}}_download.benchmark.tsv"

        params:
            url=lambda wc: QC_SOURCES[wc.source]["url"],
            archive=lambda wc: QC_SOURCES[wc.source]["archive"]

        threads:
            1

        shell:
            r"""
            set -euo pipefail

            exec > {log.stdout:q} 2>&1

            # Create temporary download directory.
            work=$(mktemp -d {output.fasta:q}.tmp.XXXXXX)

            trap 'rm -rf -- "$work"' EXIT

            # Download reference.
            echo "Downloading {wildcards.source}"

            curl \
                --fail \
                --location \
                --silent \
                --show-error \
                --retry 5 \
                --connect-timeout 30 \
                --output "$work/reference" \
                -- {params.url:q}

            # Extract or decompress reference.
            echo "Preparing reference FASTA"

            if [[ {params.archive:q} == "zip" ]]; then

                unzip -p \
                    "$work/reference" \
                    '*.fasta' \
                    > "$work/reference.fasta"

            else

                gzip -dcf \
                    < "$work/reference" \
                    > "$work/reference.fasta"

            fi

            # Validate FASTA header.
            if ! head -c 1 "$work/reference.fasta" | grep -q '^>'; then

                echo "ERROR: Expected a FASTA header for {wildcards.source}"
                exit 1

            fi

            # Move completed reference into final destination.
            mv -- \
                "$work/reference.fasta" \
                {output.fasta:q}

            echo "Successfully prepared {wildcards.source}"
            """

    ################################################################################
    # CONCATENATE SELECTED CONTAMINATION REFERENCES
    ################################################################################

    if QC_CONCAT_INPUTS:

        rule contaminants_concat:
            conda:
                str(DATABASE_ENVS_DIR / "download.yaml")

            message:
                "[CONTAMINANTS] Concatenate selected references"

            input:
                fasta=QC_CONCAT_INPUTS

            output:
                fasta=QC_CATALOGUE

            log:
                stdout=f"{QC_DB}/logs/contaminants_concat.log"

            benchmark:
                f"{QC_DB}/benchmarks/contaminants_concat.benchmark.tsv"

            params:
                source_order=tuple(config["contaminants"]["concat"])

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