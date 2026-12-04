
rule create_new_species:
    """
    Create new AUGUSTUS species parameter set.

    This rule initializes a new species in the AUGUSTUS config directory by running
    new_species.pl. Two names are involved, on purpose (#108):
      - the AUGUSTUS species is get_species_name(sample), i.e. the sample name
        with "-" and "." replaced by "_"; its parameter files are written to
        <augustus_config_path>/species/<species>/
      - augustus_config/species/{sample}_rescuedB3/ in the run directory only
        holds Snakemake bookkeeping files (.species_created, the parameter
        backup); it is not an AUGUSTUS species.
    new_species.pl is skipped if the species already has a parameters file.

    [PARAMS] min_intron_len = N: a new species gets min_intron_len N and
    splice-site windows small enough for introns of N bp, and the ranges of
    these windows in its metapars.cfg are capped so that optimize_augustus.pl
    keeps them (scripts/short_intron_params.py). A species that existed
    before is not changed; a WARNING says when it cannot use introns of N bp.
    The changes are recorded in braker4_short_introns.tsv in the species
    directory, so that the record lasts as long as the species, and copied to
    output/{sample}/short_introns.tsv for the report.

    Input:
        augustus_config: Local copy of AUGUSTUS config directory (dependency)

    Output:
        species_dir: Bookkeeping directory ({sample}_rescuedB3), not the species itself
        marker: Marker file indicating successful species creation

    Side effects:
        Creates new species parameter files in augustus_config/species/{species_name}/
    """
    input:
        augustus_config = "augustus_config/.copy_complete"
    output:
        species_dir = directory("augustus_config/species/{sample}_rescuedB3"),
        marker = "augustus_config/species/{sample}_rescuedB3/.species_created"
    log:
        "logs/{sample}/create_new_species/create_new_species.log"
    benchmark:
        "benchmarks/{sample}/create_new_species/create_new_species.txt"
    params:
        aug_config = augustus_config_path,
        species_name = lambda w: get_species_name(w),
        translation_table = config.get("translation_table", 1),
        min_intron_len = config.get("min_intron_len") or ""
    container:
        BRAKER3_CONTAINER
    threads: 1
    resources:
        mem_mb=mem_single_thread,
        runtime=int(config['slurm_args']['max_runtime'])
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {log})
        exec > {log} 2>&1

        # Set AUGUSTUS_CONFIG_PATH to our local copy (absolute path)
        export AUGUSTUS_CONFIG_PATH={params.aug_config}

        # Use file-based locking to prevent race conditions when creating species
        LOCKFILE="$AUGUSTUS_CONFIG_PATH/species/.species_creation.lock"
        exec 200>"$LOCKFILE"
        flock -x 200

        echo "[INFO] Lock acquired for species creation"
        echo "[INFO] AUGUSTUS_CONFIG_PATH set to: $AUGUSTUS_CONFIG_PATH"
        echo "[INFO] Creating new AUGUSTUS species: {params.species_name}"
        echo "[INFO] Current working directory: $(pwd)"
        echo "[INFO] Checking if config directory is writable..."
        test -w "$AUGUSTUS_CONFIG_PATH" && echo "[INFO] Config directory is writable" || echo "[ERROR] Config directory is NOT writable"

        # Check if species parameter files already exist
        SPECIES_EXISTED=0
        if [ -f "$AUGUSTUS_CONFIG_PATH/species/{params.species_name}/{params.species_name}_parameters.cfg" ]; then
            echo "[INFO] Species {params.species_name} already exists with parameter files. Skipping creation."
            SPECIES_EXISTED=1
        else
            echo "[INFO] Running new_species.pl..."
            # Create new species using new_species.pl
            if ! new_species.pl --species={params.species_name}; then
                echo "[ERROR] new_species.pl failed for species {params.species_name} in $AUGUSTUS_CONFIG_PATH/species" >&2
                echo "  Check that $AUGUSTUS_CONFIG_PATH is writable and contains species/generic, and that no" >&2
                echo "  incomplete $AUGUSTUS_CONFIG_PATH/species/{params.species_name} is left over from an earlier run." >&2
                exit 1
            fi
            if [ ! -f "$AUGUSTUS_CONFIG_PATH/species/{params.species_name}/{params.species_name}_parameters.cfg" ]; then
                echo "[ERROR] new_species.pl did not write {params.species_name}_parameters.cfg in $AUGUSTUS_CONFIG_PATH/species/{params.species_name}" >&2
                exit 1
            fi

            echo "[INFO] Successfully created species {params.species_name}"
        fi

        # Non-standard genetic code: etraining (filter_genes_etraining, train_augustus)
        # reads translation_table from the parameter file and otherwise rejects
        # genes with TAA/TAG codons (Gln in code 6) as in-frame stops.
        # Code 6 has TGA as its only stop codon (as braker.pl does).
        if [ "{params.translation_table}" != "1" ]; then
            SPECIES_PARAMS="$AUGUSTUS_CONFIG_PATH/species/{params.species_name}/{params.species_name}_parameters.cfg"
            if grep -q "^translation_table" "$SPECIES_PARAMS"; then
                sed -i "s#^translation_table\s\+\S\+#translation_table {params.translation_table}#" "$SPECIES_PARAMS"
            else
                echo "translation_table {params.translation_table}" >> "$SPECIES_PARAMS"
            fi
            if [ "{params.translation_table}" = "6" ]; then
                sed -i "s#^\(/Constant/amberprob\s\+\)\S\+#\10#" "$SPECIES_PARAMS"
                sed -i "s#^\(/Constant/ochreprob\s\+\)\S\+#\10#" "$SPECIES_PARAMS"
                sed -i "s#^\(/Constant/opalprob\s\+\)\S\+#\11#" "$SPECIES_PARAMS"
            fi
            echo "[INFO] Set translation_table {params.translation_table} and stop codon probabilities:"
            grep -E "^(translation_table|/Constant/(amber|ochre|opal)prob)" "$SPECIES_PARAMS"
        fi

        # Short introns ([PARAMS] min_intron_len): AUGUSTUS ignores intron
        # hints below min_intron_len (39) and its intron model cannot hold
        # introns shorter than its splice-site windows (42 bp with the
        # generic parameters).
        SPECIES_DIR="$AUGUSTUS_CONFIG_PATH/species/{params.species_name}"
        SHORT_RECORD="$SPECIES_DIR/braker4_short_introns.tsv"
        if [ "$SPECIES_EXISTED" = "0" ]; then
            rm -f "$SHORT_RECORD"
        fi
        if [ -n "{params.min_intron_len}" ]; then
            if [ "$SPECIES_EXISTED" = "1" ]; then
                python3 {script_dir}/short_intron_params.py \
                    --min-intron-len {params.min_intron_len} \
                    --parameters "$SPECIES_DIR/{params.species_name}_parameters.cfg" \
                    --check-only
            else
                echo "[INFO] Short introns from {params.min_intron_len} bp (min_intron_len):"
                python3 {script_dir}/short_intron_params.py \
                    --min-intron-len {params.min_intron_len} \
                    --parameters "$SPECIES_DIR/{params.species_name}_parameters.cfg" \
                    --metapars "$SPECIES_DIR/{params.species_name}_metapars.cfg" \
                    --record "$SHORT_RECORD"
            fi
        fi

        # Copy of the species record for the report, also when the setting
        # has changed or was removed since the species was created
        mkdir -p output/{wildcards.sample}
        rm -f output/{wildcards.sample}/short_introns.tsv
        if [ -f "$SHORT_RECORD" ]; then
            cp "$SHORT_RECORD" output/{wildcards.sample}/short_introns.tsv
        fi

        # Create marker file
        touch {output.marker}

        echo "[INFO] Species directory: $AUGUSTUS_CONFIG_PATH/species/{params.species_name}"
        echo "[INFO] Contents:"
        ls -la "$AUGUSTUS_CONFIG_PATH/species/{params.species_name}" | head -10 || true

        # Release lock
        flock -u 200
        rm -f "$LOCKFILE"
        """
