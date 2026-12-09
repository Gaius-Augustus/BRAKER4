"""
Infernal/cmscan: ncRNA prediction using Rfam covariance models.

Scans the genome against the Rfam database to identify snoRNAs, snRNAs,
miRNAs, ribozymes, and other structured ncRNAs.

Rules:
  1. plan_cmscan_chunks: assigns the genome sequences to chunks (host Python)
  2. run_cmscan: runs cmscan on one chunk in the Infernal container, one job
     per chunk, so a large genome is searched on several nodes at once
  3. merge_cmscan_chunks: joins the chunk tables into infernal.tblout, the
     table one cmscan run over the whole genome writes (host Python)
  4. convert_infernal_to_gff3: converts tblout → GFF3 (no container, uses host Python)

Chunks: the number of chunks of a sample is the size of its genome file
divided by cmscan_chunk_size (default 250 Mb), rounded up, at most
cmscan_max_chunks (default 50) and at least 1. A genome up to
cmscan_chunk_size is searched in one job, as before. It is set from the size
of the genome file in samples.csv when the Snakefile is read, so no
checkpoint is needed. Chunks hold whole sequences: cmscan treats every query
sequence on its own (hits, --oclan overlap marks, E-values; --rfam fixes the
filter thresholds), so the merged table has the hits of one run over the
whole genome. Why: one cmscan job over a repeat-rich large genome can run
longer than a partition allows (human: about 37 Mb/h on 48 cores, because
Alu copies of 7SL RNA pass the filters of Metazoa_SRP).

Overlapping hits: --clanin plus --oclan make cmscan mark a hit as a lower
scoring overlap ('=' in the olp field) only when a better hit of a family in
the same Rfam clan covers the same locus; infernal_to_gff3.py drops those and
keeps the best hit of every overlapping set. Without --oclan the 3748 of 4228
families that are in no clan would compete against unrelated families.

The Rfam database (Rfam.cm + Rfam.clanin) must be available on disk.
The files are configured via rfam_cm and rfam_clanin in config.ini [paths].
For backward compatibility, BRAKER4 also accepts rfam_path pointing to a
directory that contains both files.
cmpress indexing runs automatically inside the container on first use
(flock-guarded so concurrent samples and chunks don't race).

Container: quay.io/biocontainers/infernal:1.1.5--pl5321h031d066_2
"""

import math


def cmscan_n_chunks(sample):
    """Number of cmscan chunks of a sample, from the size of its genome file.

    The genome of samples.csv (bytes, about bp) is on disk in every mode,
    also in add-on mode, where prepare_genome cleans its headers again; the
    masked genome may not exist yet when the Snakefile is read.
    """
    try:
        size = os.path.getsize(get_raw_genome(sample))
    except (OSError, TypeError, ValueError):
        return 1
    n = math.ceil(size / config['cmscan_chunk_size'])
    return max(1, min(config['cmscan_max_chunks'], n))


def cmscan_chunk_tables(wildcards):
    return expand("output/{sample}/ncrna/cmscan/chunk_{chunk}.tblout",
                  sample=wildcards.sample,
                  chunk=range(cmscan_n_chunks(wildcards.sample)))


rule plan_cmscan_chunks:
    """Assign the sequences of the genome to the cmscan chunks."""
    input:
        genome=lambda wildcards: get_masked_genome(wildcards.sample)
    output:
        plan="output/{sample}/ncrna/cmscan/chunks.tsv"
    log:
        "logs/{sample}/ncrna/cmscan_chunks.log"
    benchmark:
        "benchmarks/{sample}/ncrna/cmscan_chunks.txt"
    params:
        n_chunks=lambda wildcards: cmscan_n_chunks(wildcards.sample),
        chunk_size=config['cmscan_chunk_size']
    threads: 1
    resources:
        mem_mb=0 if config['slurm_args'].get('skip_mem') else 4000,
        runtime=int(config['slurm_args']['max_runtime'])
    shell:
        r"""
        set -euo pipefail
        python3 {script_dir}/cmscan_chunks.py plan \
            --genome {input.genome} \
            --chunks {params.n_chunks} \
            --chunk-size {params.chunk_size} \
            -o {output.plan} \
            2> {log}
        """


rule run_cmscan:
    """Run Infernal cmscan against Rfam on one chunk of the genome."""
    input:
        genome=lambda wildcards: get_masked_genome(wildcards.sample),
        plan="output/{sample}/ncrna/cmscan/chunks.tsv",
        rfam_cm=config['rfam_cm'],
        rfam_clanin=config['rfam_clanin']
    output:
        tblout="output/{sample}/ncrna/cmscan/chunk_{chunk}.tblout"
    wildcard_constraints:
        chunk=r"\d+"
    log:
        "logs/{sample}/ncrna/infernal_chunk_{chunk}.log"
    benchmark:
        "benchmarks/{sample}/ncrna/cmscan_chunk_{chunk}.txt"
    threads: int(config['slurm_args']['cpus_per_task'])
    resources:
        mem_mb=int(config['slurm_args']['mem_of_node']),
        runtime=int(config['slurm_args']['max_runtime'])
    container:
        INFERNAL_CONTAINER
    shell:
        r"""
        set -euo pipefail
        CHUNK_DIR=$(dirname {output.tblout})
        NAMES="$CHUNK_DIR/chunk_{wildcards.chunk}.names"
        CHUNK_FA="$CHUNK_DIR/chunk_{wildcards.chunk}.fa"
        trap 'rm -f "$NAMES" "$CHUNK_FA"' EXIT

        RFAM_CM=$(readlink -f {input.rfam_cm})
        RFAM_CLANIN=$(readlink -f {input.rfam_clanin})

        echo "[INFO] Running Infernal cmscan against Rfam, chunk {wildcards.chunk}..." > {log}
        echo "[INFO] Rfam CM: $RFAM_CM" >> {log}
        echo "[INFO] Threads: {threads}" >> {log}

        # The sequences of this chunk (column 3 of the plan), cut out of the
        # genome by their name (header up to the first whitespace).
        awk -F'\t' -v c={wildcards.chunk} '!/^#/ && $3 == c {{ print $1 }}' {input.plan} > "$NAMES"
        n_seq=$(wc -l < "$NAMES" | tr -d ' ')
        if [ "$n_seq" -eq 0 ]; then
            echo "# no sequences in chunk {wildcards.chunk}" > {output.tblout}
            echo "[INFO] No sequences in this chunk (fewer sequences than chunks)" >> {log}
            exit 0
        fi
        awk -v names="$NAMES" '
            BEGIN {{ while ((getline n < names) > 0) keep[n] = 1 }}
            /^>/  {{ split(substr($0, 2), f, /[ \t]/); p = (f[1] in keep) }}
            p
        ' {input.genome} > "$CHUNK_FA"
        n_fa=$(grep -c '^>' "$CHUNK_FA" || true)
        if [ "$n_fa" -ne "$n_seq" ]; then
            echo "[ERROR] chunk {wildcards.chunk}: $n_seq sequences in the plan, $n_fa found in {input.genome}" >> {log}
            exit 1
        fi
        echo "[INFO] $n_seq sequences in this chunk" >> {log}

        # Index Rfam.cm with cmpress if not already done.
        # flock prevents races when several samples or chunks start concurrently.
        if [ ! -f "$RFAM_CM.i1m" ]; then
            echo "[INFO] Rfam index not found, running cmpress..." >> {log}
            (
                flock -x 9
                # Re-check after acquiring lock (another job may have finished first)
                if [ ! -f "$RFAM_CM.i1m" ]; then
                    cmpress "$RFAM_CM" >> {log} 2>&1
                    echo "[INFO] cmpress completed" >> {log}
                else
                    echo "[INFO] Another job already ran cmpress" >> {log}
                fi
            ) 9>"$RFAM_CM.lock"
        fi

        cmscan \
            --cut_ga \
            --rfam \
            --nohmmonly \
            --clanin $RFAM_CLANIN \
            --oclan \
            --fmt 2 \
            --cpu {threads} \
            --tblout {output.tblout} \
            $RFAM_CM \
            "$CHUNK_FA" \
            > /dev/null \
            2>> {log}

        n_hits=$(grep -cv '^#' {output.tblout} || true)
        echo "[INFO] cmscan found $n_hits raw hits in chunk {wildcards.chunk}" >> {log}

        # Record software version (once per sample: chunk 0 always has the
        # longest sequence)
        if [ "{wildcards.chunk}" = "0" ]; then
            VERSIONS_FILE=output/{wildcards.sample}/software_versions.tsv
            INFERNAL_VER=$(cmscan -h 2>&1 | head -2 | tail -1 | sed 's/.*INFERNAL //' | sed 's/ .*//' || echo "unknown")
            ( flock 9; printf "Infernal\t%s\n" "$INFERNAL_VER" >> "$VERSIONS_FILE" ) 9>"$VERSIONS_FILE.lock"
        fi
        """


rule merge_cmscan_chunks:
    """Join the cmscan tables of the chunks into infernal.tblout."""
    input:
        plan="output/{sample}/ncrna/cmscan/chunks.tsv",
        tables=cmscan_chunk_tables
    output:
        tblout="output/{sample}/ncrna/infernal.tblout"
    log:
        "logs/{sample}/ncrna/infernal.log"
    benchmark:
        "benchmarks/{sample}/ncrna/cmscan_merge.txt"
    params:
        genome=lambda wildcards: get_masked_genome(wildcards.sample)
    threads: 1
    resources:
        mem_mb=0 if config['slurm_args'].get('skip_mem') else 4000,
        runtime=int(config['slurm_args']['max_runtime'])
    shell:
        r"""
        set -euo pipefail
        python3 {script_dir}/cmscan_chunks.py merge \
            --plan {input.plan} \
            --genome {params.genome} \
            -o {output.tblout} \
            {input.tables} \
            2> {log}
        n_hits=$(grep -cv '^#' {output.tblout} || true)
        echo "[INFO] cmscan found $n_hits raw hits" >> {log}
        """


rule convert_infernal_to_gff3:
    """Convert Infernal tblout to GFF3 format (runs on host, no container)."""
    input:
        tblout="output/{sample}/ncrna/infernal.tblout"
    output:
        gff="output/{sample}/ncrna/ncRNAs_infernal.gff3"
    log:
        "logs/{sample}/ncrna/infernal_to_gff3.log"
    benchmark:
        "benchmarks/{sample}/ncrna/infernal_to_gff3.txt"
    params:
        sample="{sample}"
    threads: 1
    resources:
        mem_mb=0 if config['slurm_args'].get('skip_mem') else 4000,
        runtime=int(config['slurm_args']['max_runtime'])
    shell:
        r"""
        set -euo pipefail
        python3 {script_dir}/infernal_to_gff3.py \
            -i {input.tblout} \
            -o {output.gff} \
            -p {params.sample} \
            --family-types {script_dir}/rfam_family_types.tsv \
            2> {log}

        n_ncrna=$(grep -cv '^#' {output.gff} || echo 0)
        echo "[INFO] Converted $n_ncrna ncRNA features to GFF3" >> {log}

        # Report
        REPORT_DIR=output/{wildcards.sample}
        source {script_dir}/report_citations.sh
        cite infernal "$REPORT_DIR" || true
        cite rfam "$REPORT_DIR" || true
        """
