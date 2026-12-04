"""
Optional functional annotation of BRAKER4 predicted proteins with FANTASIA-Lite
(V1.2).

FANTASIA-Lite assigns GO terms to each predicted protein using ProtT5
(prot_t5_xl_uniref50) protein language model embeddings and an external lookup
bundle (lookup_table.npz, annotations.json, accessions.json) that is
bind-mounted at runtime from fantasia.lookup_dir -- it is NOT baked into the
container.  Download the bundle from Zenodo (concept DOI
10.5281/zenodo.19742925) and set lookup_dir in [fantasia] before enabling
this step.

Container: the Apptainer image that FANTASIA-Lite publishes on GHCR
(FANTASIA_IMAGE in the Snakefile; CUDA 12.8, PyTorch 2.7.1, code under
/opt/fantasia/src, venv /opt/fantasia/venv). The image pins the ProtT5
revision it loads; the rule reads that revision from the image and requires
the matching snapshot in hf_cache_dir, since the run is offline. The
container's own generate_embeddings.py is used unchanged (BRAKER4 bind-mounted
a patched copy until 0.8.3, which kept an April 2026 version of the embedder
in front of every newer image).

This step is OFF BY DEFAULT and is the most fragile component of BRAKER4.
[fantasia] device = gpu (default) runs ProtT5 with --nv on an NVIDIA GPU.
device = cpu runs fantasia_pipeline.py with --device cpu, without --nv and
without a GPU request, as BOUDICCA's [FANTASIA] device = cpu: much slower,
but no GPU queue. See README.md (run_fantasia section) for the warnings.

The singularity invocation follows FANTASIA-Lite's own HPC launcher
(scripts/fantasia-hpc): --cleanenv, HF_HOME/HF_HUB_CACHE on the read-only
model cache, HF_HUB_OFFLINE/TRANSFORMERS_OFFLINE, explicit run.log,
run_metadata.yaml and model_provenance.yaml paths.

Three rules:
    - fantasia_gpu_check: GPU probe at the start of the run (no inputs, so
                          Snakemake runs it first); a missing GPU stops the
                          run in minutes, not after hours of gene prediction
                          (device = gpu only)
    - fantasia_annotate:  ProtT5 embedding + GO lookup, produces results.csv
    - fantasia_summarize: parses results.csv, writes summary.txt + GO bar plot
"""


FANTASIA_SIF        = config['fantasia']['sif']
FANTASIA_HF_CACHE   = config['fantasia']['hf_cache_dir']
FANTASIA_LOOKUP_DIR = config['fantasia']['lookup_dir']
FANTASIA_ADD_PARAMS = config['fantasia'].get('additional_params', '') or ''
FANTASIA_MIN_SCORE  = float(config['fantasia'].get('min_score', 0.5))
FANTASIA_ON_GPU     = config['fantasia'].get('device', 'gpu') == 'gpu'

# fantasia_annotate's SLURM resources: the [fantasia] partition in both modes;
# a GPU (gres) only with device = gpu
_fantasia_resources = {
    'mem_mb': int(config['fantasia'].get('mem_mb', config['slurm_args']['mem_of_node'])),
    'runtime': int(config['fantasia'].get('max_runtime', config['slurm_args']['max_runtime'])),
    'slurm_partition': config['fantasia'].get('partition', ''),
}
if FANTASIA_ON_GPU:
    _fantasia_resources['gres'] = "gpu:" + str(config['fantasia'].get('gpus', 1))


rule fantasia_gpu_check:
    """Check for a usable GPU where fantasia_annotate will run, at the start of the run.

    No inputs, so Snakemake schedules it first, on the partition and gres of
    fantasia_annotate with a minimal reservation. Same checks as
    fantasia_annotate, which repeats them on its own node: a visible CUDA GPU
    with at least 15000 MiB free (ProtT5-XL needs about 14 GB).
    """
    output:
        ok="output/.fantasia_gpu_check.ok"
    log:
        "logs/fantasia_gpu_check.log"
    threads: 1
    resources:
        mem_mb=0 if config['slurm_args'].get('skip_mem') else 2000,
        runtime=60,
        slurm_partition=config['fantasia'].get('partition', ''),
        gres="gpu:" + str(config['fantasia'].get('gpus', 1))
    shell:
        r"""
        set -euo pipefail
        if ! command -v nvidia-smi >/dev/null 2>&1 || ! nvidia-smi -L >/dev/null 2>&1; then
            echo "[ERROR] FANTASIA-Lite requires a CUDA GPU but no nvidia-smi / no visible GPU was found on $(hostname)." | tee {log} >&2
            echo "[ERROR] Either run snakemake with --executor slurm and a GPU partition configured in [fantasia] partition/gpus," | tee -a {log} >&2
            echo "[ERROR] submit your driver job to a GPU node, set device = cpu / BRAKER4_FANTASIA_DEVICE=cpu, or set run_fantasia = 0 / BRAKER4_RUN_FANTASIA=0." | tee -a {log} >&2
            exit 1
        fi
        CVD=${{CUDA_VISIBLE_DEVICES:-${{SLURM_JOB_GPUS:-0}}}}
        GPU_IDX=${{CVD%%,*}}
        FREE_MIB=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits \
            -i "$GPU_IDX" 2>/dev/null | tr -d ' ' || echo 0)
        echo "[$(date)] $(hostname): GPU $GPU_IDX has $FREE_MIB MiB free" > {log}
        if [ "${{FREE_MIB:-0}}" -lt 15000 ] 2>/dev/null; then
            echo "[ERROR] GPU $GPU_IDX on $(hostname) has only $FREE_MIB MiB free; ProtT5-XL needs >=15000 MiB." | tee -a {log} >&2
            exit 1
        fi
        touch {output.ok}
        """


rule fantasia_annotate:
    """Embed proteins with ProtT5 and assign GO terms via FANTASIA-Lite.

    device = gpu: --device cuda with --nv on one GPU, after the nvidia-smi
    and VRAM checks. device = cpu: --device cpu on {threads} cores, no GPU
    checks, no gres, and no fantasia_gpu_check.

    Before ProtT5 starts, the rule reads the pinned ProtT5 revision from
    the image and stops if the image is older than FANTASIA-Lite 1.1 or
    hf_cache_dir lacks that snapshot. run.log, run_metadata.yaml and
    model_provenance.yaml (model repository, revision, package versions)
    are written to output/<sample>/fantasia/.

    Scratch: the per-chunk FASTA, embedding, result, config and failure
    dirs are in a private directory on the node-local disk
    (scripts/tmp_dir.sh, [paths] tmp_dir), bound into the container;
    nothing from them is kept. NEED 10 GB; with less free the job uses
    output/<sample>/fantasia/tmp as before.
    """
    input:
        proteins="output/{sample}/braker.aa",
        gpu_ok="output/.fantasia_gpu_check.ok" if FANTASIA_ON_GPU else []
    output:
        results="output/{sample}/fantasia/results.csv",
        done="output/{sample}/fantasia/.fantasia_done"
    log:
        "logs/{sample}/fantasia/fantasia_annotate.log"
    benchmark:
        "benchmarks/{sample}/fantasia/fantasia_annotate.txt"
    params:
        sif=FANTASIA_SIF,
        image=FANTASIA_IMAGE,
        hf_cache=FANTASIA_HF_CACHE,
        lookup_dir=FANTASIA_LOOKUP_DIR,
        add_params=FANTASIA_ADD_PARAMS,
        outdir=lambda wc: f"output/{wc.sample}/fantasia",
        tmp_root=TMP_ROOT,
        torch_device="cuda" if FANTASIA_ON_GPU else "cpu",
        nv_flag="--nv" if FANTASIA_ON_GPU else ""
    threads:
        int(config['fantasia'].get('cpus_per_task', config['slurm_args']['cpus_per_task']))
    resources:
        # SLURM resource hints. These only matter when running under --executor slurm;
        # local runs ignore them. The defaults fall back to the regular SLURM_ARGS
        # if no [fantasia] value is configured, so the rule still validates on local runs.
        **_fantasia_resources
    shell:
        r"""
        set -euo pipefail

        # Fail fast on CPU-only hosts (device = gpu). The `gres=gpu:N` and
        # `slurm_partition` resource hints above are only honored by snakemake's
        # SLURM executor; with a local executor they are silently dropped and the
        # rule would otherwise start ProtT5 with --device cuda on a CPU node and
        # crash mid-run. Check nvidia-smi up front so the error is clear and cheap.
        if [ "{params.torch_device}" = "cuda" ] && \
           {{ ! command -v nvidia-smi >/dev/null 2>&1 || ! nvidia-smi -L >/dev/null 2>&1; }}; then
            echo "[ERROR] FANTASIA-Lite requires a CUDA GPU but no nvidia-smi / no visible GPU was found on $(hostname)." >&2
            echo "[ERROR] Either run snakemake with --executor slurm and a GPU partition configured in [fantasia] partition/gpus," >&2
            echo "[ERROR] submit your driver job to a GPU node, set device = cpu / BRAKER4_FANTASIA_DEVICE=cpu, or set run_fantasia = 0 / BRAKER4_RUN_FANTASIA=0." >&2
            exit 1
        fi

        mkdir -p {params.outdir}
        OUTDIR=$(readlink -f {params.outdir})
        PROTEINS=$(readlink -f {input.proteins})

        # Chunk working dirs go to the node-local disk
        source {script_dir}/tmp_dir.sh
        scratch_dir outDir "fantasia_{wildcards.sample}" "{params.tmp_root}" 10 "$OUTDIR/tmp" 2>> {log}
        trap 'rm -rf -- "$SCRATCH"' EXIT

        # The image must be FANTASIA-Lite >= 1.1 (code in /opt/fantasia/src). It
        # pins the ProtT5 revision it loads; read it from the image so this
        # check stays right for later images.
        PROT_T5_REV=$(singularity exec --cleanenv "{params.sif}" \
            /opt/fantasia/venv/bin/python -c \
            "from generate_embeddings import MODEL_REGISTRY as R; print(R['prot_t5']['revision'])" \
            2>> {log} | tail -n 1 | tr -d '[:space:]') || PROT_T5_REV=""
        if ! printf '%s' "$PROT_T5_REV" | grep -qE '^[0-9a-f]{{40}}$'; then
            echo "[ERROR] {params.sif} is not a FANTASIA-Lite >= 1.1 image (no /opt/fantasia/src/generate_embeddings.py with a pinned ProtT5 revision)." | tee -a {log} >&2
            echo "[ERROR] Pull the current image: singularity pull fantasia_lite.sif {params.image}" | tee -a {log} >&2
            exit 1
        fi
        echo "[$(date)] Image pins Rostlab/prot_t5_xl_uniref50 revision $PROT_T5_REV" >> {log}

        # hf_cache_dir is HF_HOME (models in hub/) or the hub directory itself
        HF_HUB=""
        for d in "{params.hf_cache}/hub" "{params.hf_cache}"; do
            if [ -d "$d/models--Rostlab--prot_t5_xl_uniref50" ]; then
                HF_HUB=$(readlink -f "$d")
                break
            fi
        done
        SNAPSHOT_DIR="$HF_HUB/models--Rostlab--prot_t5_xl_uniref50/snapshots/$PROT_T5_REV"
        if [ -z "$HF_HUB" ] || [ ! -f "$SNAPSHOT_DIR/config.json" ] || \
           {{ [ ! -e "$SNAPSHOT_DIR/pytorch_model.bin" ] && [ ! -e "$SNAPSHOT_DIR/model.safetensors" ]; }}; then
            echo "[ERROR] hf_cache_dir {params.hf_cache} has no snapshot $PROT_T5_REV of Rostlab/prot_t5_xl_uniref50 (config.json and weights); the run is offline." | tee -a {log} >&2
            echo "[ERROR] Stage it with: BRAKER4_DOWNLOAD_FANTASIA=1 bash test_data/download_test_data.sh (see README, run_fantasia)." | tee -a {log} >&2
            exit 1
        fi
        echo "[$(date)] ProtT5 snapshot: $SNAPSHOT_DIR ($(ls "$SNAPSHOT_DIR" | tr '\n' ' '))" >> {log}

        echo "[$(date)] Running FANTASIA-Lite on $PROTEINS" >> {log}
        nProteins=$(grep -c '^>' "$PROTEINS" || echo 0)
        echo "[$(date)] Input proteins: $nProteins" >> {log}

        if [ "{params.torch_device}" = "cuda" ]; then
            # SLURM sets CUDA_VISIBLE_DEVICES when the gres binding plugin is active.
            # On clusters where it sets SLURM_JOB_GPUS instead, copy it into CVD so
            # the container targets the correct allocated GPU rather than defaulting to 0.
            # Capture into plain bash vars. Snakemake's format engine only touches
            # single-brace tokens, so plain $VAR refs are safe; double-brace expansions
            # become single-brace after Snakemake formatting, which bash then expands.
            CVD=${{CUDA_VISIBLE_DEVICES:-}}
            JOB_GPUS=${{SLURM_JOB_GPUS:-}}
            if [ -n "$JOB_GPUS" ] && [ -z "$CVD" ]; then
                export CUDA_VISIBLE_DEVICES=$JOB_GPUS
                CVD=$JOB_GPUS
                echo "[$(date)] Derived CUDA_VISIBLE_DEVICES=$CVD from SLURM_JOB_GPUS" >> {log}
            fi
            echo "[$(date)] CUDA_VISIBLE_DEVICES=$CVD  SLURM_JOB_GPUS=$JOB_GPUS" >> {log}
            nvidia-smi --query-gpu=index,memory.free,memory.used --format=csv >> {log} 2>&1 || true

            # ProtT5-XL needs ~14 GB VRAM.  Fail fast if the assigned GPU
            # (first index in CVD, or 0 if unset) is too full.
            if [ -n "$CVD" ]; then
                GPU_IDX=$(echo "$CVD" | cut -d, -f1)
            else
                GPU_IDX=0
            fi
            FREE_MIB=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits \
                -i "$GPU_IDX" 2>/dev/null | tr -d ' ' || echo 0)
            echo "[$(date)] Physical GPU $GPU_IDX (cuda:0): $FREE_MIB MiB free" >> {log}
            if [ "$FREE_MIB" -lt 15000 ] 2>/dev/null; then
                echo "[ERROR] GPU $GPU_IDX has only $FREE_MIB MiB free; ProtT5-XL needs >=15000 MiB." >&2
                echo "[ERROR] SLURM_JOB_GPUS=$JOB_GPUS  CUDA_VISIBLE_DEVICES=$CVD" >&2
                echo "[ERROR] Resubmit or ask cluster admin to enable GPU cgroup isolation." >&2
                exit 1
            fi
        else
            echo "[$(date)] device = cpu: ProtT5 on {threads} CPU threads, no GPU" >> {log}
        fi

        # As FANTASIA-Lite's scripts/fantasia-hpc: --cleanenv (no host PYTHONPATH
        # or *_HOME variables in the container), the model cache read-only with
        # HF_HOME/HF_HUB_CACHE on it, offline. The whole hub directory is bound
        # so the snapshot symlinks (../../blobs/...) resolve. The env command
        # sets the variables for the Python process independent of how the
        # site handles SINGULARITYENV_*; CUDA_VISIBLE_DEVICES is passed on
        # explicitly because --cleanenv drops it.
        CVD_ENV=""
        if [ -n "${{CUDA_VISIBLE_DEVICES:-}}" ]; then
            CVD_ENV="CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES"
        fi
        singularity exec --cleanenv {params.nv_flag} \
            -B "$PWD":"$PWD" \
            -B "$outDir":"$outDir" \
            -B "$HF_HUB":"$HF_HUB":ro \
            -B "{params.lookup_dir}":"{params.lookup_dir}":ro \
            "{params.sif}" \
            env $CVD_ENV \
                HF_HOME="$HF_HUB" \
                HF_HUB_CACHE="$HF_HUB" \
                HF_HUB_OFFLINE=1 \
                TRANSFORMERS_OFFLINE=1 \
                FANTASIA_OFFLINE=1 \
                HF_HUB_DISABLE_TELEMETRY=1 \
                TMPDIR="$outDir" \
                OMP_NUM_THREADS={threads} \
                MKL_NUM_THREADS={threads} \
            /opt/fantasia/venv/bin/python /opt/fantasia/src/fantasia_pipeline.py \
                --serial-models \
                --embed-models prot_t5 \
                --device {params.torch_device} \
                --venv-dir /opt/fantasia/venv \
                --run-log "$OUTDIR/run.log" \
                --run-metadata-yaml "$OUTDIR/run_metadata.yaml" \
                --model-provenance-yaml "$OUTDIR/model_provenance.yaml" \
                --lookup-npz "{params.lookup_dir}/lookup_table.npz" \
                --annotations-json "{params.lookup_dir}/annotations.json" \
                --accessions-json "{params.lookup_dir}/accessions.json" \
                --embeddings-npz "$OUTDIR/query_embeddings.npz" \
                --config-yaml "$OUTDIR/fantasia_config.yaml" \
                --results-csv "$OUTDIR/results.csv" \
                --topgo \
                --topgo-dir "$OUTDIR/topgo" \
                --chunk-dir "$outDir/fasta_chunks" \
                --chunk-embed-dir "$outDir/chunk_embeddings" \
                --chunk-results-dir "$outDir/chunk_results" \
                --chunk-config-dir "$outDir/chunk_configs" \
                --chunk-failure-dir "$outDir/failures" \
                --failure-report "$OUTDIR/failed_sequences.csv" \
                {params.add_params} \
                "$PROTEINS" \
            >> {log} 2>&1

        echo "[$(date)] FANTASIA-Lite complete" >> {log}
        touch {output.done}

        # Citations
        REPORT_DIR=output/{wildcards.sample}
        source {script_dir}/report_citations.sh
        cite fantasia "$REPORT_DIR"
        cite fantasia_methods "$REPORT_DIR"

        # Remove chunk working dirs (fallback; on scratch the EXIT trap does)
        # and the full embedding matrix; results.csv and topgo/ are kept
        # (copied by collect_results and read by downstream rules).
        if [ -z "$SCRATCH" ]; then
            rm -rf "$OUTDIR/tmp" 2>/dev/null || true
        fi
        rm -f  "$OUTDIR/query_embeddings.npz" 2>/dev/null || true
        """


rule fantasia_decorate_gff3:
    """Add Ontology_term=GO:... attributes to mRNA + gene features in a BRAKER GFF3.

    Wildcard `gff_base` matches `braker` and `braker_with_ncRNA` so the same
    rule handles both the protein-coding-only GFF3 and the ncRNA-merged GFF3
    (the latter is only requested when run_ncrna=1). The decorated copy is
    written alongside the FANTASIA outputs and copied to the top-level results
    directory by collect_results.
    """
    wildcard_constraints:
        gff_base="braker|braker_with_ncRNA"
    input:
        gff3="output/{sample}/{gff_base}.gff3",
        results="output/{sample}/fantasia/results.csv"
    output:
        decorated="output/{sample}/fantasia/{gff_base}.go.gff3"
    log:
        "logs/{sample}/fantasia/fantasia_decorate_{gff_base}.log"
    benchmark:
        "benchmarks/{sample}/fantasia/fantasia_decorate_{gff_base}.txt"
    params:
        min_score=FANTASIA_MIN_SCORE
    threads: 1
    resources:
        mem_mb=0 if config['slurm_args'].get('skip_mem') else 2000,
        runtime=720
    container:
        BRAKER3_CONTAINER
    shell:
        r"""
        set -euo pipefail
        export PATH=/opt/conda/bin:$PATH
        export PYTHONNOUSERSITE=1

        python3 {script_dir}/fantasia_decorate_gff3.py \
            --gff3-in   {input.gff3} \
            --gff3-out  {output.decorated} \
            --results   {input.results} \
            --min-score {params.min_score} \
            > {log} 2>&1
        """


rule fantasia_summarize:
    """Parse FANTASIA-Lite results.csv into a summary text and a GO namespace bar plot."""
    input:
        results="output/{sample}/fantasia/results.csv"
    output:
        summary="output/{sample}/fantasia/fantasia_summary.txt",
        plot="output/{sample}/fantasia/fantasia_go_categories.png",
        go_terms="output/{sample}/fantasia/fantasia_go_terms.tsv"
    log:
        "logs/{sample}/fantasia/fantasia_summarize.log"
    benchmark:
        "benchmarks/{sample}/fantasia/fantasia_summarize.txt"
    params:
        outdir=lambda wc: f"output/{wc.sample}/fantasia",
        min_score=FANTASIA_MIN_SCORE
    threads: 1
    resources:
        mem_mb=0 if config['slurm_args'].get('skip_mem') else 2000,
        runtime=720
    container:
        BRAKER3_CONTAINER
    shell:
        r"""
        set -euo pipefail
        export PATH=/opt/conda/bin:$PATH
        export PYTHONNOUSERSITE=1

        python3 {script_dir}/fantasia_summary.py \
            --results {input.results} \
            --out-dir {params.outdir} \
            --min-score {params.min_score} \
            > {log} 2>&1
        """
