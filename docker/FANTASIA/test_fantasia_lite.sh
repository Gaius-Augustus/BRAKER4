#!/bin/bash
#SBATCH --job-name=fantasia-lite-test
#SBATCH --output=fantasia-lite-test_%j.out
#SBATCH --error=fantasia-lite-test_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1:00:00

# ------------------------------------------------------------------
# Smoke test of a FANTASIA-Lite image outside BRAKER4: the 33 proteins
# in test.fa, ProtT5 + GO lookup, with the same singularity invocation
# as rules/postprocessing/run_fantasia.smk.
#
# Usage (CPU, the default; set the partition with sbatch -p):
#   export FANTASIA_SIF=/abs/path/fantasia_lite.sif
#   export FANTASIA_HF_CACHE=/abs/path/hf_cache       # HF_HOME or its hub/
#   export FANTASIA_LOOKUP_DIR=/abs/path/fantasia_v1_lookup
#   sbatch -p <cpu partition> docker/FANTASIA/test_fantasia_lite.sh
# GPU: FANTASIA_DEVICE=gpu sbatch -p <gpu partition> --gres=gpu:1 ...
#
# Pull the image with:
#   singularity pull fantasia_lite.sif \
#       oras://ghcr.io/cbbio/fantasia-lite:sha-a36aed33328658c50a037e947c0c6bcb377996c8
# ------------------------------------------------------------------

set -euo pipefail

source /etc/profile.d/modules.sh 2>/dev/null || true
module load singularity 2>/dev/null || true

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ -n "${SLURM_SUBMIT_DIR:-}" ] && [ -f "$SLURM_SUBMIT_DIR/docker/FANTASIA/test.fa" ]; then
    SCRIPT_DIR="$SLURM_SUBMIT_DIR/docker/FANTASIA"
fi
SIF="${FANTASIA_SIF:?set FANTASIA_SIF to the FANTASIA-Lite SIF}"
HF="${FANTASIA_HF_CACHE:?set FANTASIA_HF_CACHE to the HuggingFace cache}"
LOOKUP="${FANTASIA_LOOKUP_DIR:?set FANTASIA_LOOKUP_DIR to the lookup bundle directory}"
DEVICE="${FANTASIA_DEVICE:-cpu}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
OUTDIR="${FANTASIA_TEST_OUT:-$PWD/fantasia_lite_test_${SLURM_JOB_ID:-$$}}"
mkdir -p "$OUTDIR/tmp"
cp "$SCRIPT_DIR/test.fa" "$OUTDIR/test.fa"

REV=$(singularity exec --cleanenv "$SIF" /opt/fantasia/venv/bin/python -c \
    "from generate_embeddings import MODEL_REGISTRY as R; print(R['prot_t5']['revision'])" | tail -n 1)
HUB=""
for d in "$HF/hub" "$HF"; do
    [ -d "$d/models--Rostlab--prot_t5_xl_uniref50" ] && { HUB=$(readlink -f "$d"); break; }
done
echo "[$(date)] image pins ProtT5 $REV; cache $HUB"
ls "$HUB/models--Rostlab--prot_t5_xl_uniref50/snapshots/$REV"

NV=""; TORCH=cpu
if [ "$DEVICE" = "gpu" ]; then NV="--nv"; TORCH=cuda; nvidia-smi -L; fi

singularity exec --cleanenv $NV \
    -B "$OUTDIR":"$OUTDIR" \
    -B "$HUB":"$HUB":ro \
    -B "$LOOKUP":"$LOOKUP":ro \
    "$SIF" \
    env ${CUDA_VISIBLE_DEVICES:+CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES} \
        HF_HOME="$HUB" HF_HUB_CACHE="$HUB" \
        HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 FANTASIA_OFFLINE=1 \
        HF_HUB_DISABLE_TELEMETRY=1 TMPDIR="$OUTDIR/tmp" \
        OMP_NUM_THREADS="$THREADS" MKL_NUM_THREADS="$THREADS" \
    /opt/fantasia/venv/bin/python /opt/fantasia/src/fantasia_pipeline.py \
        --serial-models \
        --embed-models prot_t5 \
        --device "$TORCH" \
        --venv-dir /opt/fantasia/venv \
        --run-log "$OUTDIR/run.log" \
        --run-metadata-yaml "$OUTDIR/run_metadata.yaml" \
        --model-provenance-yaml "$OUTDIR/model_provenance.yaml" \
        --lookup-npz "$LOOKUP/lookup_table.npz" \
        --annotations-json "$LOOKUP/annotations.json" \
        --accessions-json "$LOOKUP/accessions.json" \
        --embeddings-npz "$OUTDIR/query_embeddings.npz" \
        --config-yaml "$OUTDIR/fantasia_config.yaml" \
        --results-csv "$OUTDIR/results.csv" \
        --topgo \
        --topgo-dir "$OUTDIR/topgo" \
        --chunk-dir "$OUTDIR/tmp/fasta_chunks" \
        --chunk-embed-dir "$OUTDIR/tmp/chunk_embeddings" \
        --chunk-results-dir "$OUTDIR/tmp/chunk_results" \
        --chunk-config-dir "$OUTDIR/tmp/chunk_configs" \
        --chunk-failure-dir "$OUTDIR/tmp/failures" \
        --failure-report "$OUTDIR/failed_sequences.csv" \
        "$OUTDIR/test.fa"

echo "[$(date)] DONE: $OUTDIR"
echo "proteins with GO terms: $(tail -n +2 "$OUTDIR/results.csv" | cut -d, -f1 | sort -u | wc -l) of $(grep -c '^>' "$OUTDIR/test.fa")"
head -3 "$OUTDIR/results.csv"
