#!/bin/bash
# Test Scenario 22: ETP mode via SRA (O. tauri), aligned with rustar (#115)
set -euo pipefail

SCENARIO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TIER_DIR="$(cd "$SCENARIO_DIR/.." && pwd)"
PIPELINE_DIR="$(cd "$TIER_DIR/.." && pwd)"

echo "=============================================================="
echo "Test Scenario 22: ETP Mode via SRA (O. tauri), rustar"
echo "=============================================================="
echo ""
echo "Configuration:"
echo "  - Genome: O. tauri (~12.6 MB, pre-masked)"
echo "  - Masked Genome: same (skipping RepeatMasker)"
echo "  - Proteins: Viridiplantae ODB12"
echo "  - RNA-Seq: SRA accession (SRR33123034, O. tauri)"
echo "  - Pipeline will: Download SRA → Convert to FASTQ → Align with rustar (two-pass)"
echo "  - BRAKER Mode: ETP (RNA-Seq + proteins)"
echo "  - Masking: SKIP (using pre-masked genome)"
echo ""
echo "NOTE: Requires internet access and SRA toolkit"
echo "      Demonstrates SRA download with time-saving pre-masked genome"
echo ""

# Download test data if not present
source "$PIPELINE_DIR/test_data/download_test_data.sh"
echo ""

# Load shared compute profile, then per-scenario overrides
source "$TIER_DIR/compute_profile.sh"
[ -f "$SCENARIO_DIR/scenario_overrides.sh" ] && source "$SCENARIO_DIR/scenario_overrides.sh"

# Use the shared biology config.ini for this tier
export BRAKER4_CONFIG="$TIER_DIR/config.ini"

DRY_RUN=${DRY_RUN:-false}
if [ "$DRY_RUN" = "true" ]; then
    echo "Running in DRY-RUN mode"
    DRY_RUN_FLAG="-n"
else
    echo "Running FULL EXECUTION"
    DRY_RUN_FLAG=""
fi

cd "$SCENARIO_DIR"

export SINGULARITYENV_PREPEND_PATH=/opt/conda/bin
snakemake \
    --snakefile "$PIPELINE_DIR/Snakefile" \
    --cores "$CORES" --jobs "$CORES" \
    $DRY_RUN_FLAG \
    --printshellcmds \
    --rerun-incomplete \
    --latency-wait 120 \
    --restart-times 3 \
    --use-singularity \
    --singularity-prefix "$PIPELINE_DIR/.singularity_cache" \
    --singularity-args "-B /home --env PREPEND_PATH=/opt/conda/bin" \
    $EXECUTOR_ARGS

echo ""
[ "$DRY_RUN" = "true" ] && echo "✓ Dry-run completed!" || echo "✓ Test completed!"
