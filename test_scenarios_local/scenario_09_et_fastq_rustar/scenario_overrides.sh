#!/bin/bash
# Per-scenario overrides for scenario_09_et_fastq_rustar (local).
# scenario_03_et_fastq with rustar instead of HISAT2 (#115). Not part of
# run_all_local.sh: the two-pass alignment of the test reads takes much
# longer than HISAT2 (run it on request).

export BRAKER4_RNASEQ_ALIGNER=rustar

# Image before it is on the registry: export BRAKER4_RUSTAR_IMAGE=/abs/path/rustar.sif
# before calling run_test.sh. Default: the rustar_image of the Snakefile.

# Tiny test data: BUSCO is not informative, skip it for speed.
export BRAKER4_SKIP_BUSCO=1

# Keep intermediate files so the developer can inspect a failed local run.
export BRAKER4_NO_CLEANUP=1
